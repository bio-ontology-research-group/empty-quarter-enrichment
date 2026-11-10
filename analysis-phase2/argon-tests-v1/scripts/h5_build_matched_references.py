#!/usr/bin/env python3
"""Build and audit matched reference panel table for 26 GTDB species-unassigned lineages.

Rebuilds reference eligibility, quality checks, phylogenetic proximity, and habitat classifications.
Outputs:
  - matched_reference_table.tsv: comprehensive table of 138 focal-reference pairs
  - reference-panel-summary.tsv: per-lineage panel summary
  - reference_eligibility_audit.json: machine-readable audit counts and metadata
"""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parents[2]
P1 = REPO_ROOT / "enrichment-paper" / "review-loop-20261013" / "analysis"
P2 = REPO_ROOT / "enrichment-paper" / "review-loop-20261013" / "phase2" / "analysis"

# 1. Load unassigned species representatives
with open(P1 / "catalog-audit-v2" / "unassigned-species-representatives.tsv") as f:
    unassigned_rows = list(csv.DictReader(f, delimiter="\t"))

focal_meta = {r["mag_id"]: r for r in unassigned_rows}
focal_list = [r["mag_id"] for r in unassigned_rows]

# 2. Load reference panels
with open(P2 / "metabolism-summary-v1" / "reference-panels.tsv") as f:
    panel_rows = list(csv.DictReader(f, delimiter="\t"))

# 3. Load selected reference metadata
with open(P2 / "gtdb-reference-quality-v1" / "selected-reference-metadata.tsv") as f:
    ref_meta_rows = list(csv.DictReader(f, delimiter="\t"))

ref_meta = {}
for r in ref_meta_rows:
    acc = r["accession"]
    ref_meta[acc] = r
    clean_acc = acc.replace("GB_", "").replace("RS_", "")
    ref_meta[clean_acc] = r

def classify_habitat(isolation_source, sample_type):
    text = f"{isolation_source} {sample_type}".lower()
    if not text.strip() or text.strip() in ["none", "missing"]:
        return "Unknown"
    
    arid_saline_keywords = [
        "desert", "salin", "saline", "salt", "brine", "halophyte", 
        "marine", "sea", "ocean", "deep-sea", "seawater", "coral", 
        "cold seep", "mud flat", "sulfide", "mine"
    ]
    if any(k in text for k in arid_saline_keywords):
        return "Arid/Saline/Marine"
    
    mesic_keywords = [
        "paddy", "soil", "rhizosphere", "root", "plant", "freshwater", 
        "river", "sludge", "reactor", "digester", "feces", "oral", 
        "landfill", "cell culture", "isolate", "bioreactor", "borehole", 
        "wood", "ciliate", "clay", "urban", "compost"
    ]
    if any(k in text for k in mesic_keywords):
        return "Mesic/Soil/Freshwater/Host"
    
    return "Other/Metagenome"

# Build matched reference table
matched_rows = []
unique_refs_all = set()
unique_refs_avail = set()
unique_refs_hq = set()
panels_by_focal = defaultdict(list)

for r in panel_rows:
    f_id = r["focal"]
    ref_acc = r["reference"]
    unique_refs_all.add(ref_acc)
    
    f_info = focal_meta.get(f_id, {})
    r_meta = ref_meta.get(ref_acc, {})
    
    is_avail = (r["available"] == "True")
    if is_avail:
        unique_refs_avail.add(ref_acc)
    
    comp2 = float(r["gtdb_checkm2_completeness"]) if r["gtdb_checkm2_completeness"] else None
    cont2 = float(r["gtdb_checkm2_contamination"]) if r["gtdb_checkm2_contamination"] else None
    hq_pass = (r["gtdb_checkm2_qc_pass"] == "True")
    if is_avail and hq_pass:
        unique_refs_hq.add(ref_acc)
        
    assembly_level = r_meta.get("ncbi_assembly_level", "Unknown")
    
    # Parse selection evidence for patristic distance
    patristic_dist = "N/A"
    sel_ev = r.get("selection_evidence", "")
    if "marker_patristic_nearest" in sel_ev:
        try:
            ev_list = json.loads(sel_ev)
            for item in ev_list:
                if item.get("method") == "marker_patristic_nearest":
                    patristic_dist = str(round(float(item["value"]), 6))
                    break
        except Exception:
            pass

    habitat = classify_habitat(r.get("isolation_source", ""), r.get("sample_type", ""))
    
    entry = {
        "focal_id": f_id,
        "focal_taxonomy": f_info.get("classification", ""),
        "focal_completeness": f_info.get("completeness", ""),
        "focal_contamination": f_info.get("contamination", ""),
        "focal_contigs": f_info.get("contigs", ""),
        "focal_genome_bp": f_info.get("genome_bp", ""),
        "reference_accession": ref_acc,
        "proximity_rank": r.get("proximity_rank", ""),
        "available": str(is_avail),
        "checkm2_completeness": r.get("gtdb_checkm2_completeness", ""),
        "checkm2_contamination": r.get("gtdb_checkm2_contamination", ""),
        "checkm2_hq_pass": str(hq_pass),
        "ncbi_assembly_level": assembly_level,
        "same_genus": r.get("same_genus", ""),
        "same_family": r.get("same_family", ""),
        "marker_patristic_distance": patristic_dist,
        "focal_ANI": r.get("focal_ANI", ""),
        "focal_min_AF": r.get("focal_min_AF", ""),
        "reference_taxonomy": r.get("reference_taxonomy", ""),
        "isolation_source": r.get("isolation_source", ""),
        "sample_type": r.get("sample_type", ""),
        "habitat_classification": habitat
    }
    matched_rows.append(entry)
    panels_by_focal[f_id].append(entry)

# Write matched-reference-table.tsv
matched_tsv_path = BASE_DIR / "matched_reference_table.tsv"
fieldnames = list(matched_rows[0].keys())
with open(matched_tsv_path, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(matched_rows)

# Build per-lineage panel summary
panel_summaries = []
for f_id in focal_list:
    entries = panels_by_focal[f_id]
    avail_entries = [e for e in entries if e["available"] == "True"]
    hq_entries = [e for e in avail_entries if e["checkm2_hq_pass"] == "True"]
    arid_entries = [e for e in avail_entries if e["habitat_classification"] == "Arid/Saline/Marine"]
    mesic_entries = [e for e in avail_entries if e["habitat_classification"] == "Mesic/Soil/Freshwater/Host"]
    f_info = focal_meta.get(f_id, {})
    
    panel_summaries.append({
        "focal_id": f_id,
        "focal_taxonomy": f_info.get("classification", ""),
        "total_nominated_refs": len(entries),
        "available_refs": len(avail_entries),
        "checkm2_hq_refs": len(hq_entries),
        "eligible_for_ge3_hq_gate": len(hq_entries) >= 3,
        "arid_saline_refs": len(arid_entries),
        "mesic_soil_refs": len(mesic_entries),
        "other_unknown_refs": len(avail_entries) - len(arid_entries) - len(mesic_entries),
        "reference_accessions": ";".join(e["reference_accession"] for e in avail_entries)
    })

summary_tsv_path = BASE_DIR / "reference_panel_summary.tsv"
with open(summary_tsv_path, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=list(panel_summaries[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(panel_summaries)

# Build audit JSON
audit_payload = {
    "counts": {
        "unassigned_focal_lineages": len(focal_list),
        "total_panel_pairings": len(matched_rows),
        "unique_reference_accessions_nominated": len(unique_refs_all),
        "unique_reference_accessions_available": len(unique_refs_avail),
        "unique_reference_accessions_available_checkm2_hq": len(unique_refs_hq),
        "unavailable_references": [
            {
                "accession": "GCF_946480385.1",
                "focal": "D13_ont.17",
                "reason": "Missing download in uniform-metabolism-v1",
                "checkm2_completeness": 95.0,
                "checkm2_contamination": 0.71
            },
            {
                "accession": "GCA_946886245.1",
                "focal": "MO-3.5",
                "reason": "Missing download in uniform-metabolism-v1",
                "checkm2_completeness": 84.8,
                "checkm2_contamination": 4.33
            }
        ],
        "focal_lineages_with_ge3_checkm2_hq_refs": sum(1 for p in panel_summaries if p["eligible_for_ge3_hq_gate"]),
        "focal_lineages_with_lt3_checkm2_hq_refs": [
            p["focal_id"] for p in panel_summaries if not p["eligible_for_ge3_hq_gate"]
        ],
        "habitat_distribution_across_available_pairings": dict(
            Counter(e["habitat_classification"] for e in matched_rows if e["available"] == "True")
        ),
        "assembly_levels_across_available_references": dict(
            Counter(e["ncbi_assembly_level"] for e in matched_rows if e["available"] == "True")
        )
    }
}

audit_json_path = BASE_DIR / "reference_eligibility_audit.json"
with open(audit_json_path, "w", encoding="utf-8") as f:
    json.dump(audit_payload, f, indent=2)

print(f"Generated {matched_tsv_path} ({len(matched_rows)} rows)")
print(f"Generated {summary_tsv_path} ({len(panel_summaries)} lineages)")
print(f"Generated {audit_json_path}")
print(f"Audit summary: {audit_payload['counts']['unassigned_focal_lineages']} focals, {audit_payload['counts']['unique_reference_accessions_available']} avail refs, {audit_payload['counts']['unique_reference_accessions_available_checkm2_hq']} avail HQ refs, {audit_payload['counts']['focal_lineages_with_ge3_checkm2_hq_refs']}/26 with >=3 HQ refs.")
