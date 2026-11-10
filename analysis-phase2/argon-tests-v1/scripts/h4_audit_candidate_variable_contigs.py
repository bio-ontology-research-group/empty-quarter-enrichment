#!/usr/bin/env python3
"""Stage 1: Prepare candidate variable contig audit across multi-genome strain clusters.

Constructs the audit payload for IBEX execution:
- Focuses on all 171 pairs with apparent genome size differences >= 100 kb across all categories:
  * L1: within-folder ONT/PacBio (n=3)
  * L2: between-folder same-culture resequencing (n=4)
  * L3/L4: cross-culture comparisons (n=164)
- Also audits representative pairs with 20 kb - 100 kb differences across all multi-culture clusters.
- Prepares exact paths for:
  * Source and target MAG FASTAs
  * Source and target Whole Assembly FASTAs (assembly_resolved)
  * Target Bakta TSV files for gene annotation
  * Flye logs and raw read FASTQ paths
"""
import sys
import os
import csv
import json
from pathlib import Path
from collections import defaultdict, Counter

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
ANALYSIS_DIR = REPO_ROOT / "enrichment-paper/review-loop-20261013/analysis"

def load_tsv(path):
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def main():
    print("=== Stage 1: Preparing Candidate Variable Contig Audit Payload ===")
    pairs_meta_path = SCRIPT_DIR / "pair_metadata.tsv"
    inv_path = ANALYSIS_DIR / "bakta-cohort-v1/genome-inventory.tsv"
    ds_path = ANALYSIS_DIR / "assembly-source-audit-v1/genome-assembly-depth.tsv"
    bakta_manifest_path = ANALYSIS_DIR / "bakta-cohort-v1/input-manifest.json"

    pairs = load_tsv(pairs_meta_path)
    inv = {r["mag_id"]: r for r in load_tsv(inv_path)}
    ds = {r["mag_id"]: r for r in load_tsv(ds_path)}

    bakta_manifest = json.load(open(bakta_manifest_path))
    bakta_by_mag = {}
    for m in bakta_manifest:
        if m["role"] == "bakta_tsv":
            bakta_by_mag[m["mag_id"]] = m.get("resolved") or m.get("path")

    # Select all pairs with size_diff >= 100 kb (171 pairs)
    # plus all remaining cross-culture pairs with size_diff >= 20 kb
    selected_pairs = []
    seen = set()

    for r in pairs:
        sz_diff = int(r["size_diff_bp"])
        if sz_diff >= 100000 or (r["is_independent_culture"] == "True" and sz_diff >= 20000):
            g1, g2 = r["genome_1"], r["genome_2"]
            pair_key = (min(g1, g2), max(g1, g2))
            if pair_key not in seen:
                seen.add(pair_key)
                # Ensure g_larger is genome_1 and g_smaller is genome_2
                bp1 = int(inv[g1]["genome_bp"])
                bp2 = int(inv[g2]["genome_bp"])
                if bp1 >= bp2:
                    gl, gs = g1, g2
                else:
                    gl, gs = g2, g1

                selected_pairs.append({
                    "pair_id": f"{gl}_vs_{gs}",
                    "category": r["category"],
                    "ani99_9_rep": r["ani99_9_representative"],
                    "taxonomy": r["taxonomy"],
                    "is_independent_culture": r["is_independent_culture"] == "True",
                    "culture_larger": r["culture_1"] if gl == g1 else r["culture_2"],
                    "culture_smaller": r["culture_2"] if gl == g1 else r["culture_1"],
                    "sample_larger": inv[gl]["sample_id"],
                    "sample_smaller": inv[gs]["sample_id"],
                    "genome_larger": gl,
                    "genome_smaller": gs,
                    "bp_larger": max(bp1, bp2),
                    "bp_smaller": min(bp1, bp2),
                    "size_diff_bp": sz_diff,
                    "size_diff_kb": round(sz_diff / 1000.0, 2),
                    "contigs_larger": int(inv[gl]["contigs"]),
                    "contigs_smaller": int(inv[gs]["contigs"]),
                    "fasta_larger": inv[gl]["fasta_path"],
                    "fasta_smaller": inv[gs]["fasta_path"],
                    "assembly_larger": ds[gl]["assembly_resolved"],
                    "assembly_smaller": ds[gs]["assembly_resolved"],
                    "bakta_tsv_larger": bakta_by_mag.get(gl),
                    "bakta_tsv_smaller": bakta_by_mag.get(gs),
                    "depth_larger": float(r["depth_1"] if gl == g1 else r["depth_2"]),
                    "depth_smaller": float(r["depth_2"] if gl == g1 else r["depth_1"]),
                })

    print(f"Total selected pairs to audit: {len(selected_pairs)}")
    by_cat = Counter(p["category"] for p in selected_pairs)
    for cat, count in sorted(by_cat.items()):
        print(f"  {cat}: {count} pairs")

    payload_path = SCRIPT_DIR / "audit_payload.json"
    with open(payload_path, "w", encoding="utf-8") as f:
        json.dump(selected_pairs, f, indent=2)
    print(f"Saved payload to {payload_path} ({payload_path.stat().st_size} bytes)")

if __name__ == "__main__":
    main()
