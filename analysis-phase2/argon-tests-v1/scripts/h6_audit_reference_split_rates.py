#!/usr/bin/env python3
"""Audit reference split rates and enrichment candidate split ORFs across unique genomes.

Coordinator Gate Requirement:
Reference split-rate comparisons must use unique reference genomes (out of the 131 deduplicated
GTDB references encoding the orthologous KO) as the denominator rather than raw hit rows in
gene-profile-evidence.tsv.

Emits:
- candidate_split_ko_audit.tsv
- all_split_orf_instances.tsv
"""

import os
import csv
import json
from collections import defaultdict, Counter
from pathlib import Path

BASE = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])) + "/enrichment-paper/review-loop-20261013")
P1 = BASE / "analysis"
P2 = BASE / "phase2" / "analysis"
OUT_DIR = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])) + "/enrichment-paper/argon-tests-20261014/H6")

def main():
    units = list(csv.DictReader(open(P1 / "bakta-lineage-units.tsv"), delimiter="\t"))
    strict_rep95 = {r["representative"] for r in units if r["cohort"] == "primary" and r["ani_threshold"] == "95"}
    inv = {r["mag_id"]: r for r in csv.DictReader(open(P1 / "bakta-cohort-v1/genome-inventory.tsv"), delimiter="\t")}

    gene_ev = list(csv.DictReader(open(P2 / "metabolism-summary-v1/gene-profile-evidence.tsv"), delimiter="\t"))

    all_genomes = {r["genome"] for r in gene_ev}
    enr_genomes = {g for g in all_genomes if g in strict_rep95}
    ref_genomes = {g for g in all_genomes if g not in strict_rep95}

    print(f"Total genomes in evidence: {len(all_genomes)} (Enrichment reps: {len(enr_genomes)}, References: {len(ref_genomes)})")

    # Group hits by (genome, contig, ko)
    hits_by_gck = defaultdict(list)
    # Also track genomes encoding each KO
    genomes_encoding_ko_ref = defaultdict(set)
    genomes_encoding_ko_enr = defaultdict(set)

    for r in gene_ev:
        if float(r["ratio"]) >= 0.8:
            g = r["genome"]
            ko = r["ko"]
            c = r["contig"]
            prot = r["protein"]
            try:
                idx = int(prot.rsplit("_", 1)[-1])
            except ValueError:
                continue

            hits_by_gck[(g, c, ko)].append((idx, r))
            if g in ref_genomes:
                genomes_encoding_ko_ref[ko].add(g)
            else:
                genomes_encoding_ko_enr[ko].add(g)

    # Detect split-ORFs per genome and KO
    # A genome has a split ORF for a KO if ANY adjacent pair on the same contig and strand has overlap < 30%
    split_instances = []
    genomes_with_split_ref = defaultdict(set)
    genomes_with_split_enr = defaultdict(set)

    for (g, c, ko), hlist in hits_by_gck.items():
        is_ref = g in ref_genomes
        hlist.sort(key=lambda x: x[0])
        for i in range(len(hlist) - 1):
            idx1, r1 = hlist[i]
            idx2, r2 = hlist[i + 1]
            if idx2 - idx1 == 1 and r1["strand"] == r2["strand"]:
                s1, e1 = int(r1["hmm_start"]), int(r1["hmm_end"])
                s2, e2 = int(r2["hmm_start"]), int(r2["hmm_end"])
                overlap = max(0, min(e1, e2) - max(s1, s2))
                min_span = min(e1 - s1 + 1, e2 - s2 + 1)
                overlap_fraction = overlap / max(1, min_span)
                if overlap_fraction < 0.3:
                    if is_ref:
                        genomes_with_split_ref[ko].add(g)
                    else:
                        genomes_with_split_enr[ko].add(g)

                    gs1, ge1 = int(r1["gene_start"]), int(r1["gene_end"])
                    gs2, ge2 = int(r2["gene_start"]), int(r2["gene_end"])
                    strand = r1["strand"]
                    if strand in ["1", "+"]:
                        gap = gs2 - ge1 - 1
                        frame_diff = (gs2 - gs1) % 3
                    else:
                        gap = gs2 - ge1 - 1  # coordinate gap
                        frame_diff = (ge1 - ge2) % 3

                    split_instances.append({
                        "genome": g,
                        "cohort_type": "reference" if is_ref else "enrichment_rep",
                        "contig": c,
                        "ko": ko,
                        "protein_1": r1["protein"],
                        "protein_2": r2["protein"],
                        "gene_span_1": f"{gs1}..{ge1}",
                        "gene_span_2": f"{gs2}..{ge2}",
                        "strand": strand,
                        "gap_bp": gap,
                        "frame_diff": frame_diff,
                        "hmm_span_1": f"{s1}..{e1}",
                        "hmm_span_2": f"{s2}..{e2}",
                        "hmm_length": int(r1["hmm_length"]),
                        "ratio_1": float(r1["ratio"]),
                        "ratio_2": float(r2["ratio"])
                    })

    # Write all split instances
    with open(OUT_DIR / "all_split_orf_instances.tsv", "w", newline="") as f:
        fields = list(split_instances[0].keys())
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(split_instances)

    print(f"Total split-ORF instances detected: {len(split_instances)}")

    # Compile KO audit summary
    # Focus on KOs with split ORFs in enrichment representatives
    enr_split_kos = sorted(genomes_with_split_enr.keys())
    print(f"Total KOs with split-ORFs in enrichment representatives: {len(enr_split_kos)}")

    audit_rows = []
    for ko in enr_split_kos:
        n_enr_split = len(genomes_with_split_enr[ko])
        n_enr_total = len(genomes_encoding_ko_enr[ko])
        enr_rate = n_enr_split / max(1, n_enr_total)

        n_ref_split = len(genomes_with_split_ref[ko])
        n_ref_total = len(genomes_encoding_ko_ref[ko])
        ref_rate = n_ref_split / max(1, n_ref_total)

        enr_genomes_list = sorted(genomes_with_split_enr[ko])

        audit_rows.append({
            "ko": ko,
            "enr_genomes_with_split": n_enr_split,
            "enr_genomes_encoding_ko": n_enr_total,
            "enr_split_rate": round(enr_rate, 4),
            "ref_genomes_with_split": n_ref_split,
            "ref_genomes_encoding_ko": n_ref_total,
            "ref_split_rate": round(ref_rate, 4),
            "is_zero_ref_split": (n_ref_split == 0),
            "is_lt_5pct_ref_split": (ref_rate < 0.05),
            "is_lt_10pct_ref_split": (ref_rate < 0.10),
            "enrichment_split_genomes": ";".join(enr_genomes_list)
        })

    audit_rows.sort(key=lambda x: (x["ref_split_rate"], -x["enr_genomes_with_split"], x["ko"]))

    with open(OUT_DIR / "candidate_split_ko_audit.tsv", "w", newline="") as f:
        fields = [
            "ko", "enr_genomes_with_split", "enr_genomes_encoding_ko", "enr_split_rate",
            "ref_genomes_with_split", "ref_genomes_encoding_ko", "ref_split_rate",
            "is_zero_ref_split", "is_lt_5pct_ref_split", "is_lt_10pct_ref_split",
            "enrichment_split_genomes"
        ]
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(audit_rows)

    print(f"Wrote candidate_split_ko_audit.tsv with {len(audit_rows)} KOs.")
    print("\nTop 15 KOs with lowest reference split rate:")
    for r in audit_rows[:15]:
        print(f"  {r['ko']:8s} | Enr: {r['enr_genomes_with_split']}/{r['enr_genomes_encoding_ko']} ({r['enr_split_rate']*100:.1f}%) | Ref: {r['ref_genomes_with_split']}/{r['ref_genomes_encoding_ko']} ({r['ref_split_rate']*100:.1f}%) | Genomes: {r['enrichment_split_genomes'][:40]}")

if __name__ == "__main__":
    main()
