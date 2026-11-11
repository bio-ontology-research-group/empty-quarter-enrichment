#!/usr/bin/env python3
"""Generate reference split rate summary table comparing Argon's hit-row claims vs unique genome counts.

Emits:
- reference_split_rate_summary.tsv
"""

import os
import csv
from pathlib import Path

H6_DIR = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])) + "/enrichment-paper/argon-tests-20261014/H6")

def main():
    with open(H6_DIR / "candidate_split_ko_audit.tsv") as f:
        ko_audit = {r["ko"]: r for r in csv.DictReader(f, delimiter="\t")}

    comparison_rows = [
        {
            "gene_symbol": "kdpA",
            "ko": "K01546",
            "argon_claimed_ref_split": "0 / 66 (0.0%)",
            "true_unique_ref_split": f"{ko_audit['K01546']['ref_genomes_with_split']} / {ko_audit['K01546']['ref_genomes_encoding_ko']} ({float(ko_audit['K01546']['ref_split_rate'])*100:.1f}%)",
            "true_enr_split": f"{ko_audit['K01546']['enr_genomes_with_split']} / {ko_audit['K01546']['enr_genomes_encoding_ko']} ({float(ko_audit['K01546']['enr_split_rate'])*100:.1f}%)",
            "status": "0.0% in references (64 unique genomes encoding KO)"
        },
        {
            "gene_symbol": "malQ",
            "ko": "K00705",
            "argon_claimed_ref_split": "0 / 73 (0.0%)",
            "true_unique_ref_split": f"{ko_audit['K00705']['ref_genomes_with_split']} / {ko_audit['K00705']['ref_genomes_encoding_ko']} ({float(ko_audit['K00705']['ref_split_rate'])*100:.1f}%)",
            "true_enr_split": f"{ko_audit['K00705']['enr_genomes_with_split']} / {ko_audit['K00705']['enr_genomes_encoding_ko']} ({float(ko_audit['K00705']['enr_split_rate'])*100:.1f}%)",
            "status": "0.0% in references (63 unique genomes encoding KO)"
        },
        {
            "gene_symbol": "ppgK",
            "ko": "K00886",
            "argon_claimed_ref_split": "0 / 29 (0.0%)",
            "true_unique_ref_split": f"{ko_audit['K00886']['ref_genomes_with_split']} / {ko_audit['K00886']['ref_genomes_encoding_ko']} ({float(ko_audit['K00886']['ref_split_rate'])*100:.1f}%)",
            "true_enr_split": f"{ko_audit['K00886']['enr_genomes_with_split']} / {ko_audit['K00886']['enr_genomes_encoding_ko']} ({float(ko_audit['K00886']['enr_split_rate'])*100:.1f}%)",
            "status": "0.0% in references (25 unique genomes encoding KO)"
        },
        {
            "gene_symbol": "acnA",
            "ko": "K01682",
            "argon_claimed_ref_split": "<10% in refs",
            "true_unique_ref_split": f"{ko_audit['K01682']['ref_genomes_with_split']} / {ko_audit['K01682']['ref_genomes_encoding_ko']} ({float(ko_audit['K01682']['ref_split_rate'])*100:.1f}%)",
            "true_enr_split": f"{ko_audit['K01682']['enr_genomes_with_split']} / {ko_audit['K01682']['enr_genomes_encoding_ko']} ({float(ko_audit['K01682']['enr_split_rate'])*100:.1f}%)",
            "status": "0.0% in references (34 unique genomes encoding KO)"
        },
        {
            "gene_symbol": "ppsA",
            "ko": "K01007",
            "argon_claimed_ref_split": "<10% in refs",
            "true_unique_ref_split": f"{ko_audit['K01007']['ref_genomes_with_split']} / {ko_audit['K01007']['ref_genomes_encoding_ko']} ({float(ko_audit['K01007']['ref_split_rate'])*100:.1f}%)",
            "true_enr_split": f"{ko_audit['K01007']['enr_genomes_with_split']} / {ko_audit['K01007']['enr_genomes_encoding_ko']} ({float(ko_audit['K01007']['enr_split_rate'])*100:.1f}%)",
            "status": "0.0% in references (55 unique genomes encoding KO)"
        }
    ]

    with open(H6_DIR / "reference_split_rate_summary.tsv", "w", newline="") as f:
        fields = ["gene_symbol", "ko", "argon_claimed_ref_split", "true_unique_ref_split", "true_enr_split", "status"]
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(comparison_rows)

    print("Wrote reference_split_rate_summary.tsv successfully.")

if __name__ == "__main__":
    main()
