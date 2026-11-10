#!/usr/bin/env python3
"""Empirical verification of H5 output tables, row counts, and checksums directly from disk."""

import csv
import hashlib
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent

def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()

def count_tsv_rows(p):
    with open(p, "r", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        rows = list(reader)
        return len(rows), header

def main():
    print("=== Empirical Verification of H5 Output Artifacts from Disk ===")
    
    files_to_check = [
        "input-manifest.json",
        "build_matched_references.py",
        "matched_reference_table.tsv",
        "reference_panel_summary.tsv",
        "reference_eligibility_audit.json",
        "test_osmotic_modules.py",
        "osmotic_lineage_summary.tsv",
        "osmotic_module_contrasts.tsv",
        "osmotic_power_analysis.tsv",
        "osmotic_summary_table.tsv",
        "osmotic_effects_and_intervals.json",
        "run_ibex_pi_analysis.py",
        "ibex_execution_receipt.json",
        "ibex_genome_pi_summary.tsv",
        "ibex_ko_protein_pi.tsv",
        "test_proteome_pi.py",
        "pi_lineage_summary.tsv",
        "pi_regression_models.tsv",
        "pi_effects_and_intervals.json",
        "provenance.log",
        "RESULT.md"
    ]

    verification = {}
    for fname in files_to_check:
        fpath = BASE_DIR / fname
        if not fpath.exists():
            print(f"FAILED: {fname} is missing!")
            continue
        
        size = fpath.stat().st_size
        digest = sha256_file(fpath)
        
        info = {
            "size_bytes": size,
            "sha256": digest
        }
        
        if fname.endswith(".tsv"):
            nrows, header = count_tsv_rows(fpath)
            info["rows"] = nrows
            info["columns"] = len(header)
            
        verification[fname] = info
        print(f"Verified {fname:32s}: {size:8d} bytes, sha256={digest[:16]}...")

    digest_path = BASE_DIR / "verification_digest.json"
    with open(digest_path, "w", encoding="utf-8") as f:
        json.dump(verification, f, indent=2)
    print(f"\nWrote verification digest to {digest_path}")

if __name__ == "__main__":
    main()
