#!/usr/bin/env python3
"""Generate input-manifest.json with SHA256 hashes for H4 evaluation."""
import os
import json
import hashlib
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]

INPUT_FILES = [
    "enrichment-paper/argon-tests-20261014/H4/COORDINATOR-GATE.md",
    "enrichment-paper/argon-hypotheses-20261014/coordinator/EVALUATION.md",
    "enrichment-paper/argon-hypotheses-20261014/ARGON-HYPOTHESES.md",
    "enrichment-paper/review-loop-20261013/analysis/bakta-cohort-v1/genome-inventory.tsv",
    "enrichment-paper/review-loop-20261013/analysis/author-culture-overlay.tsv",
    "enrichment-paper/review-loop-20261013/analysis/bakta-lineage-units.tsv",
    "enrichment-paper/review-loop-20261013/analysis/bakta-skani-v1/pairs.tsv",
    "enrichment-paper/review-loop-20261013/analysis/media-recipes-corrected.tsv",
    "enrichment-paper/review-loop-20261013/analysis/assembly-source-audit-v1/genome-assembly-depth.tsv",
    "enrichment-paper/review-loop-20261013/analysis/ont-hifi-pairs.json",
    "enrichment-paper/review-loop-20261013/analysis/bakta-cohort-v1/input-manifest.json",
    "enrichment-paper/argon-tests-20261014/H1/corrected-genome-assembly-depth.tsv",
    "enrichment-paper/review-loop-20261013/phase2/analysis/replicon-followup-v1/bin-membership.tsv",
    "enrichment-paper/review-loop-20261013/phase2/reviews/round5/audit/replicon-coverage.json",
]

def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()

def main():
    print("=== Generating Input Manifest for H4 ===")
    manifest = []
    for rel in INPUT_FILES:
        full_path = REPO_ROOT / rel
        if full_path.exists():
            entry = {
                "path": rel,
                "bytes": full_path.stat().st_size,
                "sha256": sha256_file(full_path)
            }
            manifest.append(entry)
            print(f"  Hashed {rel} ({entry['bytes']} bytes)")
        else:
            print(f"  WARNING: Missing {rel}")

    out_path = SCRIPT_DIR / "input-manifest.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    print(f"Wrote {len(manifest)} entries to {out_path}")

if __name__ == "__main__":
    main()
