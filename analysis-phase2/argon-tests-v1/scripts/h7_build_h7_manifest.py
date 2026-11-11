#!/usr/bin/env python3
"""Build frozen input manifest for H7 testing with real SHA256 checksums."""

import os
import hashlib
import json
from pathlib import Path

ROOT = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])))
H7_DIR = ROOT / "enrichment-paper/argon-tests-20261014/H7"

INPUT_PATHS = [
    ROOT / "enrichment-paper/argon-hypotheses-20261014/coordinator/design-overlap.json",
    ROOT / "enrichment-paper/argon-hypotheses-20261014/coordinator/culture-design.tsv",
    ROOT / "enrichment-paper/argon-hypotheses-20261014/coordinator/EVALUATION.md",
    ROOT / "enrichment-paper/argon-tests-20261014/H7/COORDINATOR-GATE.md",
    ROOT / "enrichment-paper/argon-tests-20261014/H7/FLASH-PROMPT.md",
    ROOT / "enrichment-paper/review-loop-20261013/analysis/author-culture-overlay.tsv",
    ROOT / "enrichment-paper/review-loop-20261013/analysis/media-recipes-corrected.tsv",
    ROOT / "enrichment-paper/review-loop-20261013/analysis/bakta-cohort-v1/genome-inventory.tsv",
    ROOT / "enrichment-paper/review-loop-20261013/analysis/bakta-lineage-units.tsv",
    ROOT / "enrichment-paper/review-loop-20261013/phase2/analysis/metabolism-summary-v1/module-matrix.tsv",
    ROOT / "enrichment-paper/review-loop-20261013/analysis/neighborhood-screen-v1/family-module-tests.tsv",
    ROOT / "results/rebuild_20260729/canonical_manifest_v1/sample_manifest.tsv",
]

def main():
    manifest = []
    for path in INPUT_PATHS:
        if not path.exists():
            raise FileNotFoundError(f"Missing required input file: {path}")
        data = path.read_bytes()
        sha256 = hashlib.sha256(data).hexdigest()
        manifest.append({
            "path": str(path.relative_to(ROOT)),
            "size_bytes": len(data),
            "sha256": sha256
        })
    
    out_path = H7_DIR / "input-manifest.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    print(f"Wrote input manifest with {len(manifest)} entries to {out_path}")

if __name__ == "__main__":
    main()
