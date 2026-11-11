#!/usr/bin/env python3
"""Compute exact SHA256 checksums, byte sizes, and row counts for all retained H7 artifacts."""

import os
import hashlib
import json
from pathlib import Path

ROOT = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])))
H7_DIR = ROOT / "enrichment-paper/argon-tests-20261014/H7"

def main():
    results = {}
    for path in sorted(H7_DIR.iterdir()):
        if path.is_file() and not path.name.startswith(".") and path.name != "verification_digest.json":
            data = path.read_bytes()
            sha256 = hashlib.sha256(data).hexdigest()
            line_count = len(data.splitlines())
            results[path.name] = {
                "size_bytes": len(data),
                "line_count": line_count,
                "sha256": sha256
            }
            print(f"{path.name:35s}: {len(data):8d} bytes | {line_count:5d} lines | sha256: {sha256[:16]}...")
            
    out_path = H7_DIR / "verification_digest.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nWrote verification digest to {out_path}")

if __name__ == "__main__":
    main()
