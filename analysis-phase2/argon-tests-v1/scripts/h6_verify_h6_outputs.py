#!/usr/bin/env python3
"""Verify all H6 generated files, hashes, sizes, and row counts directly from disk.

Emits:
- verification_digest.json
"""

import os
import csv
import hashlib
import json
from pathlib import Path

H6_DIR = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])) + "/enrichment-paper/argon-tests-20261014/H6")

def get_file_info(p):
    data = p.read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    size = len(data)
    row_count = None
    if p.suffix == ".tsv":
        with open(p, "r", encoding="utf-8", errors="replace") as f:
            reader = csv.reader(f, delimiter="\t")
            rows = list(reader)
            row_count = len(rows) - 1 if rows else 0
    return {
        "filename": p.name,
        "path": str(p),
        "size_bytes": size,
        "sha256": sha,
        "row_count": row_count
    }

def main():
    target_extensions = [".json", ".tsv", ".py", ".md", ".log"]
    all_files = sorted([
        p for p in H6_DIR.iterdir()
        if p.is_file() and p.suffix in target_extensions and not p.name.startswith(".")
    ])

    digest = {}
    print("=== Verifying H6 Artifacts ===")
    for p in all_files:
        info = get_file_info(p)
        digest[p.name] = info
        rc_str = f"({info['row_count']} rows)" if info["row_count"] is not None else ""
        print(f"  {p.name:35s} | {info['size_bytes']:8d} bytes | sha256: {info['sha256'][:16]}... {rc_str}")

    digest_path = H6_DIR / "verification_digest.json"
    with open(digest_path, "w", encoding="utf-8") as f:
        json.dump(digest, f, indent=2)

    print(f"\nSaved verification digest to {digest_path} ({len(digest)} files verified).")

if __name__ == "__main__":
    main()
