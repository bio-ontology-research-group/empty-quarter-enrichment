#!/usr/bin/env python3
"""Execute H4 audit script on IBEX via srun and cache results."""
import sys
import os
import json
import subprocess
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

def main():
    print("=== Executing H4 IBEX Whole-Assembly Audit ===")
    payload_file = SCRIPT_DIR / "audit_payload.json"
    audit_script = SCRIPT_DIR / "run_ibex_h4_audit.py"
    output_file = SCRIPT_DIR / "audit_results.json"

    if not payload_file.exists():
        print(f"Error: Payload file {payload_file} does not exist. Run audit_candidate_variable_contigs.py first.", file=sys.stderr)
        sys.exit(1)

    print("Uploading run_ibex_h4_audit.py to IBEX...")
    upload_proc = subprocess.run(
        ["ssh", "ibex", "cat > ~/run_ibex_h4_audit.py"],
        input=audit_script.read_text(encoding="utf-8"),
        text=True,
        capture_output=True
    )
    if upload_proc.returncode != 0:
        print(f"Upload failed: {upload_proc.stderr}", file=sys.stderr)
        sys.exit(1)

    print("Uploading audit_payload.json to IBEX...")
    upload_payload_proc = subprocess.run(
        ["ssh", "ibex", "cat > ~/audit_payload.json"],
        input=payload_file.read_text(encoding="utf-8"),
        text=True,
        capture_output=True
    )
    if upload_payload_proc.returncode != 0:
        print(f"Upload failed: {upload_payload_proc.stderr}", file=sys.stderr)
        sys.exit(1)

    print("Executing run_ibex_h4_audit.py on IBEX via srun (--partition=debug --time=00:25:00)...")
    cmd = "srun --partition=debug --time=00:25:00 --cpus-per-task=4 python3 ~/run_ibex_h4_audit.py ~/audit_payload.json"
    exec_proc = subprocess.run(
        ["ssh", "ibex", cmd],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True
    )

    if exec_proc.returncode != 0:
        print(f"Remote execution failed (code {exec_proc.returncode}):\n{exec_proc.stderr}", file=sys.stderr)
        sys.exit(1)

    stdout = exec_proc.stdout
    # Locate JSON start
    json_start = stdout.find("[\n  {")
    if json_start == -1:
        json_start = stdout.find("[")
    
    if json_start == -1:
        print(f"Failed to find JSON in stdout:\n{stdout[:500]}...", file=sys.stderr)
        sys.exit(1)

    json_str = stdout[json_start:].strip()
    data = json.loads(json_str)

    with open(output_file, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)

    print(f"Successfully audited {len(data)} pairs. Results saved to {output_file} ({output_file.stat().st_size} bytes).")

if __name__ == "__main__":
    main()
