#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

echo "=== [1/6] Running targeted coding-integrity sensitivity and sequence-extraction check ==="
uv run python scripts/revise_osmotic_evidence.py --check

echo "=== [2/6] Running EctABC/KdpABC/ProP linkage census audit (Table S43) ==="
uv run python scripts/audit_osmotic_linkage.py

echo "=== [3/6] Running 55-table SHA-256 manifest verification and statistical recomputations ==="
uv run python analysis-phase2/argon-tests-v1/reproduce_h4_h7_tables.py

echo "=== [4/6] Rebuilding all 8 manuscript and supplementary figures from indexed tables ==="
uv run python scripts/plot_narrative_figures.py

echo "=== [5/6] Checking genome records against the Rub' al-Khali Pangenome Reference ==="
uv run python scripts/check_rakpr_concordance.py

echo "=== [6/6] Verifying key manuscript numerical assertions against S38-S43 ==="
uv run python scripts/check_manuscript_numbers.py

echo "=== All checks and figure builds succeeded ==="
