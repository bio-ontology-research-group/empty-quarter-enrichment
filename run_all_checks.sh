#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

echo "=== [1/4] Running targeted coding-integrity sensitivity and sequence-extraction check ==="
uv run python scripts/revise_osmotic_evidence.py --check

echo "=== [2/4] Running 55-table SHA-256 manifest verification and statistical recomputations ==="
uv run python analysis-phase2/argon-tests-v1/reproduce_h4_h7_tables.py

echo "=== [3/4] Rebuilding all 8 manuscript and supplementary figures from indexed tables ==="
uv run python scripts/plot_narrative_figures.py

echo "=== [4/4] Checking genome records against the Rub' al-Khali Pangenome Reference ==="
uv run python scripts/check_rakpr_concordance.py

echo "=== All checks and figure builds succeeded ==="
