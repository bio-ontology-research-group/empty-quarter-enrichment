#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

echo "=== [1/7] Running targeted coding-integrity sensitivity and sequence-extraction check ==="
uv run python scripts/revise_osmotic_evidence.py --check

echo "=== [2/7] Running EctABC/KdpABC/ProP linkage census audit (Table S43) ==="
uv run python scripts/audit_osmotic_linkage.py

echo "=== [3/7] Running 65-table SHA-256 manifest verification and statistical recomputations ==="
uv run python analysis-phase2/argon-tests-v1/reproduce_h4_h7_tables.py

echo "=== [4/7] Rebuilding all 8 manuscript and supplementary figures from indexed tables ==="
uv run python scripts/plot_narrative_figures.py

echo "=== [5/7] Checking genome records against the Rub' al-Khali Pangenome Reference ==="
uv run python scripts/check_rakpr_concordance.py

echo "=== [6/7] Verifying key manuscript numerical assertions against S33 and S38-S53 ==="
uv run python scripts/check_manuscript_numbers.py

echo "=== [7/7] Recomputing coding-integrity rules, block bootstrap and the split screen ==="
before=$(cat revision-20261221/coding-integrity-*.tsv revision-20261221/module-contrast-block-bootstrap.tsv revision-20261221/tested-definitions.tsv revision-20261221/competitive_summary.tsv revision-20261221/split-screen-reference-only.tsv analysis-phase2/argon-tests-v1/h6-candidate-split-ko-audit.tsv | sha256sum)
uv run python scripts/split_screen.py
uv run python scripts/coding_integrity_all_modules.py
uv run python scripts/module_contrast_block_bootstrap.py
uv run python revision-20261221/summarise_pileups.py
after=$(cat revision-20261221/coding-integrity-*.tsv revision-20261221/module-contrast-block-bootstrap.tsv revision-20261221/tested-definitions.tsv revision-20261221/competitive_summary.tsv revision-20261221/split-screen-reference-only.tsv analysis-phase2/argon-tests-v1/h6-candidate-split-ko-audit.tsv | sha256sum)
[ "$before" = "$after" ] || { echo "recomputed tables differ from the archived ones"; exit 1; }

echo "=== All checks and figure builds succeeded ==="
