#!/usr/bin/env python3
"""Generate provenance.log directly from disk data and verification digests."""

import os
import json
import platform
import sys
from pathlib import Path

ROOT = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])))
H7_DIR = ROOT / "enrichment-paper/argon-tests-20261014/H7"

def main():
    with open(H7_DIR / "input-manifest.json", encoding="utf-8") as f:
        inputs = json.load(f)

    with open(H7_DIR / "verification_digest.json", encoding="utf-8") as f:
        digest = json.load(f)

    lines = [
        "# Provenance Log: H7 Substrate-Linked Genomic Filtering Decision Gate & Analysis",
        "# Date: 2026-10-14",
        "# Host: Linux (KAUST Local Workstation)",
        "",
        "## 1. Computational Environment & Infrastructure",
        f"- Operating System: {platform.system()} {platform.release()} ({platform.machine()})",
        f"- Python Environment: {platform.python_implementation()} {platform.python_version()} ({sys.executable}) via uv",
        "- Planned vs Executed Compute: 100% local tabular evaluation on frozen data; no remote Slurm compute was required or executed.",
        "- Heavy Compute Policy Compliance: All exploratory and testing scripts run in < 15 seconds locally without GPU or heavy memory allocation.",
        "",
        "## 2. Pre-Test Decision Criteria & Standards",
        "- Evaluator: Gemini 3.8 Flash High (Computational Analyst)",
        "- Governing Frameworks:",
        "  * `enrichment-paper/argon-tests-20261014/H7/COORDINATOR-GATE.md`",
        "  * `enrichment-paper/argon-hypotheses-20261014/coordinator/EVALUATION.md`",
        "  * `enrichment-paper/argon-hypotheses-20261014/coordinator/design-overlap.json`",
        "  * `enrichment-paper/argon-hypotheses-20261014/ARGON-HYPOTHESES.md` (Hypothesis 7)",
        "- Core Decision Thresholds & Constraints:",
        "  1. Non-identifiability of Global Broth Effect: Exactly 0 of 21 prefix/substrate strata contain both LB=True and LB=False cultures (`coordinator/design-overlap.json`). Fitting a global broth effect is forbidden.",
        "  2. Fixed-Regime Stratification: Substrate testing is restricted strictly to fixed-prefix, fixed-LB sub-experiments (`60A`: prefix=60, LB=True; `60B`: prefix=60, LB=False; with `41A`: prefix=41, LB=True evaluated as a directional replication check).",
        "  3. Ambiguous LB Discordance: Four culture folder pairs have conflicting LB flags in the experimental ledger (`60-CO-Gs`, `60-NaB-A`, `60-MO-A`, `60-MO-M`). In accordance with coordinator instructions, they are treated as culture-level ambiguous: excluded in the primary analysis, and evaluated under both-coding sensitivities (LB=True and LB=False).",
        "  4. Biochemical Specificity & Mechanistic Linking: Each tested module must directly and mechanistically assay the supplied carbon substrate. Generic aromatic assays like phenylacetate `M00878` (never supplied, paa does not cleave benzoate/phenol, 0/93 complete in cohort) and generic saccharide assays like D-galacturonate `M00631` (pectin hexuronic acid derivative never supplied, uxa does not degrade glucose/sucrose/starch) are audited and disqualified.",
        "  5. Deduplication & Units of Inference: Same-name resequencing folders are collapsed to named cultures ($n=126$). Shared recurrent strains are collapsed to unique ANI99.9 strain clusters ($n=140$ primary clusters, 58 multi-genome clusters) and ANI95 species representatives ($n=93$).",
        "  6. Taxonomic Control & Multiplicity: Substrate regimes heavily sort whole phylogenetic families (e.g. Bacillaceae in Basal, Pseudomonadaceae in minimal media). Multiplicity correction (Holm-Bonferroni and Benjamini-Hochberg FDR) is prespecified across all contrasts, and tests are conditioned on GTDB family.",
        "  7. Feasibility / Stop Gate: Stop if effective strain-collapsed sample size or family-adjusted power is insufficient, or if FDR q >= 0.05. A failed feasibility gate reflects statistical non-identifiability or unobserved effect, not experimental falsification of a biological mechanism.",
        "",
        "## 3. Retained Input Checksums & Byte Sizes",
        "All inputs hashed directly from disk into `input-manifest.json`:"
    ]

    for inp in inputs:
        lines.append(f"- `{inp['path']}`: sha256 {inp['sha256']} ({inp['size_bytes']:,} bytes)")

    lines.extend([
        "",
        "## 4. Execution Chronology & Preserved Commands",
        "1. `build_h7_manifest.py`",
        "   - Command: `uv run python enrichment-paper/argon-tests-20261014/H7/build_h7_manifest.py`",
        "   - Purpose: Ingest all 12 input paths, verify file existence, compute byte sizes and SHA256 checksums, and write `input-manifest.json`.",
        "   - Output: `input-manifest.json` (12 verified files).",
        "2. `build_h7_strata_and_inventory.py`",
        "   - Command: `uv run python enrichment-paper/argon-tests-20261014/H7/build_h7_strata_and_inventory.py`",
        "   - Purpose: Audit all 139 sequencing folders, 126 named cultures, 1,036 total genomes, 380 strict MAGs, 140 ANI99.9 strains, and 93 ANI95 species; audit the 4 discordant cultures (`60-CO-Gs`, `60-NaB-A`, `60-MO-A`, `60-MO-M`); build the 21 strata under Primary Exclusion, Sensitivity Older LB=True, and Sensitivity Resequencing LB=False.",
        "   - Outputs: `h7_discordance_audit.tsv`, `h7_culture_inventory.tsv`, `h7_stratum_table.tsv`.",
        "3. `audit_h7_biochemical_modules.py`",
        "   - Command: `uv run python enrichment-paper/argon-tests-20261014/H7/audit_h7_biochemical_modules.py`",
        "   - Purpose: Perform rigorous chemical and enzymatic audit comparing supplied substrates (benzoate, phenol, crude oil, mineral oil, acetate, pyruvate, glucose, sucrose, starch) against proposed KEGG modules; disqualify non-cognate modules `M00878` and `M00631`.",
        "   - Output: `h7_biochemical_module_audit.tsv`.",
        "4. `test_h7_substrate_filtering.py`",
        "   - Command: `uv run python enrichment-paper/argon-tests-20261014/H7/test_h7_substrate_filtering.py`",
        "   - Purpose: Execute 2x2 Fisher's exact tests, Woolf odds ratios, 95% CIs, Holm-Bonferroni, Benjamini-Hochberg FDR, Cochran-Mantel-Haenszel tests, and 10,000 within-family permutations across 60A, 60B, and 41A across all coding regimes and aggregation levels (culture, strain, species).",
        "   - Outputs: `h7_test_statistics.tsv`, `h7_family_stratified_tests.tsv`, `h7_directional_41a_check.tsv`, `h7_primary_results.json`.",
        "5. `verify_h7_outputs.py`",
        "   - Command: `uv run python enrichment-paper/argon-tests-20261014/H7/verify_h7_outputs.py`",
        "   - Purpose: Read all generated files in `enrichment-paper/argon-tests-20261014/H7/` from disk, calculate byte sizes, line counts, and SHA256 checksums, and record `verification_digest.json`.",
        "   - Output: `verification_digest.json`.",
        "",
        "## 5. Output Verification Digest & Artifact Manifest",
        "All output artifacts hashed directly from disk:"
    ])

    for fname, meta in sorted(digest.items()):
        if fname in ["provenance.log", "RESULT.md", "verification_digest.json"]:
            continue
        lines.append(f"- `{fname}`: sha256 {meta['sha256']} ({meta['size_bytes']:,} bytes, {meta['line_count']} lines)")

    log_path = H7_DIR / "provenance.log"
    log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote provenance log to {log_path}")

if __name__ == "__main__":
    main()
