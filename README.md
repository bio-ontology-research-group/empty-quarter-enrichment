# Reproducibility Bundle: Replicon linkage and coding-sequence integrity at genetic loci associated with osmotic homeostasis in Empty Quarter bacteria

**Authors:** Krishnakumar Sivakumar, Tiannyu Wang, Alejandra Lopez-Velazquez, Kexin Niu, Marwa Abdelhakim, Rund Tawfiq, Magnus Rueping, and Robert Hoehndorf  
**ENA Study:** `PRJEB111735`

## Relation to the Rub' al-Khali Pangenome Reference

The Rub' al-Khali Pangenome Reference (RAK-PR v1.0.0, frozen at 722 genomes; Lopez-Velazquez et al., "Cultured bacterial genomes, pangenome graphs and a knowledge graph from the Rub' al-Khali"; ENA study `PRJEB111735`) is the reference record for the cultures, sequencing runs, assemblies, quality tiers and species clusters analysed here. The genomes of this study are the RAK-PR assemblies. `rakpr/` holds the RAK-PR deposit tables, and `scripts/check_rakpr_concordance.py` confirms that all 1,036 exported genomes of Suppl. Table S38c agree with them: 520 are RAK-PR catalogue genomes with matching quality tier, run and assembly accession, including all 380 strict-screen genomes, and 516 are listed by RAK-PR below its quality threshold.

## Contents

1. **`table-index.tsv` and 65 Supporting Tables (`S1`–`S53`)**
   - All 65 supporting TSV tables are stored both at their exact repository-relative paths (`tables/`, `analysis-20261013/`, `analysis-phase2/`, `revision-20261020/`, `revision-20261123/`, `revision-20261221/`) for automated script execution and in a flat **`supplementary-tables/`** directory (`S01_...` through `S53_...`) with **`supplementary-tables/MANIFEST.tsv`** for direct browsing.
2. **Primary Verifiers and Figure Generator**
   - `scripts/revise_osmotic_evidence.py`: Recomputes the targeted split-`kdpA` coding-integrity sensitivity (`S39`–`S40`), extracts the complete `C-27.9` secondary-replicon Bakta feature table (`S41`) and `malQ` local sequence contexts (`S42`) from `revision-20261020/sources/`, and verifies all input/output SHA-256 digests (`--check`).
   - `analysis-phase2/argon-tests-v1/reproduce_h4_h7_tables.py`: Verifies the SHA-256 checksums of all 65 indexed tables in `table-index.tsv` and recomputes the retained-summary assertions, 13 osmotic-module contrasts (`S31`), 4 composite contrasts (`S31b`), 5 lineage-level protein isoelectric-point OLS models (`S32c`), within-stratum substrate Fisher tests (`S36`–`S36b`), and companion-catalogue crosswalk totals (`S38`–`S38c`).
   - `scripts/plot_narrative_figures.py`: Rebuilds all four main figures (`publication-figures/study-recovery.pdf`, `osmotic-repertoires.pdf`, `replicon-organization.pdf`, `coding-integrity.pdf`) and all four supplementary figures (`supplement-span-accounting.pdf`, `supplement-recovery.pdf`, `current-gene-maps-print.pdf`, `platform-concordance-print.pdf`) directly from the indexed tables.
   - `scripts/audit_osmotic_linkage.py`: Recomputes the whole-panel EctABC/KdpABC/ProP linkage census (`S43`, `revision-20261105/osmotic-linkage-census.tsv`) from the frozen KOfam hit tables.
   - `scripts/check_rakpr_concordance.py`: Verifies all 1,036 exported genome records against the frozen 722-genome RAK-PR deposit tables in `rakpr/`.
   - `scripts/check_manuscript_numbers.py`: Verifies key reported quantities and bounds (`S33`, `S38`–`S53`, `CO-1` status, `D3=17`, CI bounds `<= 0.24`, `193,401` bp, `520`/`380`/`93`) against the indexed tables (and against `manuscript-text.tex` when run from the manuscript repository).
3. **Source Sequence Extracts and Phylogeny**
   - `revision-20261020/sources/`: Source Bakta feature table (`C-27.9.tsv`) and assemblies (`D16_ont.3.fna`, `D16_pb.15.fna`) used by `scripts/revise_osmotic_evidence.py`.
   - `analysis-phase2/phylogeny-v1/`: 93-representative GTDB-Tk `bac120` marker alignment (`species93_bac120.faa`) and FastTree v2.2.0 Newick phylogeny (`species93_bac120.fasttree.nwk`).
   - `analysis-20261013/scripts/`, `analysis-phase2/scripts/`, and `analysis-phase2/argon-tests-v1/scripts/`: Archived upstream workflow scripts.

## Site-specific paths

The archived upstream workflow scripts were run on the KAUST IBEX cluster and on the authors' workstations. They read their locations from environment variables instead of absolute paths: `EQ_REPO_ROOT` (this bundle; default: resolved from the script location), `EQ_WORKBENCH_ROOT` (root of the original workbench tree used by the `argon-tests-v1` scripts; default: this bundle), `EQ_ANALYSIS_DIR` (H5 analysis directory; default `analysis`), `IBEX_SCRATCH` and `IBEX_PROJECT` (scratch and project storage holding `EmptyQuarter_Data/`), `EQ_FUNCTIONAL_ANALYSIS`, `EQ_METAGENOMICS_SCRATCH` and `EQ_REVIEW_LOOP_DIR` (original working trees), `CONDA_ROOT` (conda installation with the `instrain`, `gapseq-env` and `gtdbtk` environments), `GTDBTK_REFERENCE` (GTDB-Tk reference data), `EQ_GTDBTK_PYTHON` (Python of the `gtdbtk` environment; default `python3`) and `MINIMAP2` (default `minimap2`). The same placeholders (for example `${IBEX_SCRATCH}/EmptyQuarter_Data/...`) replace the cluster prefixes in the path columns of the provenance tables. None of these are needed for `run_all_checks.sh`.

## Installation

The checks need Python 3.10 or later and the pinned packages in `pyproject.toml` (`uv.lock`) or `requirements.txt`. With [uv](https://docs.astral.sh/uv/), `uv sync` creates the environment; `run_all_checks.sh` and `make` call `uv run`. The cluster jobs in `revision-20261123/` and `revision-20261221/` use minimap2 v2.31 and SAMtools v1.16.1.

## Quick Verification

From the root of this bundle, run:

```bash
bash run_all_checks.sh
```

Or run the three steps individually with `uv` (or Python >= 3.10 with `numpy`, `scipy`, `pandas`, `statsmodels`, and `matplotlib`):

```bash
uv run python scripts/revise_osmotic_evidence.py --check
uv run python analysis-phase2/argon-tests-v1/reproduce_h4_h7_tables.py
uv run python scripts/plot_narrative_figures.py
```

## Checksums of scripts in provenance receipts

The cluster scripts in this package read their locations from environment variables. Script checksums recorded in the provenance receipts are those of these path-neutral scripts, so every recorded checksum can be verified against a file in this package.

## Robustness and read-support analyses (`revision-20261221/`)

- `scripts/coding_integrity_all_modules.py`: coding-integrity rules (internal splits, genes at contig ends) applied to every focal and reference genome and all 13 osmotic modules, re-evaluated from the module definitions in `analysis-phase2/module-definitions-v1/`. Outputs: `coding-integrity-all-modules.tsv`, `coding-integrity-calls-lost.tsv`, `coding-integrity-hit-classes.tsv`.
- `scripts/module_contrast_block_bootstrap.py`: block bootstrap of the 13 module contrasts and the structure of the reference panels. Outputs: `module-contrast-block-bootstrap.tsv`, `reference-panel-structure.tsv`.
- `scripts/split_screen.py`: the split-prediction screen (Table S33) and the KO categories split only in reference genomes (`split-screen-reference-only.tsv`).
- `readsupport.sbatch`, `competitive.sbatch`, `replicon_vs_public.sbatch`, `pile.py`, `span.py`: cluster jobs for base-level read support at the kdpA, malQ and ppgK loci and at the split predictions of two low-depth genomes, with reads aligned to single genomes and to the whole culture assemblies, and for the comparison of the C-27.9 secondary replicon with the public plasmid CP141945.1. The jobs read the data folder from `EQ_ENRICHMENT_DATA`.
- `revision-20261105/`: whole-panel linkage census (Table S43).
- `revision-20261123/replicon-read-support/`: rotation of the C-27.9 replicon contig, read mapping and the read-support summary (Table S52).

## Citation

Please cite the article named in the title of this file and the release of this package that it uses (https://github.com/bio-ontology-research-group/empty-quarter-enrichment/releases). The code is distributed under the terms in `LICENSE`.
