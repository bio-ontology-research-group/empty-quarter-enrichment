# Enrichment paper: rebuild the statistics, the figures and the checks from the result tables.
#
#   make            recompute the tests from the 65 indexed tables, rebuild the 8 figures, run all checks (minutes)
#   make upstream   NOT AVAILABLE as one chain; prints what it would have to do
#
# State (22 Dec 2026). `make` is run_all_checks.sh and is tested. The steps from the genomes to the 65 tables
# were run as separate jobs during the study; their scripts are archived in analysis-20261013/scripts,
# analysis-phase2/scripts and analysis-phase2/argon-tests-v1/scripts, but they were written for the folders of
# those runs and no script runs them in order. A forward chain has to be written from the Methods:
#   1. select the enrichment genomes from the catalogue release (520 catalogue genomes, 516 below its threshold);
#   2. Bakta annotation; lineage units (bakta-lineage-units.tsv);
#   3. module calls for the osmotic systems (module_logic.py) and per-lineage prevalence contrasts (Tables S31);
#   4. replicon location of the loci and the secondary replicon of C-27.9 (replicon_*.py, revision-20261123);
#   5. coding integrity of kdpA (h6_*.py, audit_kdpa_reads.py, revise_osmotic_evidence.py);
#   6. reference genomes and translated searches (reference_*.py, select_phylogenetic_references.py);
#   7. the tables of table-index.tsv, then `make`.
# The numbers in the manuscript are typed in the text.
.PHONY: all upstream
all:
	bash run_all_checks.sh
	git checkout -- publication-figures 2>/dev/null || true   # figure files are rebuilt byte-different; keep the tracked ones
upstream:
	@sed -n '6,17p' Makefile; exit 1
