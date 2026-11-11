#!/bin/bash
# Usage, inside a Slurm allocation: bash reproduce-derived-v3.sh PINNED_ANALYSIS FRESH_OUTPUT
# Rebuilds derived results from pinned genome/annotation/HMM-search intermediates.
# Counts and probabilities compare exactly; rank correlations permit <=1e-14 roundoff.
# Does not claim to reconstruct missing historical raw reads or unavailable databases.
set -euo pipefail
source_root=$(realpath "$1")
run_root=$2
test ! -e "$run_root"
mkdir -p "$run_root/scripts" "$run_root/reference-annotation-v1"
run_root=$(realpath "$run_root")
py=${EQ_GTDBTK_PYTHON:-python3}   # python of the gtdbtk conda environment
cp "$source_root"/scripts/*.py "$run_root/scripts/"
for name in bakta-cohort-v1 bakta-families-v1 bakta-skani-v1; do
  ln -s "$source_root/$name" "$run_root/$name"
done
for name in historical-members.tsv historical-input-basename-groups.json ont-hifi-pairs.json historical-candidates.faa reference-species-map.json media-recipes-corrected.tsv author-culture-overlay.tsv; do
  cp "$source_root/$name" "$run_root/$name"
done
for name in genomes.json models.json ani.tsv proteins hmm; do
  ln -s "$source_root/reference-annotation-v1/$name" "$run_root/reference-annotation-v1/$name"
done
"$py" "$run_root/scripts/define_lineage_units.py" "$run_root" --genome-dir bakta-cohort-v1 --ani-dir bakta-skani-v1 --prefix bakta-
"$py" "$run_root/scripts/sequence_crosschecks.py" "$run_root"
"$py" "$run_root/scripts/screen_bakta_neighborhoods.py" "$run_root"
"$py" "$run_root/scripts/round2_catalog_audit.py" "$run_root"
"$py" "$run_root/scripts/recovery_breadth.py" "$run_root"
"$py" "$run_root/scripts/recovery_metadata_sensitivity.py" "$run_root"
"$py" "$run_root/scripts/summarize_reference_annotation.py" "$run_root"
"$py" "$run_root/scripts/correct_reference_summary.py" "$run_root"
"$py" "$run_root/scripts/assembly_source_audit.py" "$run_root"
"$py" "$run_root/scripts/compare_derived_tables.py" "$source_root" "$run_root"
