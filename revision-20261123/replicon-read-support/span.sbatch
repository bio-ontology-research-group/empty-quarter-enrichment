#!/bin/bash
#SBATCH --job-name=enr-replicon-span
#SBATCH --partition=batch
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=span.%j.log
set -euo pipefail
module load minimap2/2.31
D=${IBEX_SCRATCH}/EmptyQuarter_Data/processed/sequencing-results/enrichment/C-27/ont
python3 rotate.py $D/assembly/C-27_assembly.fa contig_261 20000 ref_rot.fa
minimap2 -t 8 -cx map-ont --secondary=no ref_rot.fa $D/fastq/C-27.fastq.gz > c27.paf
python3 span.py c27.paf contig_261 20000 > replicon_read_support.tsv
cat replicon_read_support.tsv
