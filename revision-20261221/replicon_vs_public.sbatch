#!/bin/bash
#SBATCH --job-name=enr-replicon
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=replicon_vs_public.%j.log
# The C-27.9 secondary replicon against the public Novosphingobium sp. RL4 plasmid CP141945.1.
# public_replicon.fa is CP141945.1 in FASTA (NCBI nuccore). Set EQ_ENRICHMENT_DATA as for the other jobs.
set -euo pipefail
module load minimap2/2.31 samtools/1.16.1
D=${EQ_ENRICHMENT_DATA:?set EQ_ENRICHMENT_DATA}
cp -L $D/C-27/ont/assembly/C-27_assembly.fa ref_c27.fa; samtools faidx ref_c27.fa
samtools faidx ref_c27.fa contig_261 > contig_261.fa
minimap2 -cx asm20 --cs -t 4 public_replicon.fa contig_261.fa > contig_261_vs_CP141945.paf 2> /dev/null
# aligned length (>= 1 kb blocks), matches, and union of covered query positions
awk 'BEGIN{OFS="\t"} $11>=1000{print $1,$3,$4,$5,$6,$8,$9,$10,$11,$10/$11}' contig_261_vs_CP141945.paf | sort -k2,2n > contig_261_vs_CP141945.blocks.tsv
rm -f ref_c27.fa ref_c27.fa.fai
echo DONE
