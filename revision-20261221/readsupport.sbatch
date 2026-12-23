#!/bin/bash
#SBATCH --job-name=enr-readsupport
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=readsupport.%j.log
set -euo pipefail
module load minimap2/2.31 samtools/1.16.1
D=${EQ_ENRICHMENT_DATA:?set EQ_ENRICHMENT_DATA to the folder with the per-culture read and assembly folders}
PB15=$D/D16/pb/assembly/mags/D16_pb.15/D16_pb.15.fa
PB20=$D/D16/pb/assembly/mags/D16_pb.20/D16_pb.20.fa
ONT3=$D/D16/ont/assembly/mags/D16_ont.3/D16_ont.3.fa
HIFI=$D/D16/pb/fastq/D16_pb.fastq.gz
ONT=$D/D16/ont/fastq/D16_ont.fastq.gz
mkdir -p ref
for v in PB15 PB20 ONT3; do cp -L "${!v}" ref/; printf -v $v "ref/%s" "$(basename "${!v}")"; samtools faidx "${!v}"; done
map () { # name ref reads preset
  [ -s $1.bam.bai ] || { minimap2 -ax $4 -t 14 $2 $3 2>/dev/null | samtools view -b -F 4 - | samtools sort -@ 4 -o $1.bam - && samtools index $1.bam; }
}
map pb15_hifi $PB15 $HIFI map-hifi
map pb15_ont  $PB15 $ONT  map-ont
map ont3_ont  $ONT3 $ONT  map-ont
map ont3_hifi $ONT3 $HIFI map-hifi
map pb20_hifi $PB20 $HIFI map-hifi
map pb20_ont  $PB20 $ONT  map-ont
printf 'locus\tcontig\tposition\tassembly_base\tdepth\treads_matching\treads_mismatching\treads_deleted\treads_with_insertion_after\treads_with_deletion_after\tin_gap\n' > allele_pileup.tsv; : > spanning.tsv
locus () { # label bam ref contig rs re gs ge
  samtools mpileup -f $3 --ff 2308 -q 20 -Q 0 -B -d 0 -r $4:$5-$6 $2.bam | python3 pile.py $1 $7 $8 >> allele_pileup.tsv
  printf "%s\t%s\t" $1 $2 >> spanning.tsv
  samtools view -F 2308 -q 20 $2.bam $4:$5-$6 | python3 span.py $7 $8 >> spanning.tsv
}
for r in hifi ont; do
  locus pb15_kdpA_$r pb15_$r $PB15 contig_156 1819840 1819925 1819866 1819897
  locus pb15_malQ_$r pb15_$r $PB15 contig_156 2627200 2627260 2627234 2627236
  locus ont3_kdpA_$r ont3_$r $ONT3 contig_401 1194165 1194230 1194182 1194213
  locus ont3_malQ_$r ont3_$r $ONT3 contig_401 2001530 2001580 2001554 2001554
  locus pb20_ppgK_$r pb20_$r $PB20 contig_49 964530 964600 964553 964578
done
# D13 HiFi reads on the C-27 assembly: coverage of contig_261
C27=$D/C-27/ont/assembly/C-27_assembly.fa
[ -s d13hifi_c27.bam.bai ] || { minimap2 -ax map-hifi -t 14 $C27 $D/D13/pb/fastq/D13_pb.fastq.gz 2>/dev/null | samtools view -b -F 4 - | samtools sort -@ 4 -o d13hifi_c27.bam - && samtools index d13hifi_c27.bam; }
samtools depth -a -Q 20 -G 2308 -r contig_261 d13hifi_c27.bam | awk 'BEGIN{OFS="\t"}{b=int(($2-1)/1000); s[b]+=$3; n[b]++; if($3>0)c[b]++} END{for(i=0;i in n;i++) print i*1000+1, i*1000+n[i], s[i]/n[i], (c[i]+0)/n[i]}' > d13hifi_contig261_cov1kb.tsv
samtools view -c -F 2308 -q 20 d13hifi_c27.bam contig_261 > d13hifi_contig261_reads.txt
echo DONE
