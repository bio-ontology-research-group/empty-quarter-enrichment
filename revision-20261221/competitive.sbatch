#!/bin/bash
#SBATCH --job-name=enr-competitive
#SBATCH --partition=batch
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=08:00:00
#SBATCH --output=competitive.%j.log
# Read support with whole-culture reads aligned to the whole culture assemblies, so that
# every co-occurring genome competes for each read. Set EQ_ENRICHMENT_DATA to the folder
# that holds the per-culture read and assembly folders (D13, D16).
set -euo pipefail
module load minimap2/2.31 samtools/1.16.1
D=${EQ_ENRICHMENT_DATA:?set EQ_ENRICHMENT_DATA}
mkdir -p ref
cp -L $D/D16/pb/assembly/D16_pb_assembly.fa ref/D16_pb.fa
cp -L $D/D16/ont/assembly/D16_assembly.fa ref/D16_ont.fa
cp -L $D/D13/ont/assembly/D13_assembly.fa ref/D13_ont.fa
for r in D16_pb D16_ont D13_ont; do samtools faidx ref/$r.fa; done
# the genome contigs are contigs of the whole assemblies: same names, same lengths
for x in "D16_pb contig_156 $D/D16/pb/assembly/mags/D16_pb.15/D16_pb.15.fa" "D16_pb contig_49 $D/D16/pb/assembly/mags/D16_pb.20/D16_pb.20.fa" "D16_ont contig_401 $D/D16/ont/assembly/mags/D16_ont.3/D16_ont.3.fa"; do
  set -- $x; samtools faidx ref/$1.fa $2 | grep -v '>' | tr -d '\n' | md5sum | cut -c1-32 > a.md5
  cp -L $3 ref/mag.fa; samtools faidx ref/mag.fa; samtools faidx ref/mag.fa $2 | grep -v '>' | tr -d '\n' | md5sum | cut -c1-32 > b.md5
  printf "%s\t%s\t%s\t%s\n" $1 $2 "$(cat a.md5)" "$(cmp -s a.md5 b.md5 && echo identical || echo DIFFERENT)"
done > contig_identity.tsv
map () { # name ref reads preset
  [ -s $1.bam.bai ] || { minimap2 -ax $4 -t 26 ref/$2.fa $3 2>/dev/null | samtools view -b -F 4 - | samtools sort -@ 6 -m 2G -o $1.bam - && samtools index $1.bam; }
}
map D16_pb_hifi  D16_pb  $D/D16/pb/fastq/D16_pb.fastq.gz   map-hifi
map D16_pb_ont   D16_pb  $D/D16/ont/fastq/D16_ont.fastq.gz map-ont
map D16_ont_hifi D16_ont $D/D16/pb/fastq/D16_pb.fastq.gz   map-hifi
map D16_ont_ont  D16_ont $D/D16/ont/fastq/D16_ont.fastq.gz map-ont
map D13_ont_hifi D13_ont $D/D13/pb/fastq/D13_pb.fastq.gz   map-hifi
map D13_ont_ont  D13_ont $D/D13/ont/fastq/D13_ont.fastq.gz map-ont
printf 'locus\tcontig\tposition\tassembly_base\tdepth\treads_matching\treads_mismatching\treads_deleted\treads_with_insertion_after\treads_with_deletion_after\tin_gap\n' > competitive_pileup.tsv; : > competitive_spanning.tsv
locus () { # label bam ref contig rs re gs ge
  samtools mpileup -f ref/$3.fa --ff 2308 -q 20 -Q 0 -B -d 0 -r $4:$5-$6 $2.bam | python3 pile.py $1 $7 $8 >> competitive_pileup.tsv
  printf "%s\t%s\t" $1 $2 >> competitive_spanning.tsv
  samtools view -F 2308 -q 20 $2.bam $4:$5-$6 | python3 span.py $7 $8 >> competitive_spanning.tsv
}
for r in hifi ont; do
  locus pb15_kdpA_$r D16_pb_$r  D16_pb  contig_156 1819840 1819925 1819866 1819897
  locus pb15_malQ_$r D16_pb_$r  D16_pb  contig_156 2627200 2627260 2627234 2627236
  locus ont3_kdpA_$r D16_ont_$r D16_ont contig_401 1194165 1194230 1194182 1194213
  locus ont3_malQ_$r D16_ont_$r D16_ont contig_401 2001530 2001580 2001554 2001554
  locus pb20_ppgK_$r D16_pb_$r  D16_pb  contig_49  964530  964600  964553  964578
  # split predictions in the two low-depth D13 ONT genomes: label contig end_of_first start_of_second
  while read lab ctg e1 s2; do
    lo=$(( e1 < s2 ? e1 : s2 )); hi=$(( e1 < s2 ? s2 : e1 ))
    locus ${lab}_$r D13_ont_$r D13_ont $ctg $(( lo - 40 )) $(( hi + 40 )) $lo $hi
  done <<LOCI
ont15_K01007 contig_107 1805584 1805562
ont15_K01958 contig_107 1569522 1569467
ont17_K01682 contig_100 584501 584498
ont17_K00600 contig_246 199714 200006
ont17_K01689 contig_246 147081 147168
ont17_K00688a contig_270 532297 532294
ont17_K00688b contig_270 532470 532719
ont17_K00688c contig_270 533144 533798
ont17_K01640 contig_98 630438 630590
LOCI
done
# ppgK of the HiFi genome D16_pb.20 located in the ONT assembly of the same culture
samtools faidx ref/D16_pb.fa contig_49:963600-965300 > ppgK_region.fa
minimap2 -a --cs -x asm5 ref/D16_ont.fa ppgK_region.fa 2>/dev/null | samtools view -F 2308 - > ppgK_region_on_D16_ont.sam
read ctg st en < <(python3 -c "
import re,sys
p=open('ppgK_region_on_D16_ont.sam').readline().split('\t'); st=int(p[3])
print(p[2], st, st+sum(int(a) for a,o in re.findall(r'(\d+)([MDN=X])',p[5]))-1)")
echo "$ctg $st $en" > ppgK_region_on_D16_ont.txt
for r in hifi ont; do
  samtools mpileup -f ref/D16_ont.fa --ff 2308 -q 20 -Q 0 -B -d 0 -r $ctg:$st-$en D16_ont_$r.bam | python3 pile.py ont_ppgK_$r 0 0 > ppgK_on_D16_ont_$r.tsv
  # junction window of the region, added to the per-position table
  awk -F'\t' -v OFS='\t' -v lo=$((st + 930)) -v hi=$((st + 1000)) -v g0=$((st + 953)) -v g1=$((st + 978)) '$3 >= lo && $3 <= hi {$11 = ($3 >= g0 && $3 <= g1); print}' ppgK_on_D16_ont_$r.tsv >> competitive_pileup.tsv
  # reads spanning the gap, carried over from D16_pb.20 by the 1:1 alignment
  off=$((st - 963600))
  printf "%s\t%s\t" ont_ppgK_$r D16_ont_$r >> competitive_spanning.tsv
  samtools view -F 2308 -q 20 D16_ont_$r.bam $ctg:$((964530 + off))-$((964600 + off)) | python3 span.py $((964553 + off)) $((964578 + off)) >> competitive_spanning.tsv
done
rm -f a.md5 b.md5 ref/mag.fa ref/mag.fa.fai
echo DONE
