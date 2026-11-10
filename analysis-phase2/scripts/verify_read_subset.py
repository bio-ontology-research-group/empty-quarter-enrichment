#!/usr/bin/env python3
"""Independent aligned-pair check from retained regional BAM, without full source BAM."""
from pathlib import Path
import pysam,csv,json,sys,collections,hashlib,os
p=Path(sys.argv[1]);d=p/'analysis/kdpa-read-support-v1';rows=list(csv.DictReader((d/'junction-pileup.tsv').open(),delimiter='\t'));positions={int(r['position_1based'])-1:r for r in rows};counts={pos:collections.Counter() for pos in positions};names={pos:set() for pos in positions};spanning=set();a=min(positions);b=max(positions)+1
with pysam.AlignmentFile(str(d/'region.bam'),'rb') as bam:
 for read in bam.fetch('contig_98',a,b):
  if read.flag & (4|256|512|1024|2048) or read.mapping_quality<20:continue
  if read.reference_start<=a and read.reference_end>=b:spanning.add(read.query_name)
  for q,r in read.get_aligned_pairs():
   if r not in positions:continue
   if q is None:counts[r]['DEL']+=1
   elif read.query_qualities is not None and read.query_qualities[q]>=20:counts[r][read.query_sequence[q]]+=1;names[r].add(read.query_name)
mismatches=[]
for pos,row in positions.items():
 expected=json.loads(row['base_counts']);got=dict(counts[pos]);assert got==expected,(pos,got,expected)
 assert len(names[pos])==int(row['distinct_high_quality_read_names'])
assert sorted(spanning)==(d/'spanning-read-names.txt').read_text().splitlines()
o=p/'provenance/read-subset-reproduction.json';o.write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),positions_verified=len(rows),distinct_spanning_reads=len(spanning),method='Independent get_aligned_pairs iteration compared with original pileup output; no full source BAM required',base_counts_and_names_identical=True,anchored_indel_alleles_recomputed=False,regional_bam_sha256=hashlib.sha256((d/'region.bam').read_bytes()).hexdigest(),pysam_version=pysam.__version__),indent=2)+'\n');print('PASS',len(rows),len(spanning))
