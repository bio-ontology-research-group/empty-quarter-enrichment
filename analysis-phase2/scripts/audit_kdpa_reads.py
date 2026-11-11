#!/usr/bin/env python3
import pysam,csv,json,hashlib,sys,collections,os
from pathlib import Path
p=Path(sys.argv[1]);o=p/'analysis/kdpa-read-support-v1';o.mkdir(exist_ok=True)
root=Path(os.path.expandvars('${IBEX_PROJECT}/EmptyQuarter_Data/cultures/assemblies/assemblies_krish_2025/plate1/assembly_data_metaflye/15_C-21_metaflye'));src=root/'15_C-21.bam';ctg='contig_98';a=2451785;b=2457119
seqs={};name=None
for l in (p/'analysis/within-lineage-v1/genomes/C-21.1.fna').open():
 if l.startswith('>'):name=l[1:].split()[0];seqs[name]=''
 else:seqs[name]+=l.strip()
ref=seqs[ctg];source_ref='';on=False
for l in (root/'assembly.fasta').open():
 if l.startswith('>'):
  if on:break
  on=l[1:].split()[0]==ctg
 elif on:source_ref+=l.strip()
assert source_ref==ref
with pysam.AlignmentFile(str(src),'rb') as inp:
 header=inp.header.to_dict();(o/'source-header.json').write_text(json.dumps(header,indent=2)+'\n');counts=collections.Counter()
 with pysam.AlignmentFile(str(o/'region.bam'),'wb',header=inp.header) as out:
  for read in inp.fetch(ctg,a-1,b):out.write(read);counts['all_region_alignments']+=1
pysam.index(str(o/'region.bam'))
(o/'reference-region.fna').write_text('>'+ctg+'|'+str(a)+'-'+str(b)+'\n'+ref[a-1:b]+'\n')
start=2453350;end=2453800;by_pos={i:dict(bases=collections.Counter(),events=collections.Counter(),names=set()) for i in range(start-1,end)};names=set()
with pysam.AlignmentFile(str(o/'region.bam'),'rb') as inp:
 for read in inp.fetch(ctg,start-1,end):
  if read.flag & (4|256|512|1024|2048) or read.mapping_quality<20:continue
  if read.reference_start>start-1 or read.reference_end<end:continue
  counts['primary_MAPQ20_spanning_junction_window']+=1;names.add(read.query_name)
 for col in inp.pileup(ctg,start-1,end,truncate=True,stepper='nofilter',min_base_quality=0,max_depth=100000):
  pos=col.reference_pos
  for pr in col.pileups:
   read=pr.alignment
   if read.flag & (4|256|512|1024|2048) or read.mapping_quality<20 or pr.is_refskip:continue
   if pr.is_del:by_pos[pos]['bases']['DEL']+=1;continue
   q=pr.query_position
   if q is None or read.query_qualities is None or read.query_qualities[q]<20:continue
   by_pos[pos]['bases'][read.query_sequence[q]]+=1;by_pos[pos]['names'].add(read.query_name)
   if pr.indel>0:by_pos[pos]['events']['INS:'+read.query_sequence[q+1:q+1+pr.indel]]+=1
   elif pr.indel<0:by_pos[pos]['events']['DEL:'+ref[pos+1:pos+1-pr.indel]]+=1
rows=[]
for pos,d in sorted(by_pos.items()):
 bases=d['bases'];rows.append(dict(position_1based=pos+1,reference_base=ref[pos],base_depth=sum(bases[x] for x in 'ACGTN'),reference_base_count=bases[ref[pos]],deletion_depth=bases['DEL'],base_counts=json.dumps(dict(bases),sort_keys=True),anchored_indel_events=json.dumps(dict(d['events']),sort_keys=True),distinct_high_quality_read_names=len(d['names'])))
with (o/'junction-pileup.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
(o/'spanning-read-names.txt').write_text('\n'.join(sorted(names))+'\n')
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
 return h.hexdigest()
receipt=dict(job=os.getenv('SLURM_JOB_ID'),source_bam=str(src),source_bam_bytes=src.stat().st_size,source_bam_sha256=sha(src),source_bai_sha256=sha(Path(str(src)+'.bai')),subset_bam_sha256=sha(o/'region.bam'),source_reference_matches_pinned_genome=True,contig=ctg,region=[a,b],junction_window=[start,end],filters='Primary nonduplicate/non-QC-fail alignments, MAPQ>=20, baseQ>=20; deletion-depth excludes baseQ filter because deleted base has no base quality',counts=dict(counts),spanning_distinct_read_names=len(names),script_sha256=sha(Path(__file__)))
(o/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(dict(counts=counts,spanning_distinct_read_names=len(names))))
