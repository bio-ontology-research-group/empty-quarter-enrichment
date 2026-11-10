#!/usr/bin/env python3
from pathlib import Path
import csv,json,sys,hashlib,collections,os
p=Path(sys.argv[1]);base=Path(sys.argv[2]);o=p/'analysis/replicon-followup-v1'
def fasta(f):
 name=None;seq=[]
 for l in f.open():
  if l.startswith('>'):
   if name is not None:yield name,''.join(seq)
   name=l[1:].split()[0];seq=[]
  else:seq.append(l.strip())
 if name is not None:yield name,''.join(seq)
read=lambda f:list(csv.DictReader(f.open(),delimiter='\t'));hits=read(o/'qualifying-alignments.tsv');inv=read(base/'analysis/bakta-cohort-v1/genome-inventory.tsv');groups=collections.defaultdict(list)
for h in hits:groups[(h['sample'],h['platform'],h['sseqid'])].append(h)
rows=[];manifest=[]
for (sample,platform,contig),hh in groups.items():
 whole=dict(fasta(o/'sources'/(sample+'_'+platform+'.fna')))[contig];digest=hashlib.sha256(whole.encode()).hexdigest();members=[]
 for r in inv:
  if (r['sample_id'],r['platform'])!=(sample,platform):continue
  src=Path(r['fasta_path'])
  for name,seq in fasta(src):
   if seq==whole:members.append(r['mag_id'])
 for h in hh:rows.append(dict(**h,contig_sha256=digest,genome_bins=';'.join(members),unbinned=not members))
with (o/'bin-membership.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
# Preserve all bins belonging to the six assembly inputs for rechecking membership.
for r in inv:
 if (r['sample_id'],r['platform']) in {(s,plat) for s,plat,c in groups}:
  src=Path(r['fasta_path']);manifest.append(dict(genome=r['mag_id'],source=str(src),sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
(o/'bin-membership-inputs.json').write_text(json.dumps(manifest,indent=2)+'\n');print([(r['sample'],r['platform'],r['sseqid'],r['genome_bins']) for r in rows])
