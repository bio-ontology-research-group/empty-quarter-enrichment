#!/usr/bin/env python3
from pathlib import Path
import json,csv,sys,collections,hashlib
p=Path(sys.argv[1]);o=p/'analysis/within-lineage-v1';u=p/'analysis/uniform-metabolism-v1';models={m['ko']:m for m in json.loads((u/'models.json').read_text())};receipt=json.loads((o/'receipt.json').read_text());genes={};sequences={}
def fasta(path):
 name=None;seq=[]
 for l in path.open():
  if l.startswith('>'):
   if name is not None:yield name,''.join(seq)
   name=l[1:].strip();seq=[]
  else:seq.append(l.strip())
 if name is not None:yield name,''.join(seq)
for g in receipt['genomes']:
 gid=g['genome']
 for header,seq in fasta(o/'proteins'/(gid+'.faa')):
  t=header.split(' # ');key=gid+'|'+t[0];genes[key]=dict(genome=gid,protein=t[0],contig=t[0].rsplit('_',1)[0],start=int(t[1]),end=int(t[2]),strand=t[3],attributes=t[4],amino_acids=len(seq.rstrip('*')),protein_sha256=hashlib.sha256(seq.rstrip('*').encode()).hexdigest());sequences[key]=seq
rows=[];kos=collections.defaultdict(set);selected=set()
for ko in receipt['models']:
 th=models[ko]['threshold_record'];threshold=float(th['threshold']);best={}
 for l in (o/'hmm'/(ko+'.dom')).open():
  if l.startswith('#') or not l.strip():continue
  t=l.split();score=float(t[13] if th['score_type']=='domain' else t[7]);key=t[0]
  r=dict(**genes[key],ko=ko,score=score,threshold=threshold,ratio=score/threshold,hmm_start=int(t[15]),hmm_end=int(t[16]),hmm_length=int(t[5]),primary=score>=threshold)
  if key not in best or score>best[key]['score']:best[key]=r
 for key,r in best.items():
  rows.append(r);selected.add(key)
  if r['primary']:kos[r['genome']].add(ko)
def write(name,rows):
 with (o/name).open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
write('gene-evidence.tsv',rows)
summary=[]
for g in sorted(kos):
 rr=[r for r in rows if r['genome']==g and r['primary']];aa=[r for r in rr if r['ko']=='K01546'];summary.append(dict(genome=g,ectABC={'K00836','K06718','K06720'}<=kos[g],kdpABC_KOs={'K01546','K01547','K01548'}<=kos[g],zwf_gnd={'K00036','K00033'}<=kos[g],K16370='K16370' in kos[g],kdpA_hits=len(aa),kdpA_amino_acid_lengths=';'.join(str(r['amino_acids']) for r in aa),kdpA_hmm_intervals=';'.join(str(r['hmm_start'])+'-'+str(r['hmm_end']) for r in aa)))
write('lineage-concordance.tsv',summary)
with (o/'hit-proteins.faa').open('w') as f:
 for k in sorted(selected):f.write('>'+k+'\n'+sequences[k]+'\n')
with (o/'kdp-regions.fna').open('w') as f:
 for g in receipt['genomes']:
  gid=g['genome'];rr=[r for r in rows if r['genome']==gid and r['ko'] in ['K01546','K01547','K01548'] and r['primary']]
  for header,seq in fasta(o/'genomes'/(gid+'.fna')):
   contig=header.split()[0];cc=[r for r in rr if r['contig']==contig]
   if cc:
    a=max(1,min(r['start'] for r in cc)-500);b=min(len(seq),max(r['end'] for r in cc)+500)
    f.write('>'+gid+'|'+contig+'|'+str(a)+'-'+str(b)+'\n'+seq[a-1:b]+'\n')
print('Concordance',len(summary),'genomes;',len(rows),'gene hits')
