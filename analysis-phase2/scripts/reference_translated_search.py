#!/usr/bin/env python3
"""R4 sensitivity: focal proteins against reference DNA, bypassing gene prediction and KO score thresholds."""
from pathlib import Path
import csv,json,subprocess,hashlib,sys,os
p=Path(sys.argv[1]);u=p/'analysis/uniform-metabolism-v1';o=p/'analysis/reference-translated-v1';o.mkdir(exist_ok=True)
read=lambda f:list(csv.DictReader(f.open(),delimiter='\t'))
def fasta(f):
 name=None;seq=[]
 for l in f.open():
  if l.startswith('>'):
   if name is not None:yield name,''.join(seq)
   name=l[1:].split()[0];seq=[]
  else:seq.append(l.strip())
 if name is not None:yield name,''.join(seq)
cases={'C-27.9':{'K06718','K00836','K06720','K10674'},'P-G.22':{'K02000','K02001','K02002','K05845','K05846','K05847'},'NaB-G.1':{'K01546','K01547','K01548'},'D16_ont.3':{'K01546','K01547','K01548','K00036','K00033','K01057'}}
evidence=read(p/'analysis/metabolism-summary-v1/gene-profile-evidence.tsv');panels=read(p/'analysis/metabolism-summary-v1/reference-panels.tsv');manifest=[];best=[]
exe='/ibex/scratch/projects/c2014/rob/miniconda3/envs/gapseq-env/bin/tblastn';fields='qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen'.split()
for focal,kos in cases.items():
 seqs=dict(fasta(u/'proteins'/(focal+'.faa')));queries={r['protein'] for r in evidence if r['genome']==focal and r['ko'] in kos and float(r['ratio'])>=1}
 q=o/(focal+'.queries.faa');q.write_text(''.join('>'+n+'\n'+seqs[n].rstrip('*')+'\n' for n in sorted(queries)))
 annotations={n:','.join(sorted({r['ko'] for r in evidence if r['genome']==focal and r['protein']==n and r['ko'] in kos and float(r['ratio'])>=1})) for n in queries}
 for ref in sorted({r['reference'] for r in panels if r['focal']==focal and r['available']=='True'}):
  dna=u/'genomes'/(ref+'.fna');out=o/(focal+'--'+ref+'.tsv')
  with out.open('w') as f:subprocess.run([exe,'-query',str(q),'-subject',str(dna),'-seg','no','-evalue','10','-max_target_seqs','10000','-outfmt','6 '+' '.join(fields),'-num_threads','4'],stdout=f,check=True)
  hits=list(csv.DictReader(out.open(),fieldnames=fields,delimiter='\t'))
  for n in sorted(queries):
   hh=sorted((h for h in hits if h['qseqid']==n),key=lambda x:-float(x['bitscore']));h=hh[0] if hh else {k:'' for k in fields};best.append(dict(focal=focal,reference=ref,protein=n,kos=annotations[n],**h,query_coverage=(abs(int(h['qend'])-int(h['qstart']))+1)/int(h['qlen']) if hh else 0))
  manifest.append(dict(focal=focal,reference=ref,reference_sha256=hashlib.sha256(dna.read_bytes()).hexdigest(),queries_sha256=hashlib.sha256(q.read_bytes()).hexdigest()))
with (o/'best-hits.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(best[0]),delimiter='\t');w.writeheader();w.writerows(best)
(o/'receipt.json').write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),version=subprocess.check_output([exe,'-version'],text=True),inputs=manifest,interpretation='Best local translated hit; homology is not orthology or pathway completeness; E<=10 preserves weak alternatives.'),indent=2)+'\n');print('COMPLETE',len(best))
