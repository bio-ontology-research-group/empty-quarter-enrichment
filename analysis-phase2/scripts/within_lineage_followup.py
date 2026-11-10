#!/usr/bin/env python3
from pathlib import Path
import csv,json,hashlib,sys,subprocess,shutil,concurrent.futures,os,re
p=Path(sys.argv[1]);base=Path(sys.argv[2]);u=p/'analysis/uniform-metabolism-v1';o=p/'analysis/within-lineage-v1';o.mkdir(exist_ok=True)
for d in ['genomes','proteins','gff','hmm','logs']:(o/d).mkdir(exist_ok=True)
read=lambda f:list(csv.DictReader(f.open(),delimiter='\t'));units=read(base/'analysis/bakta-lineage-units.tsv');inv={r['mag_id']:r for r in read(base/'analysis/bakta-cohort-v1/genome-inventory.tsv')};frozen={r['path']:r for r in json.loads((base/'frozen-inputs-v1/manifest.json').read_text()) if r['role']=='genome'}
ids=sorted({r['genome'] for r in units if r['cohort']=='primary' and r['ani_threshold']=='95' and r['representative'] in ['C-27.9','D16_ont.3']});assert len(ids)==9
manifest=[]
for g in ids:
 src=Path(inv[g]['fasta_path']);dst=o/'genomes'/(g+'.fna');shutil.copy2(src,dst);sha=hashlib.sha256(dst.read_bytes()).hexdigest();assert sha==frozen[str(src)]['sha256']
 manifest.append(dict(genome=g,source=str(src),sha256=sha))
PRO='/ibex/scratch/projects/c2014/rob/miniconda3/envs/instrain/bin/prodigal';HMM='/ibex/scratch/projects/c2014/rob/miniconda3/envs/gapseq-env/bin/hmmsearch'
def gene(g):
 if g in ['C-27.9','D16_ont.3']:
  shutil.copy2(u/'proteins'/(g+'.faa'),o/'proteins'/(g+'.faa'));shutil.copy2(u/'gff'/(g+'.gff'),o/'gff'/(g+'.gff'));return
 with (o/'logs'/(g+'.prodigal.log')).open('w') as f:subprocess.run([PRO,'-i',str(o/'genomes'/(g+'.fna')),'-a',str(o/'proteins'/(g+'.faa')),'-o',str(o/'gff'/(g+'.gff')),'-f','gff','-p','meta','-g','11','-m','-q'],stdout=f,stderr=f,check=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(gene,ids))
with (o/'all-proteins.faa').open('w') as f:
 for g in ids:
  for l in (o/'proteins'/(g+'.faa')).open():f.write('>'+g+'|'+l[1:].split()[0]+'\n' if l.startswith('>') else l)
defs=json.loads((p/'analysis/module-definitions-v1/modules.json').read_text())|json.loads((p/'analysis/module-definitions-v1/component-rules.json').read_text());kos={k for m in ['M00033','KdpABC','M00006'] for k in re.findall(r'K\d{5}',defs[m]['definition'])}|{'K16370','K00850','K21071','K24182','K00918'};models=[m for m in json.loads((u/'models.json').read_text()) if m['ko'] in kos]
def search(m):
 t=m['threshold_record'];cut=str(.8*float(t['threshold']));flags=['--domT',cut,'-E','1000'] if t['score_type']=='domain' else ['-T',cut,'--domE','1000']
 with (o/'logs'/(m['ko']+'.hmm.log')).open('w') as f:subprocess.run([HMM,'--cpu','1','--noali',*flags,'--domtblout',str(o/'hmm'/(m['ko']+'.dom')),m['path'],str(o/'all-proteins.faa')],stdout=f,stderr=f,check=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(search,models))
(o/'receipt.json').write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),genomes=manifest,models=[m['ko'] for m in models],script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),purpose='Within-ANI95-group sequence/annotation concordance; no ecological replication claim'),indent=2)+'\n');print('COMPLETE',len(ids),'genomes',len(models),'profiles')
