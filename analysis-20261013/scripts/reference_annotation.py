#!/usr/bin/env python3
import sys,json,csv,subprocess,zipfile,hashlib,os,concurrent.futures
from pathlib import Path
from export_current_cohort import sha
R=Path(sys.argv[1]);O=R/'reference-annotation-v1';O.mkdir(exist_ok=False)
with zipfile.ZipFile(R/'reference-genomes.zip') as z:
 for name in z.namelist():
  if '..' in Path(name).parts or name.startswith('/'):raise ValueError('unsafe zip')
 z.extractall(O/'download')
refsel=json.load(open(R/'selected-references.json'));tax={x['accession']:x['species'] for x in refsel}
inv={r['mag_id']:r for r in csv.DictReader(open(R/'bakta-cohort-v1/genome-inventory.tsv'),delimiter='\t')}
units=list(csv.DictReader(open(R/'bakta-lineage-units.tsv'),delimiter='\t'));genomes=[]
for x in units:
 if x['cohort']!='primary' or x['ani_threshold']!='99.9' or x['genome']!=x['representative']:continue
 g=x['genome'];r=inv[g];species=r['classification'].split(';')[-1][3:].replace('Bacillus_A ','Bacillus ').replace('Paenibacillus_B ','Paenibacillus ')
 if species in set(tax.values()):genomes.append(dict(id=g,origin='enrichment',species=species,fasta=r['fasta_path'],sample=r['sample_id']))
for p in sorted((O/'download/ncbi_dataset/data').glob('GCF_*/*genomic.fna')):
 g=p.parent.name;genomes.append(dict(id=g,origin='reference',species=tax[g],fasta=str(p),sample=g))
assert len([g for g in genomes if g['origin']=='reference'])==len(refsel)
(O/'genomes.json').write_text(json.dumps(genomes,indent=2)+'\n')
(O/'genomes.txt').write_text(''.join(g['fasta']+'\n' for g in genomes))
PRO='/ibex/scratch/projects/c2014/rob/miniconda3/envs/instrain/bin/prodigal';HMM='/ibex/scratch/projects/c2014/rob/miniconda3/envs/gapseq-env/bin/hmmsearch'
for d in ['proteins','gff','logs','hmm']: (O/d).mkdir()
def call(g):
 with open(O/'logs'/(g['id']+'.log'),'w') as f:subprocess.run([PRO,'-i',g['fasta'],'-a',str(O/'proteins'/(g['id']+'.faa')),'-o',str(O/'gff'/(g['id']+'.gff')),'-f','gff','-p','meta','-g','11','-m','-q'],stdout=f,stderr=f,check=True)
 return g['id']
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for i,g in enumerate(ex.map(call,genomes),1):
  if i%20==0:print('gene calls',i,flush=True)
with open(O/'all-proteins.faa','w') as out:
 for g in genomes:
  for line in open(O/'proteins'/(g['id']+'.faa')):
   if line.startswith('>'):out.write('>'+g['id']+'|'+line[1:].split()[0]+'\n')
   else:out.write(line)
KOS='K01546 K01547 K01548 K00836 K06718 K06720 K10674 K00108 K11440 K00499 K00130 K14085 K17755 K00697 K01087 K16055 K06044 K01236 K05343 K02000 K02001 K02002 K05845 K05846 K05847 K02168 K05020 K03451 K03762 K03498 K03499 K03549 K03282 K03442'.split()
DB=Path('/ibex/scratch/projects/c2014/rob/metagenomics/databases/dram');thresholds={r['knum']:r for r in csv.DictReader(open(DB/'kofam_ko_list.tsv'),delimiter='\t')};models=[]
for ko in KOS:
 p=DB/'kofam_profiles/profiles'/(ko+'.hmm');assert p.exists();assert thresholds[ko]['threshold']!='-';models.append(dict(ko=ko,path=str(p),sha256=sha(p),threshold_record=thresholds[ko]))
(O/'models.json').write_text(json.dumps(models,indent=2)+'\n')
def search(m):
 ko=m['ko'];th=m['threshold_record'];flag='--domT' if th['score_type']=='domain' else '-T'
 with open(O/'logs'/(ko+'.log'),'w') as f:subprocess.run([HMM,'--cpu','1','--noali',flag,th['threshold'],'--domtblout',str(O/'hmm'/(ko+'.dom')),m['path'],str(O/'all-proteins.faa')],stdout=f,stderr=f,check=True)
 return ko
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for ko in ex.map(search,models):print('searched',ko,flush=True)
subprocess.run(['/ibex/scratch/projects/c2014/rob/miniconda3/envs/gtdbtk/bin/skani','triangle','-l',str(O/'genomes.txt'),'-t','16','--sparse','--min-af','15','-o',str(O/'ani.tsv')],check=True)
inputs=[dict(id=g['id'],path=g['fasta'],sha256=sha(g['fasta'])) for g in genomes]
(O/'receipt.json').write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=sha(__file__),genomes=len(genomes),inputs=inputs,models=models,prodigal=PRO,hmmsearch=HMM,archive_sha256=sha(R/'reference-genomes.zip')),indent=2)+'\n')
