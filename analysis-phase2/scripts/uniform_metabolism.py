#!/usr/bin/env python3
"""Uniform gene prediction and thresholded profile evidence, with frozen inputs."""
from pathlib import Path
import sys,csv,json,hashlib,subprocess,zipfile,concurrent.futures,os,shutil,time
P=Path(sys.argv[1]);BASE=Path(sys.argv[2]);A=BASE/'analysis';O=P/'analysis/uniform-metabolism-v1';O.mkdir(parents=True,exist_ok=True)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
rd=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
for name in ['download','genomes','proteins','gff','logs','models','hmm']:(O/name).mkdir(exist_ok=True)
zip_path=P/'analysis/public-references-v1/genomes.zip'
if not (O/'download/unpacked.ok').exists():
 with zipfile.ZipFile(zip_path) as z:
  for n in z.namelist():assert not n.startswith('/') and '..' not in Path(n).parts
  z.extractall(O/'download')
 (O/'download/unpacked.ok').write_text(sha(zip_path)+'\n')
inv={r['mag_id']:r for r in rd(A/'bakta-cohort-v1/genome-inventory.tsv')};units=rd(A/'bakta-lineage-units.tsv');foc={r['mag_id'] for r in rd(A/'catalog-audit-v2/unassigned-species-representatives.tsv')};genomes=[]
for u in units:
 if u['cohort']=='primary' and u['ani_threshold']=='95' and u['genome']==u['representative']:
  g=u['genome'];r=inv[g];dest=O/'genomes'/(g+'.fna')
  if not dest.exists():shutil.copy2(r['fasta_path'],dest)
  genomes.append(dict(id=g,origin='enrichment',focal=g in foc,fasta=str(dest),source=r['fasta_path'],sha256=sha(dest),taxonomy=r['classification'],completeness=r['completeness'],contamination=r['contamination']))
assert len(genomes)==93 and sum(g['focal'] for g in genomes)==26
refs=(P/'analysis/reference-selection-v1/accessions.txt').read_text().split();files={f.parent.name:f for f in (O/'download/ncbi_dataset/data').glob('*/*genomic.fna')};missing=[]
for g in refs:
 if g not in files:missing.append(g);continue
 src=files[g];dest=O/'genomes'/(g+'.fna')
 if not dest.exists():shutil.copy2(src,dest)
 genomes.append(dict(id=g,origin='reference',focal=False,fasta=str(dest),source=str(src),sha256=sha(dest),taxonomy='',completeness='',contamination=''))
(O/'genomes.json').write_text(json.dumps(genomes,indent=2)+'\n');(O/'missing-downloads.json').write_text(json.dumps(missing,indent=2)+'\n');(O/'genomes.txt').write_text(''.join(g['fasta']+'\n' for g in genomes))
PRO='/ibex/scratch/projects/c2014/rob/miniconda3/envs/instrain/bin/prodigal';HMM='/ibex/scratch/projects/c2014/rob/miniconda3/envs/gapseq-env/bin/hmmsearch';SKANI='/ibex/scratch/projects/c2014/rob/miniconda3/envs/gtdbtk/bin/skani'
workers=min(32,max(1,int(os.getenv('SLURM_CPUS_PER_TASK','16'))//2))
def call(g):
 done=O/'logs'/(g['id']+'.gene.ok')
 if done.exists():return g['id']
 with open(O/'logs'/(g['id']+'.gene.log'),'w') as out:subprocess.run([PRO,'-i',g['fasta'],'-a',str(O/'proteins'/(g['id']+'.faa')),'-o',str(O/'gff'/(g['id']+'.gff')),'-f','gff','-p','meta','-g','11','-m','-q'],stdout=out,stderr=out,check=True)
 done.write_text('done\n');return g['id']
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
 for i,g in enumerate(ex.map(call,genomes),1):
  if i%20==0:print('gene calls',i,flush=True)
protein_count=0
with open(O/'all-proteins.faa','w') as out:
 for g in genomes:
  for line in open(O/'proteins'/(g['id']+'.faa')):
   if line.startswith('>'):out.write('>'+g['id']+'|'+line[1:].split()[0]+'\n');protein_count+=1
   else:out.write(line)
DB=Path('/ibex/scratch/projects/c2014/rob/metagenomics/databases/dram');thp=DB/'kofam_ko_list.tsv';ths={r['knum']:r for r in rd(thp)};models=[];unassayed=[]
shutil.copy2(thp,O/'models/kofam_ko_list.tsv')
for ko in (P/'analysis/module-definitions-v1/kos.txt').read_text().split():
 src=DB/'kofam_profiles/profiles'/(ko+'.hmm')
 if ko not in ths or ths[ko]['threshold']=='-' or not src.exists():unassayed.append(dict(ko=ko,reason='missing model or calibrated threshold',threshold_record=ths.get(ko)));continue
 dest=O/'models'/(ko+'.hmm')
 if not dest.exists():shutil.copy2(src,dest)
 models.append(dict(ko=ko,path=str(dest),source=str(src),sha256=sha(dest),threshold_record=ths[ko]))
(O/'models.json').write_text(json.dumps(models,indent=2)+'\n');(O/'unassayed-models.json').write_text(json.dumps(unassayed,indent=2)+'\n');print('genomes',len(genomes),'proteins',protein_count,'models',len(models),'unassayed',len(unassayed),flush=True)
def search(m):
 ko=m['ko'];th=m['threshold_record'];done=O/'logs'/(ko+'.hmm.ok')
 if done.exists():return ko
 # Retain borderline hits at 80% of the model threshold for a labelled sensitivity.
 cutoff=str(float(th['threshold'])*.8);flags=['--domT',cutoff,'-E','1000'] if th['score_type']=='domain' else ['-T',cutoff,'--domE','1000']
 with open(O/'logs'/(ko+'.hmm.log'),'w') as out:subprocess.run([HMM,'--cpu','1','--noali',*flags,'--domtblout',str(O/'hmm'/(ko+'.dom')),m['path'],str(O/'all-proteins.faa')],stdout=out,stderr=out,check=True)
 done.write_text('done\n');return ko
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
 for i,ko in enumerate(ex.map(search,models),1):
  if i%10==0:print('searched',i,'/',len(models),ko,flush=True)
if not (O/'ani.tsv').exists():subprocess.run([SKANI,'triangle','-l',str(O/'genomes.txt'),'-t',os.getenv('SLURM_CPUS_PER_TASK','16'),'--sparse','--min-af','15','-o',str(O/'ani.tsv')],check=True)
receipt=dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=sha(__file__),genomes=len(genomes),enrichment_genomes=93,focal_genomes=26,reference_genomes=len(genomes)-93,missing_downloads=missing,proteins=protein_count,models=len(models),unassayed_models=unassayed,inputs=genomes,models_manifest_sha256=sha(O/'models.json'),module_definitions_sha256=sha(P/'analysis/module-definitions-v1/modules.json'),component_rules_sha256=sha(P/'analysis/module-definitions-v1/component-rules.json'),prodigal=PRO,hmmsearch=HMM,archive_sha256=sha(zip_path),parameter_note='HMM reporting at0.8xthreshold; primary calls >=1.0x appropriate full/domain threshold, with HMM coverage/evalues retained. No functional-outcome selection of genomes/references.')
(O/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print('COMPLETE',len(genomes),len(models),flush=True)
