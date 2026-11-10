#!/usr/bin/env python3
from pathlib import Path
import json,hashlib,sys,os,concurrent.futures
p=Path(sys.argv[1]);dirs=['analysis','literature','provenance/selection-inputs'];files=sorted({f for d in dirs for f in (p/d).rglob('*') if f.is_file() and not f.is_symlink() and '__pycache__' not in f.parts})
def hashrow(f):
 h=hashlib.sha256()
 with f.open('rb') as inp:
  for block in iter(lambda:inp.read(8*1024*1024),b''):h.update(block)
 return dict(path=str(f.relative_to(p)),bytes=f.stat().st_size,sha256=h.hexdigest())
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:rows=list(ex.map(hashrow,files))
idx={r['path']:r for r in rows};checks=[]
u=p/'analysis/uniform-metabolism-v1'
for r in json.loads((u/'genomes.json').read_text()):
 path='analysis/uniform-metabolism-v1/genomes/'+r['id']+'.fna';expected=r.get('sha256');checks.append(dict(path=path,kind='uniform_genome',matches=idx[path]['sha256']==expected))
for r in json.loads((u/'models.json').read_text()):
 path='analysis/uniform-metabolism-v1/models/'+Path(r['path']).name;checks.append(dict(path=path,kind='profile',matches=idx[path]['sha256']==r['sha256']))
for r in json.loads((p/'analysis/replicon-followup-v1/source-manifest.json').read_text()):
 path=str(Path(r['copy']).relative_to(p));checks.append(dict(path=path,kind='replicon_source_copy',matches=idx[path]['sha256']==r['sha256']))
ht=idx['analysis/replicon-cohort-v1/Ht-29-assembly.fasta'];assert ht['sha256']=='1fa5139506438efd31bebf276c8bdd58ebfa9d475a2009a84627aae35c5d7c14'
report=dict(job=os.getenv('SLURM_JOB_ID'),scope='Phase2 analysis inputs/results, retained literature and independent selection input copies; parent frozen inputs indexed separately. Reviews/manuscript have separate final transport manifest.',files=rows,files_count=len(rows),bytes=sum(r['bytes'] for r in rows),pinned_identity_checks=checks,all_pinned_identities_match=all(r['matches'] for r in checks),ht29_copy_verified=True)
(p/'provenance/phase-data-manifest.json').write_text(json.dumps(report,indent=2)+'\n');print('FROZEN',len(rows),report['bytes'],'bytes',len(checks),'identitychecks',report['all_pinned_identities_match']);assert report['all_pinned_identities_match']
