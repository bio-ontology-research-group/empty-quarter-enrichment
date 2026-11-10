#!/usr/bin/env python3
from pathlib import Path
import hashlib,json,sys,os
root=Path(sys.argv[1]);output=Path(sys.argv[2]);manifest=json.loads((root/'CURRENT-DRAFT-MANIFEST.json').read_text());checks=[]
for r in manifest['files']:
 f=root/r['path'];ok=f.exists() and f.stat().st_size==r['bytes'] and hashlib.sha256(f.read_bytes()).hexdigest()==r['sha256'];checks.append(dict(path=r['path'],matches=ok))
report=dict(job=os.getenv('SLURM_JOB_ID'),root=str(root),manifest_sha256=hashlib.sha256((root/'CURRENT-DRAFT-MANIFEST.json').read_bytes()).hexdigest(),files=len(checks),all_match=all(r['matches'] for r in checks),mismatches=[r for r in checks if not r['matches']]);output.write_text(json.dumps(report,indent=2)+'\n');print(report);assert report['all_match']
phase=output.parent.parent
review_manifest=phase/'provenance/review-code-manifest.json'
if review_manifest.exists():
 review_rows=json.loads(review_manifest.read_text())['files'];bad=[]
 for r in review_rows:
  f=phase/r['path']
  if not f.exists() or f.stat().st_size!=r['bytes'] or hashlib.sha256(f.read_bytes()).hexdigest()!=r['sha256']:bad.append(r['path'])
 report['review_code_files']=len(review_rows);report['review_code_mismatches']=bad;report['review_code_all_match']=not bad
 output.write_text(json.dumps(report,indent=2)+'\n');print('Review/code',len(review_rows),'mismatches',bad);assert not bad
