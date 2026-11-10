#!/usr/bin/env python3
from pathlib import Path
import sys,shutil,subprocess,json,hashlib,os
p=Path(sys.argv[1]);out=p/'reproduction-v1';out.mkdir(exist_ok=True);a=out/'analysis';a.mkdir(exist_ok=True);(out/'provenance').mkdir(exist_ok=True)
for d in ['uniform-metabolism-v1','module-definitions-v1','reference-selection-v1','gtdb-reference-quality-v1']:
 dst=a/d
 if not dst.exists():dst.symlink_to(p/'analysis'/d,target_is_directory=True)
w=a/'within-lineage-v1';w.mkdir(exist_ok=True)
for d in ['genomes','proteins','hmm','receipt.json']:
 dst=w/d
 if not dst.exists():dst.symlink_to(p/'analysis/within-lineage-v1'/d,target_is_directory=(p/'analysis/within-lineage-v1'/d).is_dir())
for name in ['module_logic.py','summarize_metabolism.py','compare_metabolism.py','local_module_context.py','inspect_comparison_candidates.py','summarize_within_lineage.py','audit_within_lineage_identity.py','extract_case_evidence.py']:
 cmd=[sys.executable,str(p/'scripts'/name)]+([] if name=='module_logic.py' else [str(out)])
 subprocess.run(cmd,check=True)
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest();checks=[]
for d in ['metabolism-summary-v1','within-lineage-v1','case-evidence-v1']:
 for f in sorted((a/d).glob('*.tsv')):
  original=p/'analysis'/d/f.name
  checks.append(dict(path=d+'/'+f.name,original_exists=original.exists(),sha256=sha(f),original_sha256=sha(original) if original.exists() else None,byte_identical=original.exists() and sha(f)==sha(original)))
for n in ['kdp-region-identity.json','kdp-regions.fna','hit-proteins.faa']:
 f=w/n;original=p/'analysis/within-lineage-v1'/n;checks.append(dict(path='within-lineage-v1/'+n,original_exists=original.exists(),sha256=sha(f),original_sha256=sha(original) if original.exists() else None,byte_identical=original.exists() and sha(f)==sha(original)))
report=dict(job=os.getenv('SLURM_JOB_ID'),scope='Fresh derived tables/sequence audits from retained primary HMM/gene/genome inputs; no new HMM/prodigal run',checks=checks,all_byte_identical=all(x['byte_identical'] for x in checks))
(out/'comparison-receipt.json').write_text(json.dumps(report,indent=2)+'\n');print('REPRODUCTION',report['all_byte_identical'],len(checks),'artifacts');assert report['all_byte_identical']
