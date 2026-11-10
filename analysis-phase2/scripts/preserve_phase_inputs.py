#!/usr/bin/env python3
from pathlib import Path
import json,hashlib,shutil,sys,subprocess,re,os
p=Path(sys.argv[1]);o=p/'provenance/selection-inputs';o.mkdir(parents=True,exist_ok=True);r=json.loads((p/'analysis/reference-selection-v1/receipt.json').read_text());manifest=[]
for item in r['tree_inputs']+[r['taxonomy_input']]:
 src=Path(item['path']);dst=o/src.name
 if not dst.exists():shutil.copy2(src,dst)
 digest=hashlib.sha256(dst.read_bytes()).hexdigest();assert digest==item['sha256'],src
 # Negative branch lengths, if any, were clamped to zero during Dijkstra.
 negative=len(re.findall(r':-\d',dst.read_text())) if dst.suffix=='.tree' else None
 manifest.append(dict(source=str(src),copy=str(dst),sha256=digest,bytes=dst.stat().st_size,negative_branches=negative))
(o/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
conda=Path('/ibex/scratch/projects/c2014/rob/miniconda3')
for name in ['gtdbtk','instrain','gapseq-env']:
 with (p/'provenance'/('environment-'+name+'.txt')).open('w') as f:
  subprocess.run([str(conda/'bin/conda'),'list','--explicit','-p',str(conda/'envs'/name)],stdout=f,check=True)
print('preserved',len(manifest),'selection source files',sum(x['bytes'] for x in manifest),'bytes; negatives',sum(x['negative_branches'] or 0 for x in manifest))
