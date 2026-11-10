#!/usr/bin/env python3
"""Manifest only the active paper bundle; exclude historical delivery/claim maps."""
from pathlib import Path
import hashlib,json,sys,datetime,csv
p=Path(sys.argv[1]);phase=Path(sys.argv[2]);names=['main-body.tex','main-body.pdf','supplementary.tex','supplementary.pdf','references.bib','table-index.tsv','READINESS.md','delivery-receipt.json'];files=[p/n for n in names]
files.extend(p/r['path'] for r in csv.DictReader((p/'table-index.tsv').open(),delimiter='\t'))
for n in ['analysis-20261013','analysis-phase2','publication-figures']:
 files.extend(f for f in (p/n).rglob('*') if f.is_file() and '__pycache__' not in f.parts)
rows=[dict(path=str(f.relative_to(p)),bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in sorted(set(files))]
manifest=dict(time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Active manuscript, current evidence tables, code, figures and readiness; historical baseline claim maps excluded. Bulk IBEX phase-data manifest is separately indexed.',paper_root=str(p),ibex_draft_root='/ibex/scratch/projects/c2014/rob/enrichment-review-loop-20261013/manuscript-phase2-final',submission_ready=False,formal_reviews=5,additional_completed_reviewers=['Opus 5.5 round4','agy Gemini Flash3.8High round5 after retained Opus safeguard stop'],files=rows,files_count=len(rows),bytes=sum(r['bytes'] for r in rows))
(p/'CURRENT-DRAFT-MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n');(phase/'provenance/final-paper-files.txt').write_text('\n'.join([r['path'] for r in rows]+['CURRENT-DRAFT-MANIFEST.json'])+'\n');print(len(rows),manifest['bytes'])
