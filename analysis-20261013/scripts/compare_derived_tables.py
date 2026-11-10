#!/usr/bin/env python3
"""Compare discrete outputs exactly; permit only stated rank-correlation roundoff."""
import csv,json,hashlib,sys
from pathlib import Path
s,r=map(Path,sys.argv[1:]);results=[]
files=['recovery-metadata-sensitivity-v1/endpoint-tests.tsv','recovery-metadata-sensitivity-v1/cross-prefix-components.tsv','author-culture-overlay.tsv','bakta-lineage-units.tsv','sequence-crosschecks-v1/historical-candidate-exact-map.tsv','sequence-crosschecks-v1/paired-platform-protein-agreement.tsv','catalog-audit-v2/historical-candidates-reconciled.tsv','catalog-audit-v2/historical-family-input-units.tsv','catalog-audit-v2/current-case-neighborhoods.tsv','catalog-audit-v2/current-genome-modules.tsv','catalog-audit-v2/known-component-benchmark.tsv','catalog-audit-v2/relaxed-family-description.tsv','recovery-breadth-v1/recovery-units.tsv','recovery-breadth-v1/rank-tests.tsv','recovery-breadth-v1/cross-folder-components.tsv','reference-annotation-v1/summary-v3/genome-module-matrix.tsv','reference-annotation-v1/summary-v3/descriptive-contrasts.tsv','reference-annotation-v1/summary-v3/power-scenarios.tsv','assembly-source-audit-v1/genome-assembly-depth.tsv']
for name in files:
 a=hashlib.sha256((s/name).read_bytes()).hexdigest();b=hashlib.sha256((r/name).read_bytes()).hexdigest();exact=a==b;equivalent=exact;maxdiff=0.
 if not exact and name in ('recovery-breadth-v1/rank-tests.tsv','recovery-metadata-sensitivity-v1/endpoint-tests.tsv'):
  aa=list(csv.DictReader(open(s/name),delimiter='\t'));bb=list(csv.DictReader(open(r/name),delimiter='\t'));equivalent=len(aa)==len(bb)
  for x,y in zip(aa,bb):
   equivalent &= x.keys()==y.keys()
   for k in x:
    if k in ('within_genus_rank_correlation','rho'):
     if x[k]==y[k]:continue
     delta=abs(float(x[k])-float(y[k]));maxdiff=max(maxdiff,delta);equivalent &= delta<=1e-14
    else:equivalent &= x[k]==y[k]
 results.append(dict(file=name,expected_sha256=a,reproduced_sha256=b,byte_identical=exact,scientifically_equivalent=bool(equivalent),max_rank_correlation_roundoff=maxdiff))
receipt=dict(files=results,byte_identical_tables=sum(x['byte_identical'] for x in results),all_scientifically_equivalent=all(x['scientifically_equivalent'] for x in results),tolerance='Only within_genus_rank_correlation and exploratory rho permit absolute difference <=1e-14 across numerical-library/hardware environments. Counts, units, p and q values and all other cells must match exactly.',scope='Derived genome/annotation/protein-hit outputs only; no raw-read or annotation-database reconstruction')
(r/'reproduction-comparison-v2.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt));assert receipt['all_scientifically_equivalent']
