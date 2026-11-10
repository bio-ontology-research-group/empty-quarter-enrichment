#!/usr/bin/env python3
"""Verify the final changed outputs in a fresh numerical environment."""
from pathlib import Path
import csv,json,sys,hashlib
from scipy.stats import false_discovery_control
source,fresh=map(Path,sys.argv[1:]);checks=[]
files=['reference-annotation-v1/summary-v3/genome-module-matrix.tsv','reference-annotation-v1/summary-v3/descriptive-contrasts.tsv','reference-annotation-v1/summary-v3/power-scenarios.tsv','recovery-metadata-sensitivity-v1/endpoint-tests.tsv','recovery-metadata-sensitivity-v1/cross-prefix-components.tsv']
for name in files:
 a=(source/name).read_bytes();b=(fresh/name).read_bytes();same=a==b;equivalent=same;maxdiff=0.
 if not same and name.endswith('endpoint-tests.tsv'):
  aa=list(csv.DictReader(a.decode().splitlines(),delimiter='\t'));bb=list(csv.DictReader(b.decode().splitlines(),delimiter='\t'));equivalent=len(aa)==len(bb)
  for x,y in zip(aa,bb):
   equivalent &= x.keys()==y.keys()
   for k in x:
    if k=='rho':
     delta=abs(float(x[k])-float(y[k]));maxdiff=max(maxdiff,delta);equivalent &= delta<=1e-14
    else:equivalent &= x[k]==y[k]
 checks.append(dict(file=name,byte_identical=same,scientifically_equivalent=bool(equivalent),max_rho_roundoff=maxdiff,source_sha256=hashlib.sha256(a).hexdigest(),fresh_sha256=hashlib.sha256(b).hexdigest()))
for name,pk,qk,eligible in [('reference-annotation-v1/summary-v3/descriptive-contrasts.tsv','p_unadjusted','q_bh_adjusted',True),('recovery-metadata-sensitivity-v1/endpoint-tests.tsv','p','q_bh_exploratory',False)]:
 rr=list(csv.DictReader(open(fresh/name),delimiter='\t'));rr=[r for r in rr if not eligible or r['eligible']=='True'];qs=false_discovery_control([float(r[pk]) for r in rr],method='bh');assert all(abs(float(r[qk])-q)<1e-14 for r,q in zip(rr,qs))
receipt=dict(files=checks,all_scientifically_equivalent=all(r['scientifically_equivalent'] for r in checks),independent_BH_check='scipy.stats.false_discovery_control',tolerance='Only rho allows <=1e-14; all counts, IDs, p/q values and other fields exact',scope='Final corrected summary and exploratory sensitivity, from pinned intermediate tables')
(fresh/'final-corrections-comparison.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt));assert receipt['all_scientifically_equivalent']
