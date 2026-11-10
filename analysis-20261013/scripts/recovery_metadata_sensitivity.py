#!/usr/bin/env python3
"""Post-review endpoint/ascertainment sensitivities, explicitly exploratory."""
import csv,json,sys,hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import rankdata
R=Path(sys.argv[1]);O=R/'recovery-metadata-sensitivity-v1';O.mkdir(exist_ok=False)
rd=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
rows=rd(R/'recovery-breadth-v1/recovery-units.tsv');med={r['sample']:r for r in rd(R/'media-recipes-corrected.tsv') if r['cohort']=='current139'}
def test(rr,ep,pr):
 by=defaultdict(list)
 for r in rr:
  if r['genus']:by[r['genus']].append(r)
 kept=[v for v in by.values() if len(v)>=2 and len({r[ep] for r in v})>1];flat=[r for v in kept for r in v];ixs=[];i=0
 for v in kept:ixs.append(np.arange(i,i+len(v)));i+=len(v)
 def center(v):
  for ix in ixs:v[ix]-=v[ix].mean()
  return v
 x=center(rankdata([float(r['genome_bp']) if pr=='genome_size' else float(r['core_count']) for r in flat]).astype(float));y=center(rankdata([float(r[ep]) for r in flat]).astype(float));den=np.linalg.norm(x)*np.linalg.norm(y);obs=float(x@y/den) if den else None;ex=0;B=9999;rng=np.random.default_rng(20261013)
 if obs is not None:
  for b in range(B):
   yp=y.copy()
   for ix in ixs:yp[ix]=rng.permutation(yp[ix])
   z=float(x@yp/(np.linalg.norm(x)*np.linalg.norm(yp)));ex+=abs(z)>=abs(obs)-1e-12
 return dict(units=len(flat),genera=len(kept),rho=obs,p=(ex+1)/(B+1) if obs is not None else '')
tests=[]
for design in sorted({r['design'] for r in rows}):
 rr=[dict(r) for r in rows if r['design']==design]
 for r in rr:
  samples=json.loads(r['samples']);has_lb=any(med[s]['lb_mentioned']=='True' and not json.loads(med[s]['recorded_substrates']) for s in samples)
  r['substrate_breadth']=int(r['substrate_breadth']);r['named_or_broth_breadth']=r['substrate_breadth']+has_lb
 for definition,selected,ep in [('exclude_zero_named_amendments',[r for r in rr if r['substrate_breadth']>0],'substrate_breadth'),('include_broth_recipe_category',rr,'named_or_broth_breadth')]:
  for pr in ('genome_size','core_count'):tests.append(dict(design=design,endpoint_definition=definition,predictor=pr,**test(selected,ep,pr)))
# BH correction covers all twelve post-review endpoint sensitivities together.
valid=sorted([r for r in tests if r['p']!=''],key=lambda r:r['p']);running=1.
for i in reversed(range(len(valid))):
 running=min(running,valid[i]['p']*len(valid)/(i+1));valid[i]['q_bh_exploratory']=running
cross=[]
for c in rd(R/'recovery-breadth-v1/cross-folder-components.tsv'):
 prefixes={med[s]['name'].split('-')[0] for s in json.loads(c['samples'])}
 if {'41','60'}<=prefixes:cross.append(c)
for name,data in [('endpoint-tests.tsv',tests),('cross-prefix-components.tsv',cross)]:
 with open(O/name,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)
receipt=dict(script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seed=20261013,permutations=9999,multiplicity='BH across all twelve post-review endpoint sensitivities',tests=tests,cross_prefix_components=len(cross),cross_prefix_records=sum(int(r['records']) for r in cross),zero_named_substrate_primary_groups=sum(r['design']=='primary99.9' and r['substrate_breadth']=='0' for r in rows),source60_zero_named_substrate_folders=sum(r['name'].startswith('60-') and not json.loads(r['recorded_substrates']) for r in med.values()),interpretation='Post-review exploratory sensitivities, not prespecified confirmatory tests. Broth-only recipes are recorded; no separate named amendment does not mean missing recipe or biological zero breadth. Cross-prefix genomic similarity does not establish shared inoculum, laboratory carry-over, or environmental non-independence.')
(O/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
