#!/usr/bin/env python3
"""Prespecified observational recovery-breadth tests; no abundance inference."""
import csv,json,sys,hashlib
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
from scipy.stats import rankdata
R=Path(sys.argv[1]);O=R/'recovery-breadth-v1';O.mkdir(exist_ok=False)
rd=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
def write(name,rows):
 with open(O/name,'w') as f:
  if rows:
   w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
inv={r['mag_id']:r for r in rd(R/'bakta-cohort-v1/genome-inventory.tsv')};med={r['sample']:r for r in rd(R/'media-recipes-corrected.tsv') if r['cohort']=='current139'}
strict={g for g,r in inv.items() if float(r['completeness'])>90 and float(r['contamination'])<5}
units=rd(R/'bakta-lineage-units.tsv');mods={r['mag_id']:r for r in rd(R/'catalog-audit-v2/current-genome-modules.tsv')}
edges={}
parent={g:g for g in strict}
def find(g):
 while g!=parent[g]:parent[g]=parent[parent[g]];g=parent[g]
 return g
for r in rd(R/'bakta-skani-v1/pairs.tsv'):
 a=Path(r['Ref_file']).stem;b=Path(r['Query_file']).stem
 if a in strict and b in strict:
  ani=float(r['ANI']);af=min(float(r['Align_fraction_ref']),float(r['Align_fraction_query']));edges[frozenset([a,b])]=(ani,af)
  if ani>=99.99 and af>=90:parent[find(a)]=find(b)
cc=defaultdict(list)
for g in sorted(strict):cc[find(g)].append(g)
share=[]
for rr in cc.values():
 samples={inv[g]['sample_id'] for g in rr};names={med[s]['name'] for s in samples}
 share.append(dict(component=min(rr),records=len(rr),folders=len(samples),recorded_names=len(names),members=json.dumps(rr),samples=json.dumps(sorted(samples)),names=json.dumps(sorted(names)),taxa=json.dumps(sorted({inv[g]['classification'] for g in rr}))))
write('cross-folder-components.tsv',sorted(share,key=lambda r:(-r['folders'],r['component'])))
ranked=sorted(strict,key=lambda g:(-(float(inv[g]['completeness'])-5*float(inv[g]['contamination'])),-float(inv[g]['completeness']),-int(inv[g]['genome_bp']),g));remain=set(strict);direct={}
for rep in ranked:
 if rep not in remain:continue
 members=[g for g in sorted(remain) if g==rep or (edges.get(frozenset([rep,g]),(0,0))[0]>=99.99 and edges.get(frozenset([rep,g]),(0,0))[1]>=90)]
 for g in members:direct[g]=rep
 remain.difference_update(members)
base={r['genome']:r['representative'] for r in units if r['cohort']=='primary' and r['ani_threshold']=='99.9'}
allrows=[];tests=[];rng=np.random.default_rng(20261013);B=9999
for design,assign,dropD in [('primary99.9',base,False),('direct99.99_AF90',direct,False),('omitD99.9',base,True)]:
 groups=defaultdict(list)
 for g,rep in assign.items():groups[rep].append(g)
 rows=[]
 for rep,gg in sorted(groups.items()):
  samples={inv[g]['sample_id'] for g in gg};site60={s for s in samples if med[s]['name'].startswith('60-') and not (dropD and s.startswith('D'))}
  if not site60:continue
  names={med[s]['name'] for s in site60};recipes={tuple(json.loads(med[s]['recorded_substrates'])) for s in site60 if json.loads(med[s]['recorded_substrates'])}
  genus=next((z[3:] for z in inv[rep]['classification'].split(';') if z.startswith('g__')),'')
  count=sum(mods[rep][m]=='True' for m in ('KdpABC','EctABC','OtsAB','Betaine_two_step'))
  rows.append(dict(design=design,representative=rep,genus=genus,classification=inv[rep]['classification'],genome_bp=int(inv[rep]['genome_bp']),core_count=count,name_breadth=len(names),substrate_breadth=len(recipes),samples=json.dumps(sorted(site60)),names=json.dumps(sorted(names)),substrates=json.dumps(sorted(recipes))))
 allrows+=rows
 for endpoint in ('name_breadth','substrate_breadth'):
  bygenus=defaultdict(list)
  for r in rows:
   if r['genus']:bygenus[r['genus']].append(r)
  kept=[rr for rr in bygenus.values() if len(rr)>=2 and len({r[endpoint] for r in rr})>1];flat=[r for rr in kept for r in rr]
  bounds=[];i=0
  for rr in kept:bounds.append(np.arange(i,i+len(rr)));i+=len(rr)
  def center(x):
   for ix in bounds:x[ix]-=np.mean(x[ix])
   return x
  y=center(rankdata([r[endpoint] for r in flat]));size=center(rankdata([np.log(r['genome_bp']) for r in flat]));module=center(rankdata([r['core_count'] for r in flat]))
  for predictor,x in [('log_genome_size',size),('core_count',module),('core_count_size_adjusted',module)]:
   yy=y.copy();xx=x.copy()
   if predictor.endswith('adjusted') and np.dot(size,size):
    xx-=size*np.dot(size,xx)/np.dot(size,size);yy-=size*np.dot(size,yy)/np.dot(size,size)
   denom=np.linalg.norm(xx)*np.linalg.norm(yy);obs=float(np.dot(xx,yy)/denom) if denom else None;exceed=0
   if obs is not None:
    for b in range(B):
     yp=y.copy()
     for ix in bounds:yp[ix]=rng.permutation(yp[ix])
     if predictor.endswith('adjusted') and np.dot(size,size):yp-=size*np.dot(size,yp)/np.dot(size,size)
     d=np.linalg.norm(xx)*np.linalg.norm(yp);z=float(np.dot(xx,yp)/d) if d else 0;exceed+=abs(z)>=abs(obs)-1e-12
   tests.append(dict(design=design,endpoint=endpoint,predictor=predictor,units=len(flat),genera=len(kept),within_genus_rank_correlation=obs,p=(exceed+1)/(B+1) if obs is not None else '',q_primary=''))
valid=sorted([r for r in tests if r['design']=='primary99.9' and r['predictor']!='core_count_size_adjusted' and r['p']!=''],key=lambda r:r['p']);running=1
for i in reversed(range(len(valid))):running=min(running,valid[i]['p']*len(valid)/(i+1));valid[i]['q_primary']=running
write('recovery-units.tsv',allrows);write('rank-tests.tsv',tests)
receipt=dict(script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),strict_genomes=len(strict),single_linkage_components=len(cc),cross_folder_components=sum(r['folders']>1 for r in share),records_in_cross_folder_components=sum(r['records'] for r in share if r['folders']>1),max_folders=max(r['folders'] for r in share),direct99_99_groups=len(set(direct.values())),site_prefix_counts=dict(Counter(r['name'].split('-')[0] for r in med.values())),recorded_names=len({r['name'] for r in med.values()}),seed=20261013,permutations=B,tests=tests,caveat='Recovery-only observational associations. Genus conditioning is a coarse ancestry control, not a phylogenetic model. No causal selection, growth, absence or abundance claim; optional LB and library depths unresolved.')
(O/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
