#!/usr/bin/env python3
"""Deterministic ANI representative groups with direct membership support."""
import csv,json,hashlib,argparse
from pathlib import Path

def read(p):return list(csv.DictReader(open(p),delimiter='\t'))
def run(root,genome_dir='current-cohort-v1',ani_dir='skani-v1',prefix=''):
 genomes=read(root/genome_dir/'genome-inventory.tsv');byid={r['mag_id']:r for r in genomes};edges={}
 for r in read(root/ani_dir/'pairs.tsv'):
  a=Path(r['Ref_file']).stem;b=Path(r['Query_file']).stem
  if a not in byid or b not in byid:raise ValueError('ANI IDs outside manifest')
  key=frozenset([a,b]);v=(float(r['ANI']),min(float(r['Align_fraction_ref']),float(r['Align_fraction_query'])))
  if key in edges:raise ValueError('duplicate pair')
  edges[key]=v
 def order(g):
  r=byid[g];return (-(float(r['completeness'])-5*float(r['contamination'])),-float(r['completeness']),-int(r['genome_bp']),g)
 out=[];summary={}
 for cohort,comp,cont,strict in [('primary',90,5,True),('sensitivity',50,10,False)]:
  ids=[g for g,r in byid.items() if (float(r['completeness'])>comp and float(r['contamination'])<cont if strict else float(r['completeness'])>=comp and float(r['contamination'])<=cont)]
  for ani in [95,99,99.9]:
   remaining=set(ids);groups=0
   for rep in sorted(ids,key=order):
    if rep not in remaining:continue
    members=[g for g in remaining if g==rep or (frozenset([g,rep]) in edges and edges[frozenset([g,rep])][0]>=ani and edges[frozenset([g,rep])][1]>=65)]
    groups+=1
    for g in sorted(members):
     v=(100,100) if g==rep else edges[frozenset([g,rep])]
     out.append({'cohort':cohort,'ani_threshold':ani,'min_bidirectional_af':65,'genome':g,'representative':rep,'ani_to_rep':v[0],'min_af_to_rep':v[1],'sample':byid[g]['sample_id'],'classification':byid[g]['classification']});remaining.remove(g)
   summary[cohort+'_'+str(ani)]={'genomes':len(ids),'groups':groups}
 with (root/(prefix+'lineage-units.tsv')).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
 (root/(prefix+'lineage-summary.json')).write_text(json.dumps({'summary':summary,'method':'Quality-ranked greedy representative groups: all members directly meet ANI and bidirectional AF thresholds to representative; not transitive connected components. ANI95 operational species-level units, ANI99 sensitivity; neither establishes independent cultures or taxonomic novelty.','sort':'completeness-5*contamination descending, completeness descending, genome_bp descending, genome ID ascending','inputs':{str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [root/genome_dir/'genome-inventory.tsv',root/ani_dir/'pairs.tsv']}},indent=2)+'\n');print(summary)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--genome-dir',default='current-cohort-v1');p.add_argument('--ani-dir',default='skani-v1');p.add_argument('--prefix',default='');a=p.parse_args();run(a.root,a.genome_dir,a.ani_dir,a.prefix)
