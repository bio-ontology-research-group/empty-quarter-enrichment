#!/usr/bin/env python3
"""Descriptive focal-reference comparisons; no pseudoreplicate tests."""
import csv,json,sys,collections
from pathlib import Path
P=Path(sys.argv[1]);A=P/'analysis';O=A/'metabolism-summary-v1';U=A/'uniform-metabolism-v1'
def read(p):return list(csv.DictReader(p.open(),delimiter='\t'))
def write(name,rows):
 with (O/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
genomes={g['id']:g for g in json.loads((U/'genomes.json').read_text())};meta={r['accession']:r for r in read(A/'reference-selection-v1/reference-metadata.tsv')};pairs=read(A/'reference-selection-v1/selected-reference-pairs.tsv');matrix=read(O/'module-matrix.tsv');index={(r['genome'],r['threshold_ratio'],r['module']):r for r in matrix};modules=sorted({r['module'] for r in matrix});edges={}
for r in read(U/'ani.tsv'):
 a=Path(r['Ref_file']).stem;b=Path(r['Query_file']).stem
 edges[frozenset((a,b))]=(float(r['ANI']),min(float(r['Align_fraction_ref']),float(r['Align_fraction_query'])))
def quality(g):
 m=meta[g];c=float(m['completeness']) if m['completeness'] else -100.;x=float(m['contamination']) if m['contamination'] else 100.
 return (-c+5*x,-c,-int(m['bases'] or 0),g)
def distance(r):
 evidence=json.loads(r['selection_evidence']);marker=[float(e['value']) for e in evidence if e['method']=='marker_patristic_nearest'];ani=[float(e['value']) for e in evidence if e['method']=='recorded_related_ANI']
 return (0,min(marker),r['reference']) if marker else ((1,-max(ani),r['reference']) if ani else (2,0,r['reference']))
def dedup(ids):
 reps=[];membership={}
 for g in sorted(ids,key=quality):
  match=next((rep for rep in reps if edges.get(frozenset((g,rep)),(0,0))[0]>=99.9 and edges[frozenset((g,rep))][1]>=65),None)
  if match is None:reps.append(g);match=g
  membership[g]=match
 return reps,membership
gt={r['accession'].removeprefix('RS_').removeprefix('GB_'):r for r in read(A/'gtdb-reference-quality-v1/selected-reference-metadata.tsv')}
def gtpass(g):
 r=gt[g];return float(r['checkm2_completeness'])>90 and float(r['checkm2_contamination'])<5
panelrows=[];out=[]
for focal in sorted({r['focal'] for r in pairs}):
 pp=sorted([r for r in pairs if r['focal']==focal],key=distance);available=[r['reference'] for r in pp if r['reference'] in genomes];reps,membership=dedup(available)
 # Closest three independent groups ranked by the best proximity in each group.
 close=[]
 for r in pp:
  rep=membership.get(r['reference'])
  if rep and rep not in close:close.append(rep)
 panels={'all_deduplicated':reps,'closest3_deduplicated':close[:3],'reported_QC_deduplicated':dedup([g for g in available if meta[g]['qc_pass_reported']=='True'])[0]}
 panels['gtdb_CheckM2_QC_deduplicated']=dedup([g for g in available if gtpass(g)])[0]
 for rank,r in enumerate(pp,1):
  g=r['reference'];ani,af=edges.get(frozenset((focal,g)),('',''))
  panelrows.append(dict(focal=focal,reference=g,available=g in genomes,proximity_rank=rank,representative=membership.get(g,''),focal_ANI=ani,focal_min_AF=af,same_genus=r['focal_taxonomy'].split(';')[5]==r['reference_taxonomy'].split(';')[5],same_family=r['focal_taxonomy'].split(';')[4]==r['reference_taxonomy'].split(';')[4],reference_taxonomy=r['reference_taxonomy'],gtdb_checkm2_completeness=gt[g]['checkm2_completeness'],gtdb_checkm2_contamination=gt[g]['checkm2_contamination'],gtdb_checkm2_qc_pass=gtpass(g),**{k:meta[g][k] for k in ['completeness','contamination','checkm_version','qc_pass_reported','isolation_source','sample_type']},selection_evidence=r['selection_evidence']))
 for panel,refs in panels.items():
  for ratio in ('0.8','1.0','1.1'):
   for module in modules:
    f=index[focal,ratio,module];rr=[index[g,ratio,module] for g in refs];fractions=[float(x['fraction_lower']) for x in rr]
    out.append(dict(focal=focal,module=module,name=f['name'],panel=panel,threshold_ratio=ratio,focal_complete_lower=f['complete_lower'],focal_complete_upper=f['complete_upper'],focal_fraction_lower=f['fraction_lower'],focal_fraction_upper=f['fraction_upper'],references=len(refs),reference_complete_lower=sum(x['complete_lower']=='True' for x in rr),reference_complete_upper=sum(x['complete_upper']=='True' for x in rr),reference_fraction_min=min(fractions) if fractions else '',reference_fraction_max=max(fractions) if fractions else '',reference_ids=';'.join(refs)))
write('reference-panels.tsv',panelrows);write('focal-reference-comparisons.tsv',out)
print(len(panelrows),'reference pairs;',len(out),'descriptive comparison rows')
