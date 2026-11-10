#!/usr/bin/env python3
"""Exploratory lineage-dereplicated, unselected family-neighborhood screen.
KO calls nominate local modules; they are not independently validated activities.
Circular-shift null preserves family loci and module geometry within each contig.
"""
import csv,gzip,json,sys,re,os,hashlib
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
R=Path(sys.argv[1]);O=R/'neighborhood-screen-v1';O.mkdir(exist_ok=False)
# Local core architectures, not complete KEGG pathway modules.
CORE={'KdpABC':[['K01546'],['K01547'],['K01548']], 'EctABC':[['K00836'],['K06718'],['K06720']], 'OtsAB':[['K00697'],['K01087']]}
BET=[['K00108','K11440','K00499'],['K00130','K14085']]
CORE['Betaine_two_step']=BET
inv={r['mag_id']:r for r in csv.DictReader(open(R/'bakta-cohort-v1/genome-inventory.tsv'),delimiter='\t')}
units=list(csv.DictReader(open(R/'bakta-lineage-units.tsv'),delimiter='\t'))
selected={r['genome'] for r in units if r['cohort']=='primary' and r['ani_threshold']=='95' and r['genome']==r['representative']}
family={}
with open(R/'bakta-families-v1/families_cluster.tsv') as f:
 for line in f:
  rep,member=line.rstrip().split('\t')
  if member.split('|')[0] in selected:family[member]=rep
contigs=defaultdict(list);famgenus=defaultdict(set);famlen=defaultdict(list);unknown={};prods=defaultdict(Counter);kos=defaultdict(set)
for r in csv.DictReader(gzip.open(str(R/'bakta-cohort-v1/genes.tsv.gz'),'rt'),delimiter='\t'):
 g=r['mag_id']
 if g not in selected:continue
 f=family[g+'|'+r['locus']];genus=next((x[3:] for x in inv[g]['classification'].split(';') if x.startswith('g__') and len(x)>3),'')
 if not genus:genus='UNASSIGNED:'+g # excluded below from cross-genus evidence
 r['family']=f;r['genus']=genus;r['start']=int(r['start']);r['end']=int(r['end']);r['protein_length']=int(r['protein_length']);r['kos']=set(re.findall(r'K\d{5}',r['ko']))
 contigs[(g,r['contig'])].append(r)
 if not genus.startswith('UNASSIGNED:'):famgenus[f].add(genus)
 famlen[f].append(r['protein_length']);prods[f][r['product']]+=1;kos[f].update(r['kos'])
 u=r['product'].lower()=='hypothetical protein' and not re.search(r'PFAM:|NCBIfam:|TIGRFAM:',r['dbxrefs'],re.I) and r['eggnog_description'] in ('','-','hypothetical protein','uncharacterized protein') and r['eggnog_pfam'] in ('','-') and not r['kos'] and r['protein_length']>=30
 unknown[f]=unknown.get(f,True) and u
eligible=sorted(f for f in famgenus if len(famgenus[f])>=3);fi={f:i for i,f in enumerate(eligible)};genera=sorted(set.union(*(famgenus[f] for f in eligible)));gi={g:i for i,g in enumerate(genera)};ng=len(gi);nf=len(fi)
modules=list(CORE);arrays=[];hits=[];genomemod=defaultdict(set)
for (g,c),genes in contigs.items():
 genes.sort(key=lambda x:(x['start'],x['end'],x['locus']));n=len(genes);masks=np.zeros((len(modules),n),dtype=bool)
 for mi,m in enumerate(modules):
  parts=[set(z) for z in CORE[m]]
  for i,x in enumerate(genes):
   if not x['kos'].intersection(set.union(*parts)):continue
   lo=max(0,i-5);hi=min(n,i+6);window=genes[lo:hi]
   if not all(any(y['kos']&p for y in window) for p in parts):continue
   core=[(j,y) for j,y in enumerate(genes[lo:hi],lo) if any(y['kos']&p for p in parts)]
   if max(y['end'] for j,y in core)-min(y['start'] for j,y in core)>15000:continue
   genomemod[g].add(m)
   for j,y in core:
    # Only complete-core gene positions seed +/-5 neighborhoods.
    masks[mi,max(0,j-5):min(n,j+6)]=True
  for i,x in enumerate(genes):
   if masks[mi,i] and unknown[x['family']] and x['family'] in fi:
    hits.append(dict(mag_id=g,contig=c,locus=x['locus'],family=x['family'],genus=x['genus'],module=m,start=x['start'],end=x['end'],strand=x['strand'],length=x['protein_length']))
 idx=np.array([i for i,x in enumerate(genes) if x['family'] in fi and x['genus'] in gi],dtype=int)
 key=np.array([fi[genes[i]['family']]*ng+gi[genes[i]['genus']] for i in idx],dtype=int)
 if len(idx):arrays.append((n,idx,key,masks))
def score(shuffle,rng):
 result=np.zeros((len(modules),nf),dtype=int)
 for mi in range(len(modules)):
  observed=[]
  for n,idx,key,masks in arrays:
   offset=int(rng.integers(n)) if shuffle else 0
   observed.extend(key[masks[mi,(idx+offset)%n]])
  if observed:
   unique=np.unique(observed);result[mi]=np.bincount(unique//ng,minlength=nf)
 return result
rng=np.random.default_rng(20261013);obs=score(False,rng);exceed=np.zeros_like(obs);mean=np.zeros_like(obs,dtype=float);B=999
for b in range(B):
 z=score(True,rng);exceed+=z>=obs;mean+=z
 if (b+1)%100==0:print('permutations',b+1,flush=True)
p=(exceed+1)/(B+1);flat=p.ravel();ix=np.argsort(flat);q=np.empty(len(flat));q[ix]=np.minimum.accumulate((flat[ix]*len(flat)/np.arange(1,len(flat)+1))[::-1])[::-1];q=np.minimum(q,1).reshape(p.shape)
rows=[]
for mi,m in enumerate(modules):
 for f,i in fi.items():rows.append(dict(family=f,module=m,genera=len(famgenus[f]),associated_genera=int(obs[mi,i]),null_mean_genera=float(mean[mi,i]/B),p=float(p[mi,i]),q=float(q[mi,i]),unknown_by_existing_annotations=unknown[f],median_length=float(np.median(famlen[f])),products=json.dumps(prods[f].most_common(5)),kos=','.join(sorted(kos[f]))))
for name,rr in [('family-module-tests.tsv',rows),('unknown-neighborhoods.tsv',hits),('genome-modules.tsv',[dict(mag_id=g,**{m:m in genomemod[g] for m in modules}) for g in sorted(selected)])]:
 with open(O/name,'w') as f:
  if rr:w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
receipt=dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),representatives=len(selected),eligible_families=nf,genera=ng,unknown_eligible=sum(unknown[f] for f in eligible),permutations=B,seed=20261013,core_ko_rules=CORE,caveats=['Exploratory KO nominations, not HMM-validated modules','Primary representative choice only; sensitivity pending','Unknown annotation assessed in selected representatives only','Contig rotations include wraparound null but observed neighborhoods do not wrap','No claim of independence of cultures, expression, adaptation or novel function','Permutations have limited p-value resolution; lack of significance is not proof of absence','Benchmark and phylogenetic controls still needed'])
(O/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))
