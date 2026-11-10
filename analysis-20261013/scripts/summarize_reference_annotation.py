#!/usr/bin/env python3
import csv,json,re,sys,hashlib,os
from pathlib import Path
from collections import defaultdict,Counter
from scipy.stats import fisher_exact
R=Path(sys.argv[1]);O=R/'reference-annotation-v1';D=O/'summary-v2';D.mkdir(exist_ok=False)
genomes=json.load(open(O/'genomes.json'));species_map=json.load(open(R/'reference-species-map.json'))
for g in genomes:
 if g['origin']=='reference':g['reported_organism_name']=g['species'];g['species']=species_map[g['id']]
 else:g['reported_organism_name']=g['species']
by={x['id']:x for x in genomes};genes={};gseq={}
for g in genomes:
 gid=g['id'];by[gid]['bp']=sum(len(l.strip()) for l in open(g['fasta']) if not l.startswith('>'))
 with open(O/'proteins'/(gid+'.faa')) as f:
  for line in f:
   if line.startswith('>'):
    fields=line[1:].strip().split(' # ');name=fields[0];key=gid+'|'+name
    genes[key]=dict(genome=gid,contig=name.rsplit('_',1)[0],start=int(fields[1]),end=int(fields[2]),strand=fields[3],kos=set())
models=json.load(open(O/'models.json'));hits=[]
for m in models:
 ko=m['ko'];t=m['threshold_record'];threshold=float(t['threshold'])
 for line in open(O/'hmm'/(ko+'.dom')):
  if line.startswith('#') or not line.strip():continue
  z=line.split();score=float(z[13] if t['score_type']=='domain' else z[7])
  if score<threshold:continue
  key=z[0];assert key in genes;genes[key]['kos'].add(ko)
  hits.append(dict(genome=genes[key]['genome'],protein=key,ko=ko,score=score,threshold=threshold,score_type=t['score_type'],hmm_coverage=(int(z[16])-int(z[15])+1)/int(z[5]),start=genes[key]['start'],end=genes[key]['end'],contig=genes[key]['contig']))
MODULES={
 'KdpABC':[['K01546'],['K01547'],['K01548']], 'EctABC':[['K00836'],['K06718'],['K06720']],
 'Betaine_two_step':[['K00108','K11440','K00499'],['K00130','K14085']], 'Choline_oxidase':[['K17755']],
 'OtsAB':[['K00697'],['K01087']], 'OtsAB_fusion':[['K16055']], 'TreYZ':[['K06044'],['K01236']], 'TreS':[['K05343']],
 'ProU_ABC':[['K02000'],['K02001'],['K02002']], 'Opu_ABC':[['K05845'],['K05846'],['K05847']],
 'BCCT':[['K02168','K05020','K03451']], 'ProP':[['K03762']], 'Trk_Ktr':[['K03498'],['K03499']], 'Kup':[['K03549']], 'MscL':[['K03282']], 'MscS':[['K03442']]}
contigs=defaultdict(list)
for key,g in genes.items():
 if g['kos']:contigs[(g['genome'],g['contig'])].append(g)
matrix={g['id']:{m:False for m in MODULES} for g in genomes};evidence=[]
for (gid,c),rr in contigs.items():
 rr.sort(key=lambda x:x['start'])
 for m,parts in MODULES.items():
  parts=[set(p) for p in parts];allko=set.union(*parts);gr=[g for g in rr if g['kos']&allko]
  for i,g in enumerate(gr):
   window=[z for z in gr[i:] if z['end']-g['start']<=15000];union=set.union(*(z['kos'] for z in window)) if window else set()
   if all(union&p for p in parts):matrix[gid][m]=True;evidence.append(dict(genome=gid,module=m,contig=c,start=g['start'],end=max(z['end'] for z in window),kos=','.join(sorted(union&allko))));break
# Conservative architecture: two-step choline and one-step codA are shown separately.
# Pair ANI uses exact accession/path mapping, never a loose suffix.
pathid={str(Path(g['fasta'])):g['id'] for g in genomes};edges={}
for x in csv.DictReader(open(O/'ani.tsv'),delimiter='\t'):
 a=pathid[x['Ref_file']];b=pathid[x['Query_file']];edges[frozenset([a,b])]=(float(x['ANI']),min(float(x['Align_fraction_ref']),float(x['Align_fraction_query'])))
def meets(a,b,t):return a==b or (frozenset([a,b]) in edges and edges[frozenset([a,b])][0]>=t and edges[frozenset([a,b])][1]>=65)
assign=[];summary=[];tests=[]
for species in sorted({g['species'] for g in genomes}):
 eq=[g['id'] for g in genomes if g['species']==species and g['origin']=='enrichment'];refs=[g['id'] for g in genomes if g['species']==species and g['origin']=='reference'];ret=[r for r in refs if any(meets(r,e,95) for e in eq)];excluded=set(refs)-set(ret)
 remain=set(eq+ret);groups=[]
 for rep in sorted(remain,key=lambda g:(-by[g]['bp'],g)):
  if rep not in remain:continue
  members=sorted(g for g in remain if meets(rep,g,99.9));remain.difference_update(members);origins={by[g]['origin'] for g in members};label=next(iter(origins)) if len(origins)==1 else 'shared';groups.append((rep,label,members))
  for g in members:assign.append(dict(species=species,genome=g,representative=rep,group_origin=label,origin=by[g]['origin']))
 for g in sorted(excluded):assign.append(dict(species=species,genome=g,representative='',group_origin='failed_conspecific_ANI',origin='reference'))
 eg=[r for r,l,_ in groups if l=='enrichment'];rg=[r for r,l,_ in groups if l=='reference'];eligible=len(eg)>=3 and len(rg)>=15
 summary.append(dict(species=species,enrichment_records=len(eq),reference_records=len(refs),reference_conspecific_records=len(ret),enrichment_only_groups=len(eg),reference_only_groups=len(rg),shared_groups=sum(l=='shared' for _,l,_ in groups),eligible=eligible))
 for m in MODULES:
  a=sum(matrix[g][m] for g in eg);b=len(eg)-a;c=sum(matrix[g][m] for g in rg);d=len(rg)-c;p=fisher_exact([[a,b],[c,d]])[1] if eligible else None
  tests.append(dict(species=species,module=m,enrichment_present=a,enrichment_total=len(eg),reference_present=c,reference_total=len(rg),prevalence_difference=a/len(eg)-c/len(rg) if eg and rg else '',p_unadjusted=p if p is not None else '',eligible=eligible,q_unadjusted=''))
valid=[x for x in tests if x['eligible']];order=sorted(valid,key=lambda x:x['p_unadjusted']);running=1.0
for i in reversed(range(len(order))):running=min(running,order[i]['p_unadjusted']*len(order)/(i+1));order[i]['q_unadjusted']=running
for name,rows in [('adaptive-hmm-hits.tsv',hits),('local-module-evidence.tsv',evidence),('genome-module-matrix.tsv',[dict(genome=g,**by[g],**matrix[g]) for g in matrix]),('joint-strain-groups.tsv',assign),('species-eligibility.tsv',summary),('descriptive-contrasts.tsv',tests)]:
 with open(D/name,'w') as f:
  if rows:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
(D/'receipt.json').write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),modules=MODULES,summary=summary,unadjusted_hits=[x for x in valid if x['q_unadjusted']<.05],interpretation='Unadjusted descriptive screening only. No phylogeny-adjusted origin association, adaptation or wet-lab phenotype. Shared-origin strain groups excluded from contrast; complete reference status is not a full QC screen.'),indent=2)+'\n')
print(json.dumps(summary))
