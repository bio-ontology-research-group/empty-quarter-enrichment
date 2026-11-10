#!/usr/bin/env python3
"""Current annotations, historical input units, and complete-carrier contexts.
Runs on IBEX in Slurm. Source tables and gene exports remain immutable.
"""
import csv,gzip,json,re,sys,hashlib,os
from pathlib import Path
from collections import defaultdict,Counter
R=Path(sys.argv[1]);O=R/'catalog-audit-v2';O.mkdir(exist_ok=False)
read=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
def write(name,rows):
 with open(O/name,'w') as f:
  if rows:
   w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
inv={r['mag_id']:r for r in read(R/'bakta-cohort-v1/genome-inventory.tsv')}
strict={g for g,r in inv.items() if float(r['completeness'])>90 and float(r['contamination'])<5}
units=read(R/'bakta-lineage-units.tsv');assign={r['genome']:r['representative'] for r in units if r['cohort']=='primary' and r['ani_threshold']=='99.9'}
reps95={r['representative'] for r in units if r['cohort']=='primary' and r['ani_threshold']=='95'}
families={}
for line in open(R/'bakta-families-v1/families_cluster.tsv'):
 rep,member=line.rstrip().split('\t')
 if member.split('|')[0] in reps95:families[member]=rep
cores={'KdpABC':[['K01546'],['K01547'],['K01548']], 'EctABC':[['K00836'],['K06718'],['K06720']], 'OtsAB':[['K00697'],['K01087']], 'Betaine_two_step':[['K00108','K11440','K00499'],['K00130','K14085']]}
selected=set(strict)|reps95
maps=read(R/'sequence-crosschecks-v1/historical-candidate-exact-map.tsv');target={r['mag_id'] for r in maps if r['candidate'] in ('CAMFNPGI_12077','DMGMFDBL_06656','EALMDBLB_01913')};selected|=target
contigs=defaultdict(list);famprod=defaultdict(Counter);famko=defaultdict(set);famlen=defaultdict(list);famgen=defaultdict(set)
for r in csv.DictReader(gzip.open(str(R/'bakta-cohort-v1/genes.tsv.gz'),'rt'),delimiter='\t'):
 g=r['mag_id']
 if g not in selected:continue
 r['start']=int(r['start']);r['end']=int(r['end']);r['protein_length']=int(r['protein_length']);r['kos']=set(re.findall(r'K\d{5}',r['ko']))
 contigs[(g,r['contig'])].append(r)
 if g in reps95:
  f=families[g+'|'+r['locus']];famprod[f][r['product']]+=1;famko[f]|=r['kos'];famlen[f].append(r['protein_length'])
  genus=next((z[3:] for z in inv[g]['classification'].split(';') if z.startswith('g__')),'')
  if genus:famgen[f].add(genus)
matrix={g:{m:False for m in cores} for g in selected};kdp=[];contexts=[]
case_loci=defaultdict(list)
for r in maps:
 if r['candidate'] in ('CAMFNPGI_12077','DMGMFDBL_06656','EALMDBLB_01913'):case_loci[(r['mag_id'],r['locus'])].append(r['candidate'])
for (g,c),rr in contigs.items():
 rr.sort(key=lambda x:(x['start'],x['end'],x['locus']))
 for m,pp in cores.items():
  pp=list(map(set,pp));allko=set.union(*pp)
  for i,r in enumerate(rr):
   if not r['kos']&allko:continue
   ww=rr[max(0,i-5):i+6]
   if not all(any(z['kos']&p for z in ww) for p in pp):continue
   core=[(j,z) for j,z in enumerate(rr[max(0,i-5):i+6],max(0,i-5)) if z['kos']&allko]
   if max(z['end'] for j,z in core)-min(z['start'] for j,z in core)>15000:continue
   matrix[g][m]=True
   if m=='KdpABC' and g in reps95:
    lo=max(0,min(j for j,z in core)-5);hi=min(len(rr),max(j for j,z in core)+6)
    ff=[z for z in rr[lo:hi] if re.search(r'\bkdpF\b|ATPase.*(?:subunit F|F subunit)',z['gene']+' '+z['product'],re.I)]
    kdp.append(dict(mag_id=g,contig=c,core_start=min(z['start'] for j,z in core),core_end=max(z['end'] for j,z in core),annotated_kdpF=','.join(z['locus'] for z in ff)))
   break
 for i,r in enumerate(rr):
  for candidate in case_loci.get((g,r['locus']),[]):
   for j in range(max(0,i-10),min(len(rr),i+11)):
    z={k:v for k,v in rr[j].items() if k!='kos'};contexts.append(dict(candidate=candidate,strict=g in strict,strain_representative=assign.get(g,''),cds_offset=j-i,**z))
write('current-genome-modules.tsv',[dict(mag_id=g,strict=g in strict,**matrix[g]) for g in sorted(matrix)])
write('current-case-neighborhoods.tsv',contexts);write('kdpF-core-audit.tsv',kdp)
nt=read(R/'neighborhood-screen-v1/family-module-tests.tsv');relaxed=set();pat=re.compile(r'hypothetical|DUF|domain-containing|uncharacteri|unknown function',re.I)
for f in famprod:
 n=sum(famprod[f].values())
 if len(famgen[f])>=3 and min(famlen[f])>=30 and not famko[f] and sum(v for k,v in famprod[f].items() if pat.search(k))/n>=.5:relaxed.add(f)
write('relaxed-family-description.tsv',[dict(**r,relaxed_annotation_rule=r['family'] in relaxed) for r in nt if r['family'] in relaxed])
benchmark={}
for m in cores:
 top=sorted((x for x in nt if x['module']==m),key=lambda x:(-int(x['associated_genera']),float(x['p'])))[:12]
 for r in top:benchmark[(r['family'],m)]=r
for r in nt:
 if int(r['associated_genera']) and (re.search(r'Kdp|BetI|choline|ectoine hydroxylase|trehalose',r['products'],re.I) or 'K10674' in r['kos']):benchmark[(r['family'],r['module'])]=r
write('known-component-benchmark.tsv',[benchmark[k] for k in sorted(benchmark)])
members=read(R/'historical-members.tsv');hgroups=json.load(open(R/'historical-input-basename-groups.json'));labelinput={s:k.replace('-','_') for k,ss in hgroups.items() for s in ss};bycand=defaultdict(list)
for r in maps:bycand[r['candidate']].append(r)
for r in members:
 mm=bycand.get(r['candidate'],[]);sc=[x for x in mm if x['mag_id'] in strict]
 r.update(logged_input_basename=labelinput.get(r['sample'],'UNRESOLVED'),current_exact_loci=len(mm),current_products=json.dumps(sorted({x['product'] for x in mm})),current_refseq=json.dumps(sorted({a for x in mm for a in x['dbxrefs'].split(', ') if a.startswith('RefSeq:')})),current_strict_loci=len(sc),current_strict_strain_groups=len({assign[x['mag_id']] for x in sc}),current_loci=json.dumps([[x['mag_id'],x['locus']] for x in mm]))
write('historical-candidates-reconciled.tsv',members)
fg=defaultdict(list)
for r in members:fg[r['family_representative']].append(r)
write('historical-family-input-units.tsv',[dict(family=f,candidate_entries=len(rr),distinct_protein_sequences=len({r['protein_sha256'] for r in rr}),historical_labels=len({r['sample'] for r in rr}),logged_input_basename_groups=len({r['logged_input_basename'] for r in rr})) for f,rr in sorted(fg.items())])
tax=[]
for g in sorted(reps95):
 if inv[g]['classification'].endswith('s__'):
  p=Path(inv[g]['fasta_path']).parent/'qc/gtdbtk.tsv';row=read(p)[0];tax.append(dict(**inv[g],**{k:v for k,v in row.items() if k not in inv[g]}))
write('unassigned-species-representatives.tsv',tax)
receipt=dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),mapped_entries=len(bycand),mapped_never_hypothetical=sum(all(x['product']!='hypothetical protein' for x in mm) for mm in bycand.values()),historical_input_basename_groups=len({r['logged_input_basename'] for r in members}),relaxed_unknown_families=len(relaxed),relaxed_associations_three_genera=[r for r in nt if r['family'] in relaxed and int(r['associated_genera'])>=3],kdp_core_genomes=len({r['mag_id'] for r in kdp}),kdp_core_genomes_annotatedF=len({r['mag_id'] for r in kdp if r['annotated_kdpF']}),unassigned_species_representatives=len(tax),caveats=['Input-basename groups are conservative archive units, not confirmed biological libraries','Annotation names are predictions, not molecular-function validation','Relaxed rule chosen after round2 inspection; descriptive sensitivity, no inferential claims','Neighborhood rotations retained only as exploratory scores, not corrected significance'])
(O/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))
