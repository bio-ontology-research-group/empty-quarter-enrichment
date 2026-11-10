#!/usr/bin/env python3
"""Correct dispersed-system definitions without changing adaptive HMM hits."""
import csv,json,sys,hashlib
from pathlib import Path
from collections import defaultdict
from scipy.stats import fisher_exact,binom
R=Path(sys.argv[1]);O=R/'reference-annotation-v1';S=O/'summary-v2';D=O/'summary-v3';D.mkdir(exist_ok=False)
rd=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
def write(name,rows):
 with open(D/name,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
matrix={r['genome']:r for r in rd(S/'genome-module-matrix.tsv')};ko=defaultdict(set)
for h in rd(S/'adaptive-hmm-hits.tsv'):ko[h['genome']].add(h['ko'])
dispersed={'Trk_Ktr':[{'K03498'},{'K03499'}],'Kup':[{'K03549'}],'MscL':[{'K03282'}],'ProP':[{'K03762'}],'BCCT':[{'K02168','K05020','K03451'}],'TreS':[{'K05343'}],'Choline_oxidase':[{'K17755'}],'OtsAB_fusion':[{'K16055'}]}
for g,r in matrix.items():
 r.pop('MscS')
 for m,pp in dispersed.items():r[m]=str(all(ko[g]&p for p in pp))
tests=rd(S/'descriptive-contrasts.tsv');tests=[r for r in tests if r['module']!='MscS'];assign=rd(S/'joint-strain-groups.tsv');groups=defaultdict(lambda:defaultdict(set))
for r in assign:
 if r['representative'] and r['group_origin'] in ('enrichment','reference'):groups[r['species']][r['group_origin']].add(r['representative'])
for r in tests:
 sp=r['species'];m=r['module'];eg=groups[sp]['enrichment'];rg=groups[sp]['reference'];a=sum(matrix[g][m]=='True' for g in eg);c=sum(matrix[g][m]=='True' for g in rg);n=len(eg);nr=len(rg)
 r.pop('q_unadjusted',None)
 r.update(enrichment_present=a,reference_present=c,prevalence_difference=a/n-c/nr,p_unadjusted=fisher_exact([[a,n-a],[c,nr-c]])[1] if r['eligible']=='True' else '',q_bh_adjusted='')
valid=sorted([r for r in tests if r['eligible']=='True'],key=lambda r:r['p_unadjusted']);running=1
for i in reversed(range(len(valid))):running=min(running,valid[i]['p_unadjusted']*len(valid)/(i+1));valid[i]['q_bh_adjusted']=running
power=[]
for sp,gg in groups.items():
 n=len(gg['enrichment']);nr=len(gg['reference'])
 for pr in (.1,.5,.9):
  for pe in (.1,.5,.9,1.):
   raw=0.;singlefirst=0.
   for a in range(n+1):
    for c in range(nr+1):
     prob=binom.pmf(a,n,pe)*binom.pmf(c,nr,pr);p=fisher_exact([[a,n-a],[c,nr-c]])[1]
     if p<.05:raw+=prob
     if p<.05/len(valid):singlefirst+=prob
   power.append(dict(species=sp,enrichment_groups=n,reference_groups=nr,reference_true_prevalence=pr,enrichment_true_prevalence=pe,power_raw_05=raw,power_bonferroni_or_first_BH=singlefirst))
write('genome-module-matrix.tsv',list(matrix.values()));write('descriptive-contrasts.tsv',tests);write('power-scenarios.tsv',power)
(D/'receipt.json').write_text(json.dumps(dict(script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),tests=len(valid),dispersed_systems={k:[sorted(z) for z in pp] for k,pp in dispersed.items()},dropped_model='K03442: no hit in any genome; not a validated Bacillota MscS-family absence assay',kup='No K03549 threshold hits, no biological absence claim',interpretation='Multiplicity-adjusted, not phylogeny- or reference-source-adjusted. Power is under independent Bernoulli sampling; first BH threshold assumes a single signal, not a general BH power calculation.',significant=[r for r in valid if r['q_bh_adjusted']<.05]),indent=2)+'\n')
print(json.dumps(dict(tests=len(valid),significant=[r for r in valid if r['q_bh_adjusted']<.05])))
