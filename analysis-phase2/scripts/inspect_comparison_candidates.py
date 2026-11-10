#!/usr/bin/env python3
from pathlib import Path
import csv,sys,collections,json
p=Path(sys.argv[1]);o=p/'analysis/metabolism-summary-v1';r=list(csv.DictReader((o/'focal-reference-comparisons.tsv').open(),delimiter='\t'));by={(x['focal'],x['module'],x['panel'],x['threshold_ratio']):x for x in r};out=[]
for x in r:
 if x['panel']!='all_deduplicated' or x['threshold_ratio']!='1.0':continue
 if x['focal_complete_lower']!='True' or int(x['reference_complete_upper'])!=0 or int(x['references'])<3:continue
 strict=by[x['focal'],x['module'],'all_deduplicated','1.1'];lenient=by[x['focal'],x['module'],'all_deduplicated','0.8'];quality=by[x['focal'],x['module'],'reported_QC_deduplicated','1.0']
 out.append(dict(focal=x['focal'],module=x['module'],name=x['name'],references=x['references'],reference_max_step_fraction=x['reference_fraction_max'],focal_complete_strict=strict['focal_complete_lower'],reference_complete_lenient=lenient['reference_complete_upper'],reported_QC_references=quality['references'],reported_QC_reference_complete=quality['reference_complete_upper']))
with (o/'candidate-differences.tsv').open('w') as f:
 names=['focal','module','name','references','reference_max_step_fraction','focal_complete_strict','reference_complete_lenient','reported_QC_references','reported_QC_reference_complete'];w=csv.DictWriter(f,fieldnames=names,delimiter='\t');w.writeheader();w.writerows(out)
print('Exploratory case nominations, not discoveries:',len(out))
for x in out:print(json.dumps(x))
print('Prespecified genus-unassigned cases: complete primary modules')
for g in ['D13_ont.19','D16_ont.3','NaB-G.1']:
 for x in r:
  if x['focal']==g and x['panel']=='all_deduplicated' and x['threshold_ratio']=='1.0' and x['focal_complete_lower']=='True':print(g,x['module'],x['name'],x['reference_complete_lower']+'/'+x['references'])
