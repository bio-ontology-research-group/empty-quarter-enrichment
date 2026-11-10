#!/usr/bin/env python3
"""Parse recorded recipes; actual concentrations/passages remain unconfirmed."""
import csv,json,re,sys,hashlib
from pathlib import Path
SALT=re.compile(r'(\d+(?:\.\d+)?)(?:\s*[-–]\s*(\d+(?:\.\d+)?))?\s*g\s*/\s*l\s+(?:sodium\s+chloride|NaCl|salt)\b',re.I)
LB=re.compile(r'(\d+(?:\.\d+)?)(?:\s*[-–]\s*(\d+(?:\.\d+)?))?\s*%\s*(?:\(?[wv]/[wv]\)?\s*)?(?:LB|Luria[- ]Bertani)\b',re.I)
SUB=['sucrose','glucose','pyruvate','acetate','starch','benzoate','phenol','mineral oil','crude oil']
def parse(s):
 salt=[{'low_g_l':float(m[1]),'high_g_l':float(m[2] or m[1]),'matched_text':m[0]} for m in SALT.finditer(s)]
 lb=[{'low_percent':float(m[1]),'high_percent':float(m[2] or m[1]),'matched_text':m[0]} for m in LB.finditer(s)]
 return dict(recorded_salt=json.dumps(salt),recorded_lb_percent=json.dumps(lb),lb_mentioned=bool(re.search(r'\bLB\b|Luria',s,re.I)),optional_mentioned='optional' in s.lower(),recorded_substrates=json.dumps([v for v in SUB if re.search(r'\b'+re.escape(v)+r'\b',s,re.I)]),interpretation='recorded_recipe_only_actual_use_unconfirmed',independent_culture='NA')
assert json.loads(parse('site 60; 100 g/L sodium chloride')['recorded_salt'])[0]['low_g_l']==100
assert json.loads(parse('40–150 g/L NaCl with optional 5–10% LB')['recorded_salt'])[0]['high_g_l']==150
assert not json.loads(parse('site 60 at 30 C; 20 mM sucrose')['recorded_salt'])
assert json.loads(parse('optional 5–10% LB')['recorded_lb_percent'])[0]['high_percent']==10
src=Path(sys.argv[1]);dst=Path(sys.argv[2]);rows=list(csv.DictReader(src.open(),delimiter='\t'));out=[]
for r in rows:out.append(dict(sample=r['sample'],cohort=r['cohort'],name=r['name'],source=r['source'],raw_medium=r['raw_medium'],**parse(r['raw_medium'])))
with dst.open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
print(json.dumps({'rows':len(out),'recorded_salt_rows':sum(r['recorded_salt']!='[]' for r in out),'input_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'output_sha256':hashlib.sha256(dst.read_bytes()).hexdigest()}))
