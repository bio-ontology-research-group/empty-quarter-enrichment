#!/usr/bin/env python3
from pathlib import Path
import re,json,hashlib,sys
p=Path(sys.argv[1]);src=p/'literature/coordinator-replicon/genbank/CP141945.1.gb';s=src.read_text();assert s.startswith('LOCUS       CP141945') and 'VERSION     CP141945.1' in s
rows=[]
for block in re.split(r'(?m)^     CDS             ',s)[1:]:
 location=block.splitlines()[0];block=re.split(r'(?m)^     [a-zA-Z]',block)[0];flat=' '.join(line.strip() for line in block.splitlines()[1:]);q={k:v for k,v in re.findall(r'/(\w+)="(.*?)"',flat)}
 if q.get('gene') in ['proP','kdpA','kdpB','kdpC','ectA','ectB'] or q.get('product') in ['ectoine synthase','ectoine hydroxylase']:rows.append(dict(location=location,**{k:q.get(k,'') for k in ['gene','locus_tag','product','protein_id']}))
assert {'proP','kdpA','kdpB','kdpC','ectA','ectB'} <= {x['gene'] for x in rows}
assert any(x['product']=='ectoine synthase' for x in rows)
out=p/'analysis/round4-adjudication-v1/public-replicon-precedent.json';out.write_text(json.dumps(dict(accession='CP141945.1',organism='Novosphingobium sp. RL4',description='plasmid unnamed, complete sequence',bases=1820724,topology='circular',source_url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=CP141945.1&rettype=gbwithparts&retmode=text',sha256=hashlib.sha256(src.read_bytes()).hexdigest(),features=rows,interpretation='Independent confirmation of prior deposited same-replicon annotations; not experimentally verified functions or an exhaustive prevalence survey.'),indent=2)+'\n');print(rows)
