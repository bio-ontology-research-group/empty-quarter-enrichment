#!/usr/bin/env python3
"""Report bounded gene neighbourhoods; genomic colocation is not expression."""
from pathlib import Path
import csv,json,re,sys,collections
from module_logic import parse,evaluate
p=Path(sys.argv[1]);a=p/'analysis';o=a/'metabolism-summary-v1';defs=json.loads((a/'module-definitions-v1/modules.json').read_text())|json.loads((a/'module-definitions-v1/component-rules.json').read_text());e=list(csv.DictReader((o/'gene-profile-evidence.tsv').open(),delimiter='\t'));by=collections.defaultdict(dict)
for r in e:
 if r['primary']!='True':continue
 d=by[r['genome']].setdefault(r['protein'],dict(contig=r['contig'],start=int(r['gene_start']),end=int(r['gene_end']),strand=r['strand'],protein=r['protein'],partial=re.search(r'partial=([^;]+)',r['prodigal_attributes']).group(1),kos=set()))
 d['kos'].add(r['ko'])
def kos(mid):
 expr=defs[mid]['definition'];out=set(re.findall(r'K\d{5}',expr))
 for ref in re.findall(r'M\d{5}',expr):out.update(kos(ref))
 return out
rows=[]
for genome,genes in sorted(by.items()):
 for mid,d in defs.items():
  relevant=kos(mid);contigs=collections.defaultdict(list)
  for g in genes.values():
   if g['kos'] & relevant:contigs[g['contig']].append(g)
  best=None
  for contig,gg in contigs.items():
   gg.sort(key=lambda x:x['start'])
   for i,g in enumerate(gg):
    window=[];present=set()
    for h in gg[i:]:
     if h['end']-g['start']+1>15000:break
     window.append(h);present.update(h['kos'])
     if evaluate(parse(d['definition']),present,defs)[0]:
      span=max(v['end'] for v in window)-g['start']+1
      candidate=(span,contig,g['start'],max(v['end'] for v in window),window.copy())
      if best is None or candidate[:4]<best[:4]:best=candidate
      break
  if best:
   span,contig,start,end,window=best
   rows.append(dict(genome=genome,module=mid,name=d['name'],contig=contig,start=start,end=end,span_bp=span,genes=len(window),any_partial=any(g['partial']!='00' for g in window),strands=','.join(sorted({g['strand'] for g in window})),proteins=';'.join(g['protein'] for g in window),gene_ko_evidence=json.dumps([{k:sorted(v) if isinstance(v,set) else v for k,v in g.items()} for g in window],separators=(',',':'))))
with (o/'local-module-windows.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print(len(rows),'smallest complete primary-score neighbourhoods within 15 kb; gene specificity and distinct subunit identity require individual audit')
