#!/usr/bin/env python3
"""Freeze a broad, outcome-independent set of metabolic module definitions."""
from pathlib import Path
import urllib.request,json,hashlib,re,time,sys
P=Path(sys.argv[1]);O=P/'analysis/module-definitions-v1';O.mkdir(exist_ok=True)
ids='M00001 M00004 M00006 M00008 M00009 M00012 M00015 M00018 M00027 M00033 M00036 M00150 M00165 M00173 M00175 M00176 M00307 M00377 M00529 M00530 M00531 M00540 M00541 M00551 M00555 M00565 M00568 M00569 M00579 M00595 M00596 M00597 M00612 M00631 M00741 M00854 M00855 M00878 M00919 M00975'.split()
# Modules supplement whole-genome compatible-solute/ion transport and fermentation markers.
extra='K01546 K01547 K01548 K10674 K02000 K02001 K02002 K05845 K05846 K05847 K02168 K05020 K03451 K03762 K03498 K03499 K03549 K03282 K08926 K08927 K08928 K08929 K13991 K13992 K13994 K10670 K10671 K10672 K21576 K21577 K10793 K10794 K10795 K10796 K00248 K00249 K00250 K00251 K00016 K00018 K01567 K00128 K00001 K00626 K00074 K00929 K00634 K00697 K01087 K05343'.split()
def fields(txt):
 d={};key=''
 for line in txt.splitlines():
  if line[:12].strip():key=line[:12].strip();d.setdefault(key,[])
  if key:d[key].append(line[12:].strip())
 return {k:' '.join(v).strip() for k,v in d.items()}
queue=ids.copy();defs={}
while queue:
 m=queue.pop(0)
 if m in defs:continue
 p=O/(m+'.txt');url='https://rest.kegg.jp/get/'+m
 if not p.exists():
  for attempt in range(3):
   try:
    req=urllib.request.Request(url,headers={'User-Agent':'research-module-audit/1.0'});data=urllib.request.urlopen(req,timeout=60).read();p.write_bytes(data);break
   except Exception:
    if attempt==2:raise
    time.sleep(2)
  time.sleep(.4)
 d=fields(p.read_text());assert d.get('ENTRY','').startswith(m) and d.get('DEFINITION'),(m,d)
 defs[m]=dict(id=m,name=d['NAME'],definition=d['DEFINITION'],source=url,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),primary=m in ids)
 queue.extend(x for x in re.findall(r'M\d{5}',d['DEFINITION']) if x not in defs)
 print(m,d['NAME'],d['DEFINITION'],flush=True)
(O/'modules.json').write_text(json.dumps(defs,indent=2)+'\n')
kos=sorted(set(extra)|{k for d in defs.values() for k in re.findall(r'K\d{5}',d['definition'])})
(O/'kos.txt').write_text('\n'.join(kos)+'\n')
(O/'receipt.json').write_text(json.dumps(dict(primary_modules=len(ids),expanded_modules=len(defs),ko_models=len(kos),extra_marker_kos=extra,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),outcome_status='No functional results examined when this panel was frozen'),indent=2)+'\n')
print('TOTAL',len(defs),'modules',len(kos),'KO models')
