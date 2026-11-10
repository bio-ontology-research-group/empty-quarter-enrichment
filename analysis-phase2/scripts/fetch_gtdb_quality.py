#!/usr/bin/env python3
import urllib.request,hashlib,gzip,csv,json,sys,shutil,os
from pathlib import Path
p=Path(sys.argv[1]);o=p/'analysis/gtdb-reference-quality-v1';o.mkdir(exist_ok=True);root='https://data.gtdb.ecogenomic.org/releases/release226/226.0/';name='bac120_metadata_r226.tsv.gz'
for n in [name,'MD5SUM.txt','METHODS.txt','FILE_DESCRIPTIONS.txt']:
 dst=o/n
 if not dst.exists():
  with urllib.request.urlopen(root+n,timeout=120) as inp,(o/(n+'.part')).open('wb') as out:shutil.copyfileobj(inp,out)
  (o/(n+'.part')).rename(dst)
md5=hashlib.md5((o/name).read_bytes()).hexdigest();lines=[l for l in (o/'MD5SUM.txt').read_text().splitlines() if l.split()[-1].lstrip('*./')==name];assert len(lines)==1 and lines[0].split()[0]==md5,(md5,lines)
wanted=set((p/'analysis/reference-selection-v1/accessions.txt').read_text().split());rows=[]
with gzip.open(o/name,'rt') as f:
 reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames
 for r in reader:
  if r['accession'].removeprefix('RS_').removeprefix('GB_') in wanted:rows.append(r)
with (o/'selected-reference-metadata.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
(o/'receipt.json').write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),source=root+name,sha256=hashlib.sha256((o/name).read_bytes()).hexdigest(),md5_verified=True,selected_rows=len(rows),wanted=len(wanted),missing=sorted(wanted-{r['accession'].removeprefix('RS_').removeprefix('GB_') for r in rows}),quality_fields=[x for x in fields if any(k in x for k in ['checkm','complet','contamin'])]),indent=2)+'\n');print('selected',len(rows),'metadata rows; verified publisher MD5')
