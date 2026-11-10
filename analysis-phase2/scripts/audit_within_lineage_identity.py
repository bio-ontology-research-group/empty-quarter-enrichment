#!/usr/bin/env python3
import csv,json,hashlib,sys,collections
from pathlib import Path
p=Path(sys.argv[1]);o=p/'analysis/within-lineage-v1';r=[]
for block in (o/'kdp-regions.fna').read_text().split('>')[1:]:
 h,*seq=block.splitlines();s=''.join(seq);rc=s.translate(str.maketrans('ACGTacgt','TGCAtgca'))[::-1];r.append(dict(region=h,bases=len(s),canonical_sha256=hashlib.sha256(min(s,rc).encode()).hexdigest()))
(o/'kdp-region-identity.json').write_text(json.dumps(r,indent=2)+'\n');genes=list(csv.DictReader((o/'gene-evidence.tsv').open(),delimiter='\t'));groups={'Sphingomonas':['C-13.2','C-23.8','C-27.9','D13_ont.30'],'Oceanipulchritudinaceae':['C-21.1','D13_ont.6','D13_pb.3','D16_ont.3','D16_pb.15']};out=[]
for group,ids in groups.items():
 for ko in ['K00836','K06718','K06720','K01546','K01547','K01548','K00036','K00033']:
  gg=[g for g in genes if g['genome'] in ids and g['ko']==ko and g['primary']=='True']
  out.append(dict(lineage=group,ko=ko,genomes=len({g['genome'] for g in gg}),hits=len(gg),unique_protein_sequences=len({g['protein_sha256'] for g in gg}),amino_acid_lengths=','.join(str(n) for n in sorted({int(g['amino_acids']) for g in gg}))))
with (o/'protein-identity-summary.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t');w.writeheader();w.writerows(out)
d16=[x for x in r if x['region'].split('|')[0] in groups['Oceanipulchritudinaceae']];assert len(d16)==5 and len({x['canonical_sha256'] for x in d16})==1 and {x['bases'] for x in d16}=={5335}
print('D16 lineage: five identical canonical 5335-bp Kdp regions; per-KO protein identities written')

from module_logic import summarize
defs=json.loads((p/'analysis/module-definitions-v1/modules.json').read_text())|json.loads((p/'analysis/module-definitions-v1/component-rules.json').read_text())
module_rows=[]
for group,ids in groups.items():
 for gid in ids:
  present={g['ko'] for g in genes if g['genome']==gid and g['primary']=='True'}
  for mid in ['M00033','M00006','KdpABC']:
   module_rows.append(dict(lineage=group,genome=gid,module=mid,**summarize(defs[mid]['definition'],present,defs)))
with (o/'within-lineage-module-concordance.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(module_rows[0]),delimiter='\t');w.writeheader();w.writerows(module_rows)
