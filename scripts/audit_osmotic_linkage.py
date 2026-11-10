#!/usr/bin/env python3
"""Census physical co-occurrence in frozen primary KOfam hits; no new gene calls.
Same-contig carriage is a linkage observation, not plasmid classification.
Split CDS can satisfy a KO call. Coordinates are assembly-specific.
"""
from pathlib import Path
import csv, collections, hashlib, json
ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'analysis-phase2/metabolism-summary-v1'
OUT=ROOT/'revision-20261105';OUT.mkdir(exist_ok=True)
def read(name):
 with (SOURCE/name).open() as f:yield from csv.DictReader(f,delimiter='\t')
origin={r['genome']:r['origin'] for r in read('module-matrix.tsv')}
sets={'ectABC':{'K00836','K06718','K06720'},'kdpABC':{'K01546','K01547','K01548'},'proP':{'K03762'}}
contigs=collections.defaultdict(list)
for r in read('gene-profile-evidence.tsv'):
 if r['primary']=='True' and r['ko'] in set.union(*sets.values()):contigs[r['genome'],r['contig']].append(r)
rows=[]
for genome in sorted(origin):
 gc=[(contig,hits) for (g,contig),hits in contigs.items() if g==genome]
 allkos={r['ko'] for _,hits in gc for r in hits}
 linked=[]
 for contig,hits in gc:
  kos={r['ko'] for r in hits}
  if all(s <= kos for s in sets.values()):linked.append(contig)
 rows.append({'genome':genome,'origin':origin[genome],**{k:int(v<=allkos) for k,v in sets.items()},'all_three_on_one_contig':int(bool(linked)),'contigs':';'.join(sorted(linked))})
with (OUT/'osmotic-linkage-census.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
summary={}
for o in sorted(set(origin.values())):
 x=[r for r in rows if r['origin']==o];summary[o]={'genomes':len(x),'all_three_anywhere':sum(all(r[k] for k in sets) for r in x),'same_contig':sum(r['all_three_on_one_contig'] for r in x)}
summary['linked_genomes']=[r['genome'] for r in rows if r['all_three_on_one_contig']]
summary['input_sha256']={n:hashlib.sha256((SOURCE/n).read_bytes()).hexdigest() for n in ['module-matrix.tsv','gene-profile-evidence.tsv']}
(OUT/'linkage-summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
