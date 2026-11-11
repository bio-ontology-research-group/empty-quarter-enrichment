#!/usr/bin/env python3
"""Select references before functional results, using archived marker trees."""
from pathlib import Path
import csv,json,sys,heapq,itertools,hashlib,gzip,re,os
from collections import defaultdict
from Bio import Phylo
P=Path(sys.argv[1]);BASE=Path(sys.argv[2]);OUT=P/'analysis/reference-selection-v1';OUT.mkdir(parents=True,exist_ok=False)
R=BASE/'analysis';focal=list(csv.DictReader(open(R/'catalog-audit-v2/unassigned-species-representatives.tsv'),delimiter='\t'));wanted={r['mag_id'] for r in focal}
TREE=Path(os.path.expandvars('${EQ_FUNCTIONAL_ANALYSIS}/02_taxonomy/gtdbtk/classify'));trees=sorted(TREE.glob('gtdbtk.bac120.classify.tree.*.tree'));selected=defaultdict(dict);found=set();tree_inputs=[]
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
def accession(label):
 m=re.search(r'GC[AF]_\d+\.\d+',label or '');return m.group(0) if m else None
def add(q,acc,method,value,source):
 if not acc:return
 selected[q].setdefault(acc,[]).append(dict(method=method,value=value,source=source))
for path in trees:
 print('reading tree',path.name,flush=True);tree=Phylo.read(path,'newick');parents={c:n for n in tree.find_clades() for c in n.clades};tips={n.name:n for n in tree.get_terminals()};qs=wanted & set(tips)
 tree_inputs.append(dict(path=str(path),sha256=sha(path),query_tips=sorted(qs),tips=len(tips)))
 for q in sorted(qs):
  found.add(q);start=tips[q];queue=[(0.,0,start)];serial=itertools.count(1);seen=set();n=0
  while queue and n<5:
   distance,_,node=heapq.heappop(queue)
   if node in seen:continue
   seen.add(node);acc=accession(node.name) if node.is_terminal() else None
   if acc:add(q,acc,'marker_patristic_nearest',distance,str(path));n+=1
   neighbours=[(c,float(c.branch_length or 0)) for c in node.clades]
   if node in parents:neighbours.append((parents[node],float(node.branch_length or 0)))
   for c,length in neighbours:
    if c not in seen:heapq.heappush(queue,(distance+max(0.,length),next(serial),c))
 print('selected marker references for',len(qs),flush=True)
 del tree,parents,tips
# Always include available GTDB summary anchor/related neighbours, independent of function.
for r in focal:
 q=r['mag_id'];add(q,accession(r['closest_placement_reference']),'recorded_placement',r['closest_placement_ani'],'unassigned-species-representatives.tsv')
 related=r['other_related_references(genome_id,species_name,radius,ANI,AF)'];entries=[]
 for block in related.split(';'):
  bits=[x.strip() for x in block.split(',')]
  if len(bits)>=5 and accession(bits[0]):
   try:entries.append((float(bits[3]),accession(bits[0])))
   except ValueError:continue
 for ani,acc in sorted(entries,reverse=True)[:5]:add(q,acc,'recorded_related_ANI',ani,'unassigned-species-representatives.tsv')
# If tip is absent or fewer than three explicit references, deterministic same-rank fallback.
taxp=Path(os.path.expandvars('${GTDBTK_REFERENCE}/release226/taxonomy/gtdb_taxonomy.tsv'));tax={}
if not taxp.exists():
 candidates=list(taxp.parent.glob('*'));taxp=next((p for p in candidates if 'bac120' in p.name),taxp)
with open(taxp) as f:
 for line in f:
  acc,tx=line.rstrip('\n').split('\t')[:2];acc=accession(acc)
  if acc:tax[acc]=tx
for r in focal:
 q=r['mag_id']
 if q not in found or len(selected[q])<3:
  tx=r['classification'].split(';');rank='genus' if len(tx[5])>3 else 'family';prefix=';'.join(tx[:6 if rank=='genus' else 5])+';'
  matches=sorted(acc for acc,tx in tax.items() if tx.startswith(prefix))
  for acc in matches[:5]:add(q,acc,'deterministic_'+rank+'_fallback','NA',str(taxp))
rows=[]
for r in focal:
 for acc,evidence in sorted(selected[r['mag_id']].items()):rows.append(dict(focal=r['mag_id'],reference=acc,focal_taxonomy=r['classification'],reference_taxonomy=tax.get(acc,''),selection_evidence=json.dumps(evidence,separators=(',',':')),marker_tip_found=r['mag_id'] in found))
with open(OUT/'selected-reference-pairs.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
refs=sorted({r['reference'] for r in rows});(OUT/'accessions.txt').write_text('\n'.join(refs)+'\n')
receipt=dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=sha(__file__),focal_genomes=len(focal),marker_tips_found=len(found),marker_tips_missing=sorted(wanted-found),references=len(refs),pairs=len(rows),references_per_focal={r['mag_id']:len(selected[r['mag_id']]) for r in focal},tree_inputs=tree_inputs,taxonomy_input=dict(path=str(taxp),sha256=sha(taxp)),interpretation='References selected using phylogenetic and reported ANI proximity only; functional results unavailable at selection')
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt),flush=True)
