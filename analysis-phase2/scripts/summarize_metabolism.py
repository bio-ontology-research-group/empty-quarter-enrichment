#!/usr/bin/env python3
"""Convert retained domain scores to auditable KO and module matrices."""
from pathlib import Path
import sys,json,csv,hashlib,collections
from module_logic import summarize
P=Path(sys.argv[1]); O=P/'analysis/uniform-metabolism-v1'; D=P/'analysis/metabolism-summary-v1';D.mkdir(exist_ok=True)
def load(p):return json.loads(p.read_text())
def write(name,rows):
 if not rows:return
 with (D/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
genomes=load(O/'genomes.json');models=load(O/'models.json');defs=load(P/'analysis/module-definitions-v1/modules.json');defs.update(load(P/'analysis/module-definitions-v1/component-rules.json'));unknown={x['ko'] for x in load(O/'unassayed-models.json')}
evidence=[];present={ratio:collections.defaultdict(set) for ratio in (.8,1.,1.1)}
for m in models:
 ko=m['ko'];th=m['threshold_record'];threshold=float(th['threshold']);score_type=th['score_type'];assert score_type in ('full','domain'),th
 path=O/'hmm'/(ko+'.dom')
 if not (O/'logs'/(ko+'.hmm.ok')).exists():raise RuntimeError('Incomplete profile '+ko)
 # Collapse multiple domain records for a protein to its highest domain score.
 best={}
 for line in path.open():
  if line.startswith('#') or not line.strip():continue
  t=line.split(maxsplit=22);target=t[0];g,protein=target.split('|',1);full=float(t[7]);dom=float(t[13]);score=full if score_type=='full' else dom
  r=dict(genome=g,protein=protein,ko=ko,score_type=score_type,score=score,threshold=threshold,ratio=score/threshold,full_score=full,domain_score=dom,full_evalue=t[6],domain_i_evalue=t[12],hmm_coverage=(int(t[16])-int(t[15])+1)/int(t[5]),protein_length=int(t[2]),hmm_length=int(t[5]),hmm_start=int(t[15]),hmm_end=int(t[16]),protein_start=int(t[17]),protein_end=int(t[18]),primary=score>=threshold)
  if target not in best or (score,dom)>(best[target]['score'],best[target]['domain_score']):best[target]=r
 for r in best.values():
  evidence.append(r)
  for ratio in present:
   if r['score']>=ratio*threshold:present[ratio][r['genome']].add(ko)
# Join every retained hit to its actual Prodigal coordinates and sequence.
by_hit=collections.defaultdict(list)
for r in evidence:by_hit[(r['genome'],r['protein'])].append(r)
joined=set()
for g in genomes:
 current=None;seq=[];coordinates=None
 def flush():
  if current is not None and (g['id'],current) in by_hit:
   raw_sequence=''.join(seq);sequence=raw_sequence.rstrip('*')
   for hit in by_hit[g['id'],current]:
    hit.update(coordinates);hit['protein_sha256']=hashlib.sha256(sequence.encode()).hexdigest()
    hit['amino_acid_length']=len(sequence);hit['terminal_stop_present']=raw_sequence.endswith('*')
    assert len(raw_sequence)==hit['protein_length'],(g['id'],current,len(raw_sequence),hit['protein_length'])
   joined.add((g['id'],current))
 for line in (O/'proteins'/(g['id']+'.faa')).open():
  if line.startswith('>'):
   flush();fields=line[1:].strip().split(' # ');current=fields[0].split()[0];seq=[]
   coordinates=dict(contig=current.rsplit('_',1)[0],gene_start=int(fields[1]),gene_end=int(fields[2]),strand=fields[3],prodigal_attributes=fields[4])
  elif current is not None:seq.append(line.strip())
 flush()
assert joined==set(by_hit),set(by_hit)-joined
write('gene-profile-evidence.tsv',sorted(evidence,key=lambda r:(r['genome'],r['ko'],r['protein'])))
rows=[]
for ratio,mapping in present.items():
 for g in genomes:
  for mid,d in defs.items():
   rows.append(dict(genome=g['id'],origin=g['origin'],focal=g['focal'],threshold_ratio=ratio,module=mid,name=d['name'],**summarize(d['definition'],mapping[g['id']],defs,unknown)))
write('module-matrix.tsv',rows)
write('genome-ko-counts.tsv',[dict(genome=g['id'],origin=g['origin'],focal=g['focal'],primary_kos=len(present[1.][g['id']]),lenient_kos=len(present[.8][g['id']]),strict_kos=len(present[1.1][g['id']])) for g in genomes])
(D/'receipt.json').write_text(json.dumps(dict(genomes=len(genomes),modules=len(defs),profiles=len(models),unknown_kos=sorted(unknown),evidence_rows=len(evidence),matrix_rows=len(rows),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),logic_sha256=hashlib.sha256(Path(__file__).with_name('module_logic.py').read_bytes()).hexdigest(),input_receipt_sha256=hashlib.sha256((O/'receipt.json').read_bytes()).hexdigest()),indent=2)+'\n')
print('Summarized',len(genomes),'genomes;',len(models),'profiles;',len(evidence),'gene hits;',len(rows),'module rows')
