#!/usr/bin/env python3
import json,csv,gzip,hashlib,os,sys
from pathlib import Path
from collections import defaultdict,Counter
from export_current_cohort import fasta,sha
R=Path(sys.argv[1]);O=R/'sequence-crosschecks-v1';O.mkdir(exist_ok=False)
inv={x['mag_id']:x for x in csv.DictReader(open(R/'bakta-cohort-v1/genome-inventory.tsv'),delimiter='\t')}
sigs={};groups=defaultdict(list)
for gid,r in inv.items():
 dna=fasta(r['fasta_path']);parts=sorted((len(s),hashlib.sha256(s.encode()).hexdigest()) for s in dna.values());sig=hashlib.sha256(json.dumps(parts).encode()).hexdigest();sigs[gid]=sig;groups[sig].append(gid)
(O/'genome-sequence-identity.json').write_text(json.dumps({'method':'sorted multiset of lengths and sequence SHA256, strand as stored','genomes':len(inv),'groups':len(groups),'duplicate_groups':[g for g in groups.values() if len(g)>1],'signatures':sigs},indent=2)+'\n')
pairs=json.load(open(R/'ont-hifi-pairs.json'))['selected'];wanted=set(x[k] for x in pairs for k in ['ont','pb']);proteins=defaultdict(list)
targets=fasta(R/'historical-candidates.faa');hash_to_ids=defaultdict(list)
for k,s in targets.items():hash_to_ids[hashlib.sha256(s.rstrip('*').encode()).hexdigest()].append(k)
mapping=[]
for r in csv.DictReader(gzip.open(str(R/'bakta-cohort-v1/genes.tsv.gz'),'rt'),delimiter='\t'):
 gid=r['mag_id'];h=r['protein_sha256']
 if gid in wanted:proteins[gid].append(r)
 if h in hash_to_ids:
  for old in hash_to_ids[h]:mapping.append(dict(candidate=old,mag_id=gid,locus=r['locus'],protein_sha256=h,product=r['product'],dbxrefs=r['dbxrefs'],ko=r['ko'],eggnog_description=r['eggnog_description']))
rows=[]
for p in pairs:
 a=p['ont'];b=p['pb'];sets={g:{x['protein_sha256'] for x in proteins[g]} for g in [a,b]}
 for source,other in [(a,b),(b,a)]:
  for lo,hi in [(0,49),(50,99),(100,299),(300,100000)]:
   rr=[x for x in proteins[source] if lo<=int(x['protein_length'])<=hi]
   rows.append(dict(ont=a,pb=b,sample=p['sample'],ani=p['ani'],source=source,length_min=lo,length_max=hi,genome_sequence_identical=sigs[a]==sigs[b],proteins=len(rr),exact_sequence_in_other=sum(x['protein_sha256'] in sets[other] for x in rr)))
for name,rr in [('historical-candidate-exact-map.tsv',mapping),('paired-platform-protein-agreement.tsv',rows)]:
 with open(O/name,'w') as f:
  if rr:w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
summary=dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=sha(__file__),genomes=len(inv),sequence_groups=len(groups),candidate_entries=len(targets),mapped_candidate_entries=len({r['candidate'] for r in mapping}),mapping_rows=len(mapping),paired_genomes=len(pairs),pairs_with_exact_genome_sequence=sum(sigs[x['ont']]==sigs[x['pb']] for x in pairs),caveat='Platform-labelled genomes need assembly provenance confirmation before treating agreement as independent sequencing validation. Protein presence is exact identity, not an error estimate.')
(O/'receipt.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary))
