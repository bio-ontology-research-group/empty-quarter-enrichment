#!/usr/bin/env python3
"""Audit bin/assembly membership, archived depths, and exact source QC joins."""
import csv,json,sys,hashlib,os
from pathlib import Path
from collections import Counter
from export_current_cohort import fasta,sha
R=Path(sys.argv[1]);O=R/'assembly-source-audit-v1';O.mkdir(exist_ok=False)
rd=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
base=Path('/ibex/scratch/projects/c2014/rob/functional_analysis')
taxfile=base/'02_taxonomy/gtdbtk/classify/gtdbtk.bac120.summary.tsv';tax={r['user_genome']:r for r in rd(taxfile)}
qcfile=base/'01_mag_qc/checkm2/output/quality_report.tsv';qc={r['Name']:r for r in rd(qcfile)}
logs=[base/'02_taxonomy/gtdbtk/gtdbtk.log',base/'01_mag_qc/checkm2/output/checkm2.log']
manifest=[dict(role='source_taxonomy',path=str(taxfile),sha256=sha(taxfile)),dict(role='source_quality',path=str(qcfile),sha256=sha(qcfile))]
for p in logs:
 (O/p.name).write_text(p.read_text());manifest.append(dict(role='source_log',path=str(p),sha256=sha(p)))
cache={};rows=[]
for r in rd(R/'bakta-cohort-v1/genome-inventory.tsv'):
 g=r['mag_id'];p=Path(r['fasta_path']);adir=p.parents[2];assemblies=sorted(adir.glob('*assembly.fa'));assert len(assemblies)==1,(g,assemblies);ap=assemblies[0];resolved=ap.resolve();key=str(resolved)
 if key not in cache:
  dna=fasta(ap);sigs=Counter(hashlib.sha256(v.encode()).hexdigest() for v in dna.values());depth=resolved.parent/'depth.txt';depthrows={}
  manifest.append(dict(role='whole_assembly',path=str(ap),resolved=key,sha256=sha(ap)))
  if depth.exists():
   raw=rd(depth);depthrows={z['contigName']:z for z in raw};(O/(r['sample_id']+'_'+r['platform']+'_depth.tsv')).write_bytes(depth.read_bytes());manifest.append(dict(role='depth',path=str(depth),resolved=str(depth.resolve()),sha256=sha(depth)))
  cache[key]=(sigs,depthrows)
 sigs,depthrows=cache[key];genome=fasta(p);gs=Counter(hashlib.sha256(v.encode()).hexdigest() for v in genome.values());unmatched=sum((gs-sigs).values());coverage=[]
 for c,seq in genome.items():
  if c in depthrows and int(float(depthrows[c]['contigLen']))==len(seq):coverage.append((len(seq),float(depthrows[c]['totalAvgDepth'])))
 tr=rd(p.parent/'qc/gtdbtk.tsv')[0];qr=rd(p.parent/'qc/checkm.tsv')[0]
 tmatch=g in tax and all(str(tax[g].get(k,''))==v for k,v in tr.items());qmatch=g in qc and all(str(qc[g].get(k,''))==v for k,v in qr.items())
 rows.append(dict(mag_id=g,assembly_path=str(ap),assembly_resolved=key,contigs=len(genome),unmatched_contigs=unmatched,depth_contigs=len(coverage),depth_bp=sum(n for n,d in coverage),genome_bp=sum(map(len,genome.values())),weighted_mean_depth=sum(n*d for n,d in coverage)/sum(n for n,d in coverage) if coverage else '',exact_source_taxonomy_row=tmatch,exact_source_quality_row=qmatch))
with open(O/'genome-assembly-depth.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
(O/'input-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
receipt=dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=sha(__file__),genomes=len(rows),distinct_assemblies=len(cache),all_contigs_match=sum(r['unmatched_contigs']==0 for r in rows),full_depth_coverage=sum(r['depth_bp']==r['genome_bp'] for r in rows),exact_source_taxonomy_rows=sum(r['exact_source_taxonomy_row'] for r in rows),exact_source_quality_rows=sum(r['exact_source_quality_row'] for r in rows),unmatched=[r for r in rows if r['unmatched_contigs']],interpretation='Within-library assembly depths are not calibrated relative abundances across libraries. Source-run release information transfers only to exact row matches; remaining rows have unrecovered source releases.')
(O/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))
