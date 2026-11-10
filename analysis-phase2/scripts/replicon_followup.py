#!/usr/bin/env python3
"""Outcome-motivated R4 replicon audit: whole-assembly nucleotide matches, no bin-absence inference."""
from pathlib import Path
import csv,json,hashlib,subprocess,sys,shutil,os
p=Path(sys.argv[1]);o=p/'analysis/replicon-followup-v1';u=p/'analysis/uniform-metabolism-v1'
for d in ['sources','alignments']:(o/d).mkdir(parents=True,exist_ok=True)
def fasta(f):
 name=None;seq=[]
 for l in f.open():
  if l.startswith('>'):
   if name is not None:yield name,''.join(seq)
   name=l[1:].split()[0];seq=[]
  else:seq.append(l.strip())
 if name is not None:yield name,''.join(seq)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
query=o/'C-27.9-contig261.fna';seq=dict(fasta(u/'genomes/C-27.9.fna'))['contig_261'];query.write_text('>C27_contig261\n'+seq+'\n')
rows=[];manifest=[];sources=json.loads((o/'assembly-sources.json').read_text());fields='qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'.split();blast='/ibex/scratch/projects/c2014/rob/miniconda3/envs/gapseq-env/bin/blastn'
for r in sources:
 tag=r['sample']+'_'+r['platform'];src=Path(r['resolved']);dst=o/'sources'/(tag+'.fna');shutil.copy2(src,dst);manifest.append(dict(tag=tag,source=str(src),copy=str(dst),sha256=sha(dst)))
 info=src.parent/'assembly_info.txt';idata={}
 if info.exists():
  cp=o/'sources'/(tag+'.assembly_info.txt');shutil.copy2(info,cp);manifest.append(dict(tag=tag,source=str(info),copy=str(cp),sha256=sha(cp)))
  for line in cp.read_text().splitlines():
   if line.startswith('#') or not line.strip():continue
   a=line.split('\t');idata[a[0]]=a
 out=o/'alignments'/(tag+'.tsv')
 with out.open('w') as f:subprocess.run([blast,'-query',str(query),'-subject',str(dst),'-task','megablast','-dust','no','-evalue','1e-20','-outfmt','6 '+' '.join(fields),'-num_threads','4'],stdout=f,check=True)
 hits=list(csv.DictReader(out.open(),fieldnames=fields,delimiter='\t'));intervals=[]
 for h in hits:
  if float(h['pident'])>=95 and int(h['length'])>=1000:
   a,b=sorted([int(h['qstart']),int(h['qend'])]);intervals.append((a,b));z=idata.get(h['sseqid'],[])
   rows.append(dict(sample=r['sample'],platform=r['platform'],**h,assembly_info=';'.join(z)))
 merged=[]
 for a,b in sorted(intervals):
  if merged and a<=merged[-1][1]+1:merged[-1][1]=max(b,merged[-1][1])
  else:merged.append([a,b])
 r['query_covered_bases_95pct_1kb']=sum(b-a+1 for a,b in merged);r['query_coverage_fraction']=r['query_covered_bases_95pct_1kb']/len(seq);r['qualifying_hits']=sum(x['sample']==r['sample'] and x['platform']==r['platform'] for x in rows)
with (o/'qualifying-alignments.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
(o/'summary.json').write_text(json.dumps(sources,indent=2)+'\n');(o/'source-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');(o/'receipt.json').write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=sha(Path(__file__)),query_sha256=sha(query),blast_version=subprocess.check_output([blast,'-version'],text=True),interpretation='Whole-assembly coverage; Flye circular flag is assembly evidence, not independent plasmid classification.'),indent=2)+'\n')
print([(r['sample'],r['platform'],r['query_coverage_fraction']) for r in sources])
