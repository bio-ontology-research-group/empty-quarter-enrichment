#!/usr/bin/env python3
"""Post-review full-assembly cohort census of the C27 secondary replicon."""
from pathlib import Path
import csv,json,hashlib,subprocess,sys,concurrent.futures,os
p=Path(sys.argv[1]);base=Path(sys.argv[2]);o=p/'analysis/replicon-cohort-v1';o.mkdir(exist_ok=True);(o/'alignments').mkdir(exist_ok=True)
sources=json.loads((base/'provenance/current-assembly-logs.json').read_text())['records'];query=p/'analysis/replicon-followup-v1/C-27.9-contig261.fna';fields='qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'.split();blast='/ibex/scratch/projects/c2014/rob/miniconda3/envs/gapseq-env/bin/blastn'
# Mirror only provenance. Whole-assembly inputs are already frozen in base/frozen-inputs-v1.
freeze=json.loads((base/'frozen-inputs-v1/manifest.json').read_text());sha_by_source={r['path']:r for r in freeze}
def run(r):
 src=Path(r['resolved']);tag=r['sample']+'_'+r['platform'];out=o/'alignments'/(tag+'.tsv')
 with out.open('w') as f:subprocess.run([blast,'-query',str(query),'-subject',str(src),'-task','megablast','-dust','no','-evalue','1e-20','-outfmt','6 '+' '.join(fields)],stdout=f,stderr=subprocess.DEVNULL,check=True)
 hits=list(csv.DictReader(out.open(),fieldnames=fields,delimiter='\t'));ret=[];summary=dict(sample=r['sample'],platform=r['platform'],source=str(src),sha256=hashlib.sha256(src.read_bytes()).hexdigest())
 for cutoff in [95,99]:
  hh=[h for h in hits if float(h['pident'])>=cutoff and int(h['length'])>=1000];ints=sorted(tuple(sorted([int(h['qstart']),int(h['qend'])])) for h in hh);merged=[]
  for a,b in ints:
   if merged and a<=merged[-1][1]+1:merged[-1][1]=max(b,merged[-1][1])
   else:merged.append([a,b])
  summary['covered_bases_'+str(cutoff)]=sum(b-a+1 for a,b in merged);summary['fraction_'+str(cutoff)]=summary['covered_bases_'+str(cutoff)]/193401
  if cutoff==95:ret=[dict(sample=r['sample'],platform=r['platform'],**h) for h in hh]
 old=sha_by_source.get(r['assembly']) or sha_by_source.get(str(src));summary['frozen_input_matches']=old['sha256']==summary['sha256'] if old else 'unmatched_source_path'
 return summary,ret
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:results=list(ex.map(run,sources))
for name,rows in [('assembly-summary.tsv',[r for r,h in results]),('qualifying-alignments.tsv',[x for r,h in results for x in h])]:
 with (o/name).open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
(o/'receipt.json').write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),assemblies=len(sources),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),query_sha256=hashlib.sha256(query.read_bytes()).hexdigest(),version=subprocess.check_output([blast,'-version'],text=True)),indent=2)+'\n');print('COMPLETE',len(sources))
