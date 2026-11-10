#!/usr/bin/env python3
"""Lossless current-cohort gene/context export. No biological hypothesis tests."""
import argparse,csv,gzip,hashlib,json,os,sys,time
from pathlib import Path
from urllib.parse import unquote
from collections import Counter

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def fasta(p):
 result={};name=None;parts=[]
 def save():
  if name is not None:
   if name in result:raise ValueError('duplicate FASTA ID '+name)
   result[name]=''.join(parts).upper()
 with open(p) as f:
  for line in f:
   if line.startswith('>'):save();name=line[1:].split()[0];parts=[]
   elif line.strip():parts.append(line.strip())
 save();return result
def attributes(s):
 out={}
 for part in s.split(';'):
  if '=' in part:
   k,v=part.split('=',1)
   if k in out:raise ValueError('duplicate GFF attribute '+k)
   out[k]=unquote(v)
 return out

def run(manifest,out):
 out.mkdir(parents=True,exist_ok=False)
 rows=list(csv.DictReader(open(manifest),delimiter='\t'))
 ids=[r['mag_id'] for r in rows]
 if len(rows)!=943 or len(set(ids))!=943:raise ValueError('unexpected manifest identity')
 inventory=[];inputs=[];total=0
 fields=['mag_id','sample_id','contig','start','end','strand','locus','gene','product','ec','inference','protein_length','protein_sha256','cds_phase']
 with gzip.open(out/'genes.tsv.gz','wt') as gf,open(out/'proteins.faa','w') as pf,open(out/'genomes.txt','w') as lf:
  w=csv.DictWriter(gf,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
  for row in rows:
   gid=row['mag_id'];genome=Path(row['fasta_path']);root=genome.parent;a=root/'annotations/prokka';paths={'genome':genome,'annotation_fna':a/(gid+'.fna'),'gff':a/(gid+'.gff'),'faa':a/(gid+'.faa'),'qc':root/'qc/checkm.tsv','taxonomy':root/'qc/gtdbtk.tsv'}
   item=dict(row);item['status']='pending';inventory.append(item)
   if any(not p.is_file() for p in paths.values()):
    item.update(status='missing_input',missing=';'.join(k for k,p in paths.items() if not p.is_file()));continue
   for role,p in paths.items():inputs.append({'mag_id':gid,'role':role,'path':str(p),'resolved':str(p.resolve()),'bytes':p.stat().st_size,'sha256':sha(p)})
   dna=fasta(genome);annotation=fasta(paths['annotation_fna'])
   if dna!=annotation:item['status']='annotation_genome_mismatch';continue
   proteins={k:v.rstrip('*') for k,v in fasta(paths['faa']).items()}
   qc=list(csv.DictReader(open(paths['qc']),delimiter='\t'))
   if len(qc)!=1 or qc[0]['Name']!=gid:raise ValueError('QC ID mismatch '+gid)
   tax=list(csv.DictReader(open(paths['taxonomy']),delimiter='\t'))
   if len(tax)!=1 or tax[0]['user_genome']!=gid:raise ValueError('taxonomy ID mismatch '+gid)
   item.update(completeness=qc[0]['Completeness'],contamination=qc[0]['Contamination'],classification=tax[0]['classification'],genome_bp=sum(map(len,dna.values())),contigs=len(dna))
   gene_rows=[];seen=set()
   with open(paths['gff']) as f:
    for line in f:
     if line.startswith('##FASTA'):break
     if not line.strip() or line.startswith('#'):continue
     z=line.rstrip('\n').split('\t')
     if len(z)!=9:raise ValueError('ragged GFF '+gid)
     if z[2]!='CDS':continue
     at=attributes(z[8]);locus=at['ID'];c=z[0];start=int(z[3]);end=int(z[4])
     if locus in seen or locus not in proteins:raise ValueError('CDS/protein identity mismatch '+gid+' '+locus)
     if c not in dna or not (1<=start<=end<=len(dna[c])):raise ValueError('invalid CDS geometry '+gid+' '+locus)
     seen.add(locus);seq=proteins[locus]
     gene_rows.append(dict(mag_id=gid,sample_id=row['sample_id'],contig=c,start=start,end=end,strand=z[6],locus=locus,gene=at.get('gene',''),product=at.get('product',''),ec=at.get('eC_number',''),inference=at.get('inference',''),protein_length=len(seq),protein_sha256=hashlib.sha256(seq.encode()).hexdigest(),cds_phase=z[7]))
   if seen!=set(proteins):raise ValueError('unmatched FAA genes '+gid)
   for g in sorted(gene_rows,key=lambda x:(x['contig'],x['start'],x['end'],x['locus'])):
    w.writerow(g);pf.write('>'+gid+'|'+g['locus']+'\n'+proteins[g['locus']]+'\n')
   lf.write(str(genome)+'\n');item.update(status='verified',proteins=len(proteins),hypothetical=sum(g['product'].lower()=='hypothetical protein' for g in gene_rows));total+=len(proteins)
   if len(inventory)%100==0:print(len(inventory),'genomes',flush=True)
 keys=list(dict.fromkeys(k for r in inventory for k in r))
 with open(out/'genome-inventory.tsv','w') as f:
  w=csv.DictWriter(f,fieldnames=keys,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(inventory)
 (out/'input-manifest.json').write_text(json.dumps(inputs,indent=2)+'\n')
 receipt={'job':os.getenv('SLURM_JOB_ID'),'script_sha256':sha(__file__),'input_manifest_sha256':sha(manifest),'python':sys.version,'genomes':len(rows),'statuses':dict(Counter(x['status'] for x in inventory)),'proteins':total,'outputs':{p.name:sha(p) for p in out.iterdir() if p.is_file()},'scope':'Complete current-cohort export and exact annotation/genome identity check; no function validation or phenotype test.'}
 (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))
 if any(x['status']!='verified' for x in inventory):sys.exit(2)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--manifest',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.manifest,Path(a.out))
