#!/usr/bin/env python3
"""Validate genome/annotation identity and export all ONT/HiFi Bakta and eggNOG data."""
import csv,gzip,json,os,sys,hashlib
from pathlib import Path
from collections import Counter
from export_current_cohort import fasta,sha
ROOT=Path(os.path.expandvars('${IBEX_SCRATCH}/EmptyQuarter_Data'))
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=False)
rows=[];inputs=[];counts=Counter()
fields=['mag_id','sample_id','platform','contig','start','end','strand','locus','gene','product','dbxrefs','protein_length','protein_sha256','ko','eggnog_description','eggnog_og','eggnog_pfam']
with gzip.open(str(OUT/'genes.tsv.gz'),'wt') as gf,open(OUT/'proteins.faa','w') as pf,open(OUT/'genomes.txt','w') as lf:
 w=csv.DictWriter(gf,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
 paths=sorted((ROOT/'processed/sequencing-results/enrichment').glob('*/[op]*/assembly/mags/*/*.fa'))
 assert len(paths)==1036,(len(paths),'expected1036')
 seen=set()
 for p in paths:
  gid=p.stem;assert gid not in seen;seen.add(gid)
  sample=p.parts[-6];platform=p.parts[-5];a=ROOT/'cultures/annotation/enrichment/bakta'/gid;e=ROOT/'cultures/annotation/enrichment/eggnog'/gid/(gid+'.emapper.annotations')
  files={'genome':p,'bakta_fna':a/(gid+'.fna'),'bakta_faa':a/(gid+'.faa'),'bakta_tsv':a/(gid+'.tsv'),'bakta_log':a/(gid+'.log'),'eggnog':e,'qc':p.parent/'qc/checkm.tsv','taxonomy':p.parent/'qc/gtdbtk.tsv'}
  for role,f in files.items():inputs.append(dict(mag_id=gid,role=role,path=str(f),resolved=str(f.resolve()),bytes=f.stat().st_size,sha256=sha(f)))
  dna=fasta(p);bdna=fasta(files['bakta_fna']);assert dna==bdna,('DNA mismatch',gid)
  seqs={k:v.rstrip('*') for k,v in fasta(files['bakta_faa']).items()}
  erows={};headers=[]
  with open(e) as ef:
   for line in ef:
    if line.startswith('#query'):headers=line[1:].rstrip('\n').split('\t')
    elif not line.startswith('#') and line.strip():
     er=dict(zip(headers,line.rstrip('\n').split('\t')));assert er['query'] not in erows;erows[er['query']]=er
  assert set(erows)<=set(seqs),('eggnog ID mismatch',gid)
  qc=list(csv.DictReader(open(files['qc']),delimiter='\t'));tax=list(csv.DictReader(open(files['taxonomy']),delimiter='\t'))
  assert len(qc)==1 and qc[0]['Name']==gid
  assert len(tax)==1 and tax[0]['user_genome']==gid
  r=dict(mag_id=gid,sample_id=sample,platform=platform,fasta_path=str(p),completeness=qc[0]['Completeness'],contamination=qc[0]['Contamination'],classification=tax[0]['classification'],genome_bp=sum(map(len,dna.values())),contigs=len(dna),proteins=len(seqs))
  used=set();hyp=0
  with open(files['bakta_tsv']) as f:
   for line in f:
    if line.startswith('#') or not line.strip():continue
    z=line.rstrip('\n').split('\t')
    if z[1] not in ('cds','sorf'):continue
    c,typ,start,end,strand,locus,gene,product,dbxrefs=z
    assert locus in seqs and locus not in used,(gid,locus,typ)
    start,end=int(start),int(end);assert c in dna and 1<=start<=end<=len(dna[c]),('geometry',gid,locus)
    used.add(locus);seq=seqs[locus];er=erows.get(locus,{})
    g=dict(mag_id=gid,sample_id=sample,platform=platform,contig=c,start=start,end=end,strand=strand,locus=locus,gene=gene,product=product,dbxrefs=dbxrefs,protein_length=len(seq),protein_sha256=hashlib.sha256(seq.encode()).hexdigest(),ko=er.get('KEGG_ko',''),eggnog_description=er.get('Description',''),eggnog_og=er.get('eggNOG_OGs',''),eggnog_pfam=er.get('PFAMs',''))
    w.writerow(g);pf.write('>'+gid+'|'+locus+'\n'+seq+'\n');counts['proteins']+=1;hyp+=product=='hypothetical protein'
  assert used==set(seqs),('FAA unmatched',gid,len(set(seqs)-used))
  r['hypothetical']=hyp;rows.append(r);lf.write(str(p)+'\n');counts[platform]+=1
  if len(rows)%100==0:print(len(rows),dict(counts),flush=True)
with open(OUT/'genome-inventory.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
(OUT/'input-manifest.json').write_text(json.dumps(inputs,indent=2)+'\n')
(OUT/'receipt.json').write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),script_sha256=sha(__file__),helper_sha256=sha(Path(__file__).parent/'export_current_cohort.py'),counts=counts,outputs={p.name:sha(p) for p in OUT.iterdir() if p.is_file()}),indent=2)+'\n')
