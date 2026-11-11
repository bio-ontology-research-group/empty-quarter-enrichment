#!/usr/bin/env python3
import os
from pathlib import Path
import csv,json,hashlib,sys,collections,shutil
p=Path(sys.argv[1]);u=p/'analysis/uniform-metabolism-v1';o=p/'analysis/case-evidence-v1';o.mkdir(exist_ok=True);(o/'sources').mkdir(exist_ok=True)
cases={'C-27.9':[('contig_261',123374,145652),('contig_224',1990455,2011429)],'D16_ont.3':[('contig_401',1182961,1207295),('contig_401',783992,805467),('contig_401',3746705,3768273)],'NaB-G.1':[('contig_5278',3155590,3180035)],'P-G.22':[('contig_1219',1151414,1174484)]}
root=Path(os.path.expandvars('${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/annotation/enrichment'));manifest=[];neighbours=[];contigstats=[];seqrecords=[];taxstats=[]
def fasta(path):
 name=None;seq=[]
 for l in path.open():
  if l.startswith('>'):
   if name is not None:yield name,''.join(seq)
   name=l[1:].split()[0];seq=[]
  else:seq.append(l.strip())
 if name is not None:yield name,''.join(seq)
for g,regions in cases.items():
 sources=[root/'bakta'/g/(g+'.tsv'),root/'eggnog'/g/(g+'.emapper.annotations'),root/'bakta'/g/(g+'.faa')]
 for src in sources:
  dst=o/'sources'/src.name;shutil.copy2(src,dst);manifest.append(dict(source=str(src),copy=str(dst),sha256=hashlib.sha256(dst.read_bytes()).hexdigest()))
 raw=(o/'sources'/(g+'.tsv')).read_text().splitlines();header=next(l for l in raw if l.startswith('#Sequence Id')).lstrip('#').split('\t');br=list(csv.DictReader((l for l in raw if not l.startswith('#')),fieldnames=header,delimiter='\t'))
 raw=(o/'sources'/(g+'.emapper.annotations')).read_text().splitlines();header=next(l for l in raw if l.startswith('#query')).lstrip('#').split('\t');er={r['query']:r for r in csv.DictReader((l for l in raw if not l.startswith('#')),fieldnames=header,delimiter='\t')}
 for r in br:
  if r['Type']!='cds':continue
  c=r['Sequence Id'];start=int(r['Start']);end=int(r['Stop']);ee=er.get(r['Locus Tag'],{})
  if any(c==cc and start<=b and end>=a for cc,a,b in regions):
   neighbours.append(dict(genome=g,contig=c,start=start,end=end,strand=r['Strand'],locus_tag=r['Locus Tag'],gene=r['Gene'],bakta_product=r['Product'],bakta_dbxrefs=r['DbXrefs'],eggnog_description=ee.get('Description',''),eggnog_KOs=ee.get('KEGG_ko',''),eggnog_seed=ee.get('seed_ortholog',''),eggnog_taxonomic_level=ee.get('max_annot_lvl','')))
 for c,seq in fasta(u/'genomes'/(g+'.fna')):
  contigstats.append(dict(genome=g,contig=c,bases=len(seq),gc_percent=100*(seq.upper().count('G')+seq.upper().count('C'))/len(seq),sha256=hashlib.sha256(seq.encode()).hexdigest()))
  for cc,a,b in regions:
   if c==cc:seqrecords.append((g+'|'+c+'|'+str(a)+'-'+str(min(b,len(seq))),seq[a-1:b]))
  levels=collections.Counter(er.get(r['Locus Tag'],{}).get('max_annot_lvl','unassigned') for r in br if r['Sequence Id']==c and r['Type']=='cds')
  for level,n in sorted(levels.items()):taxstats.append(dict(genome=g,contig=c,eggnog_max_annot_lvl=level,proteins=n))
 selected=[l for l in (u/'proteins'/(g+'.faa')).read_text().splitlines() if l.startswith('>')]
 # Preserve complete selected-genome proteomes for sequence and boundary checks.
 shutil.copy2(u/'proteins'/(g+'.faa'),o/(g+'.prodigal.faa'))
for name,rows in [('neighbour-annotations.tsv',neighbours),('contig-statistics.tsv',contigstats),('contig-eggnog-taxonomic-levels.tsv',taxstats)]:
 with (o/name).open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
with (o/'case-regions.fna').open('w') as f:
 for name,seq in seqrecords:f.write('>'+name+'\n'+seq+'\n')
(o/'source-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');(o/'regions.json').write_text(json.dumps(cases,indent=2)+'\n');print('Cases',len(cases),'neighbour annotations',len(neighbours),'sequence regions',len(seqrecords))
