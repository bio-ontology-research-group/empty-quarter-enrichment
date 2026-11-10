#!/usr/bin/env python3
"""Exploratory annotation inventory. Markers are nominations, not validated phenotypes."""
import csv,gzip,json,re,hashlib,os,sys
from pathlib import Path
from collections import Counter,defaultdict
root=Path(sys.argv[1]);out=root/'annotation-exploration-v1';out.mkdir(exist_ok=False)
modules={'kdp':['kdpA','kdpB','kdpC','kdpD','kdpE','kdpF'],'ktr':['ktrA','ktrB','ktrC','ktrD'],'trk':['trkA','trkH','trkG'],'kup':['kup'],'ectoine':['ectA','ectB','ectC','ectD'],'betaine_synthesis':['betA','betB'],'betaine_transport':['betT','betS','opuA','opuAA','opuAB','opuAC','opuBA','opuBB','opuBC','opuBD','opuCA','opuCB','opuCC','opuCD','opuD','proP','proV','proW','proX'],'trehalose':['otsA','otsB','treS','treY','treZ','treA','treB','treC','treF'],'glycine_betaine_demethylation':['gbcA','gbcB','dgcA','dgcB','soxA','soxB','soxD','soxG'],'pyrimidine':['rutA','rutB','rutC','rutD','rutE','rutF','rutG','rutR'],'oxidative':['katA','katB','katE','katG','sodA','sodB','sodC','ahpC','ahpF','osmC','ohrA','ohrR']}
gene_to_module={g:m for m,gs in modules.items() for g in gs}
meta={r['mag_id']:r for r in csv.DictReader(open(root/'current-cohort-v1/genome-inventory.tsv'),delimiter='\t')}
counts=defaultdict(Counter);genesymbols=Counter();products=Counter();anchors=[];contexts=[]
def finish(rows):
 if not rows:return
 gid=rows[0]['mag_id'];bycontig=defaultdict(list)
 for r in rows:bycontig[r['contig']].append(r)
 for contig,rr in bycontig.items():
  rr.sort(key=lambda r:(int(r['start']),int(r['end']),r['locus']))
  for i,r in enumerate(rr):
   gene=re.sub(r'_\d+$','',r['gene'])
   genesymbols[gene]+=1;products[r['product']]+=1
   if gene not in gene_to_module:continue
   module=gene_to_module[gene];counts[gid][gene]+=1
   a=dict(r);a['module']=module;a['normalized_gene']=gene;anchors.append(a)
   for j in range(max(0,i-5),min(len(rr),i+6)):
    if i==j:continue
    x=rr[j];gap=max(int(r['start']),int(x['start']))-min(int(r['end']),int(x['end']))-1
    if gap>2000:continue
    contexts.append({'mag_id':gid,'sample_id':r['sample_id'],'contig':contig,'anchor':r['locus'],'anchor_gene':gene,'module':module,'neighbor':x['locus'],'neighbor_gene':x['gene'],'neighbor_product':x['product'],'neighbor_length':x['protein_length'],'cds_offset':j-i,'boundary_gap':gap,'same_strand':x['strand']==r['strand'],'neighbor_sha256':x['protein_sha256']})
with gzip.open(root/'current-cohort-v1/genes.tsv.gz','rt') as f:
 buf=[];last=None
 for r in csv.DictReader(f,delimiter='\t'):
  if last is not None and r['mag_id']!=last:finish(buf);buf=[]
  buf.append(r);last=r['mag_id']
 finish(buf)
def write(name,rows):
 if not rows:raise ValueError('empty '+name)
 with open(out/name,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
write('marker-genes.tsv',anchors);write('marker-neighborhoods.tsv',contexts)
gs=sorted(gene_to_module)
profiles=[]
for gid,m in meta.items():
 r={'mag_id':gid,'sample_id':m['sample_id'],'completeness':m['completeness'],'contamination':m['contamination'],'classification':m['classification']}
 r.update({g:counts[gid][g] for g in gs});profiles.append(r)
write('genome-marker-counts.tsv',profiles)
write('gene-symbol-counts.tsv',[{'gene':k,'count':v} for k,v in genesymbols.most_common()])
write('product-counts.tsv',[{'product':k,'count':v} for k,v in products.most_common()])
(out/'rules.json').write_text(json.dumps({'modules':modules,'neighborhood':'up to5CDS each side on same contig AND boundary gap<=2000bp; strand reported, not assumed transcription','limits':'Exact gene-symbol nomination only. Counts and missing markers need independent sequence/profile validation. No complete pathway, phenotype, adaptation or new function inferred. All943 genomes retained; lineage/QC filters applied in later analyses.'},indent=2)+'\n')
(out/'receipt.json').write_text(json.dumps({'job':os.getenv('SLURM_JOB_ID'),'genomes':len(meta),'marker_genes':len(anchors),'neighbor_pairs':len(contexts),'input_sha256':hashlib.sha256((root/'current-cohort-v1/genes.tsv.gz').read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},indent=2)+'\n')
print('genomes',len(meta),'marker genes',len(anchors),'neighbor pairs',len(contexts))
