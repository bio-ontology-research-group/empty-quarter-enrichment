#!/usr/bin/env python3
import json,csv,sys
from pathlib import Path
p=Path(sys.argv[1]); rows=[]
for line in (p/'analysis/reference-selection-v1/metadata.jsonl').read_text().splitlines():
 r=json.loads(line);a=r.get('assembly_info',{});b=a.get('biosample',{});q=r.get('checkm_info',{});s=r.get('assembly_stats',{});attrs={v['name']:v['value'] for v in b.get('attributes',[])}
 rows.append(dict(accession=r['accession'],current_accession=r.get('current_accession',''),organism=r.get('organism',{}).get('organism_name',''),assembly_level=a.get('assembly_level',''),biosample=b.get('accession',''),isolation_source=b.get('isolation_source',attrs.get('isolation_source','')),sample_type=attrs.get('sample_type',''),environment_package=b.get('package',''),completeness=q.get('completeness',''),contamination=q.get('contamination',''),checkm_version=q.get('checkm_version',''),qc_pass_reported=(q.get('completeness',0)>90 and q.get('contamination',100)<5),contigs=s.get('number_of_contigs',''),bases=s.get('total_sequence_length',''),contig_n50=s.get('contig_n50',''),attributes_json=json.dumps(attrs,sort_keys=True)))
with (p/'analysis/reference-selection-v1/reference-metadata.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print(len(rows),'references;',sum(r['completeness']!='' for r in rows),'reported CheckM;',sum(r['qc_pass_reported'] for r in rows),'pass >90/<5 reported QC')
