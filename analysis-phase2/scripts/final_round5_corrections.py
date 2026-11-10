#!/usr/bin/env python3
from pathlib import Path
import csv,re,sys,json,hashlib
paper=Path(sys.argv[1]);phase=Path(sys.argv[2]);f=paper/'supplementary.tex';s=f.read_text();rows=list(csv.DictReader((paper/'table-index.tsv').open(),delimiter='\t'))
def esc(t):
 for a,b in [('&',r'\&'),('%',r'\%'),('_',r'\_'),('#',r'\#')]:t=t.replace(a,b)
 return t
start=s.index('\\begin{longtable}',s.index('\\section{Table files and units}'));end=s.index('\\end{longtable}',start)+len('\\end{longtable}')
table=r'''\begin{longtable}{@{}p{0.9cm}p{8.5cm}p{5.4cm}@{}}
\toprule
Table & File & Unit \\
\midrule
\endhead
'''
for r in rows:table+=esc(r['table'])+' & \\path{'+r['path']+'} & '+esc(r['unit'])+r' \\'+'\n'
table+=r'\bottomrule'+'\n'+r'\end{longtable}'
s=s[:start]+table+s[end:];s=s.replace('Paths below are relative to \\path{analysis-20261013/} unless explicitly marked as historical.','Paths below are relative to the manuscript directory. The machine-readable \\path{table-index.tsv} supplies the SHA-256 hash for every listed file.')
f.write_text(s)
f=paper/'main-body.tex';s=f.read_text();needle='The near-complete C-29 match demonstrates that fragmented assembly representation can preserve the same gene-bearing sequence.';s=s.replace(needle,'C-29.8 retained 98.98\\% of the secondary-replicon query despite its reported 95.42\\% aligned fraction to C-27.9 in the skani comparison. The direct nucleotide matches locate this sequence in three contigs within the bin.');s=s.replace('These reads support the stored junction sequence in one ONT library. The exact ancestral indel and protein production remain unresolved.','These reads support the stored junction sequence in one ONT library. Direct HiFi reads were unexamined; the exact ancestral indel and protein production remain unresolved.');f.write_text(s)
ids=re.findall(r'^(S\d+b?) &',table,re.M);assert ids==[r['table'] for r in rows]
for r in rows:assert hashlib.sha256((paper/r['path']).read_bytes()).hexdigest()==r['sha256'],r['path']
(phase/'provenance/final-table-index-check.json').write_text(json.dumps(dict(tables=len(rows),latex_ids_match_tsv=True,all_file_hashes_match=True,ids=ids),indent=2)+'\n');print('All',len(rows),'table identifiers, paths and hashes agree')
