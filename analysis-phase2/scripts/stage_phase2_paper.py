#!/usr/bin/env python3
from pathlib import Path
import shutil,csv,hashlib,sys
p=Path(sys.argv[1]);paper=Path(sys.argv[2]);o=paper/'analysis-phase2';o.mkdir(exist_ok=True)
for d in ['reference-selection-v1','module-definitions-v1','metabolism-summary-v1','gtdb-reference-quality-v1','case-evidence-v1','within-lineage-v1']:
 shutil.copytree(p/'analysis'/d,o/d,dirs_exist_ok=True)
shutil.copytree(p/'scripts',o/'scripts',dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__'))
for n in ['DESIGN.md','FOLLOWUP-DESIGN.md','PREINTERPRETATION-NOTES.md']:shutil.copy2(p/'analysis'/n,o/n)
(o/'provenance').mkdir(exist_ok=True)
for n in ['enrichment-input-identity.json','compute-status.md','environment-gtdbtk.txt','environment-instrain.txt','environment-gapseq-env.txt']:shutil.copy2(p/'provenance'/n,o/'provenance'/n)
shutil.copy2(p/'analysis/uniform-metabolism-v1/receipt.json',o/'provenance/uniform-metabolism-receipt.json')
(o/'README.md').write_text('''# Comparative metabolism analysis

The full enrichment catalog remains in analysis-20261013. This phase uniformly annotates 93 strict ANI95 representatives and 131 downloaded public references, comparing all 26 species-unassigned representatives. DESIGN.md and FOLLOWUP-DESIGN.md distinguish the initial screen and outcome-motivated follow-ups.

Tables S17–S22 are indexed in ../table-index.tsv. The complete module matrix, gene-level scores, coordinate joins, all reference panels, both quality sources and threshold sensitivities are retained. The within-lineage directory contains gene evidence, module concordance, protein identity summaries and exact Kdp-region sequences. A complete KO set describes annotation coverage; coding arrangements require gene-level inspection. The D16 lineage has two conserved KdpA fragments and unresolved transport activity.

Code is in scripts/. Bulk pinned genomes, proteins, HMM models and raw domain outputs are preserved on IBEX at /ibex/scratch/projects/c2014/rob/enrichment-review-loop-20261013/phase2/analysis/uniform-metabolism-v1/. Reference genome and GTDB metadata archives are in sibling public-references-v1 and gtdb-reference-quality-v1 directories. Selection trees and taxonomy have independent verified copies under phase2/provenance/selection-inputs/. All 93 enrichment genome copies match their earlier frozen-input hashes. Software environments are in provenance/.

Scripts take phase-root arguments. uniform_metabolism.py and within_lineage_followup.py additionally take the earlier analysis root as their second argument. Derivation order: fetch_module_definitions.py, select_phylogenetic_references.py, reference download, uniform_metabolism.py, reference_metadata.py, fetch_gtdb_quality.py, summarize_metabolism.py, compare_metabolism.py, local_module_context.py, inspect_comparison_candidates.py; then extract_case_evidence.py, within_lineage_followup.py, summarize_within_lineage.py and audit_within_lineage_identity.py. plot_comparative_loci.py regenerates the figure. Batch scripts and job receipts remain in the full workbench phase directory. Public deposition and complete historical raw-read-to-assembly reproduction remain open.
''')
index=paper/'table-index.tsv';rows=list(csv.DictReader(index.open(),delimiter='\t'));mapping={'S17':('metabolism-summary-v1/reference-panels.tsv','focal genome/reference accession'),'S18':('metabolism-summary-v1/module-matrix.tsv','genome/module/threshold'),'S19':('metabolism-summary-v1/gene-profile-evidence.tsv','protein/profile hit'),'S20':('metabolism-summary-v1/focal-reference-comparisons.tsv','focal/module/panel/threshold'),'S21':('case-evidence-v1/neighbour-annotations.tsv','selected locus/neighboring Bakta CDS'),'S22':('within-lineage-v1/lineage-concordance.tsv','recovered genome in two focal ANI95 groups')};rows=[r for r in rows if r['table'] not in mapping]
for table,(path,unit) in mapping.items():rows.append(dict(table=table,path='analysis-phase2/'+path,unit=unit,sha256=hashlib.sha256((o/path).read_bytes()).hexdigest()))
with index.open('w') as f:w=csv.DictWriter(f,fieldnames=['table','path','unit','sha256'],delimiter='\t');w.writeheader();w.writerows(rows)
print('Staged phase2 tables/code;',len(rows),'indexed table files')
