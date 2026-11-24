#!/usr/bin/env python3
"""Check the enrichment genome records against the Rub' al-Khali Pangenome Reference.

RAK-PR is the reference record for the cultures, sequencing runs, assemblies, quality
tiers and species clusters analysed in the enrichment study. The genomes analysed here
are the RAK-PR assemblies themselves. This script confirms, for every one of the 1,036
exported genomes in Suppl. Table S38c, that its record agrees with the RAK-PR deposit
tables in rakpr/ (genomes.tsv and genomes_failed_qc.tsv).
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
def tsv(p): return list(csv.DictReader(open(ROOT / p), delimiter='\t'))

xw = tsv('analysis-phase2/argon-tests-v1/rakpr-genome-accession-and-cluster-crosswalk.tsv')
cat = {r['genome_id']: r for r in tsv('rakpr/genomes.tsv')}
failed = {r['genome_id'] for r in tsv('rakpr/genomes_failed_qc.tsv')}

in_cat = below = strict = clusters = 0
for r in xw:
    q = cat.get(r['rakpr_catalogue_genome_id'])
    if r['in_rakpr_catalogue_520'] == 'True':
        assert q is not None and q['cultivation_track'] == 'selective enrichment', r['enrichment_genome_id']
        assert q['quality_tier'] == r['rakpr_quality_tier'], r['enrichment_genome_id']
        assert q['ena_run_accession'] == r['ena_run_accession'], r['enrichment_genome_id']
        assert q['ena_assembly_accession'] == r['ena_genome_assembly_accession'], r['enrichment_genome_id']
        assert q['drep_species_cluster'] == r['rakpr_drep171_cluster_id'], r['enrichment_genome_id']
        assert (q['is_representative'] == 'true') == (r['is_rakpr_drep171_representative'] == 'True'), r['enrichment_genome_id']
        clusters += 1
        in_cat += 1
        strict += r['in_strict_380'] == 'True'
    else:
        assert q is None and r['enrichment_genome_id'] in failed, r['enrichment_genome_id']
        assert r['in_strict_380'] == 'False', r['enrichment_genome_id']
        below += 1
n_enrichment = sum(r['cultivation_track'] == 'selective enrichment' for r in cat.values())
assert (len(xw), in_cat, below, strict, n_enrichment, clusters) == (1036, 520, 516, 380, 520, 520)
print(f"RAK-PR concordance: {len(xw)} exported genomes; {in_cat} in the RAK-PR catalogue with matching tier, "
      f"run and assembly accession (all {clusters} with matching species cluster and representative flag); {below} listed "
      f"by RAK-PR below its quality threshold; all {strict} strict-screen genomes are RAK-PR catalogue genomes.")
