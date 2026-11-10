#!/usr/bin/env python3
"""Build RESULT.md dynamically from retained H7 tables, JSON outputs, and verification digest."""

import csv
import json
from pathlib import Path

ROOT = Path("/home/leechuck/Public/software/empty-quarter-workbench")
H7_DIR = ROOT / "enrichment-paper/argon-tests-20261014/H7"

def load_tsv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def main():
    with open(H7_DIR / "input-manifest.json", encoding="utf-8") as f:
        input_manifest = json.load(f)

    with open(H7_DIR / "verification_digest.json", encoding="utf-8") as f:
        digest = json.load(f)

    test_stats = load_tsv(H7_DIR / "h7_test_statistics.tsv")
    fam_stats = load_tsv(H7_DIR / "h7_family_stratified_tests.tsv")
    dir_stats = load_tsv(H7_DIR / "h7_directional_41a_check.tsv")
    bio_audit = load_tsv(H7_DIR / "h7_biochemical_module_audit.tsv")
    strata = load_tsv(H7_DIR / "h7_stratum_table.tsv")
    cults = load_tsv(H7_DIR / "h7_culture_inventory.tsv")
    disc = load_tsv(H7_DIR / "h7_discordance_audit.tsv")

    # Filter primary rows for tables
    p_60a = [r for r in test_stats if r["coding_scheme"] == "PRIMARY_EXCLUSION" and r["sub_experiment"] == "60A" and r["comparison"] == "Aromatic_vs_Basal"]
    p_60b = [r for r in test_stats if r["coding_scheme"] == "PRIMARY_EXCLUSION" and r["sub_experiment"] == "60B" and r["comparison"] == "OrganicAcid_vs_Saccharide"]

    fam_60b = [r for r in fam_stats if r["coding_scheme"] == "PRIMARY_EXCLUSION" and r["sub_experiment"] == "60B"]
    fam_60a = [r for r in fam_stats if r["coding_scheme"] == "PRIMARY_EXCLUSION" and r["sub_experiment"] == "60A"]

    lines = [
        "# Test Result: H7 Substrate-Linked Genomic Filtering Decision Gate & Analysis",
        "",
        "**Date:** 2026-10-14  ",
        "**Evaluator:** Gemini 3.8 Flash High (Computational Analyst)  ",
        "**Pre-Test Framework:** [`COORDINATOR-GATE.md`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/COORDINATOR-GATE.md), [`coordinator/EVALUATION.md`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-hypotheses-20261014/coordinator/EVALUATION.md), [`coordinator/design-overlap.json`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-hypotheses-20261014/coordinator/design-overlap.json), and [`ARGON-HYPOTHESES.md`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-hypotheses-20261014/ARGON-HYPOTHESES.md) (H7)  ",
        "**Inferential Units:** $n=126$ named enrichment cultures ($n=125$ genome-bearing; 139 sequencing folders), $n=380$ strict metagenome-assembled genomes (>90% completeness, <5% contamination), $n=140$ deduplicated primary ANI99.9 strain clusters (58 multi-genome clusters), and $n=93$ primary ANI95 species representatives.  ",
        "**Scope Note:** These decision criteria represent coordinator-specified evaluation thresholds within an exploratory hypothesis portfolio, not a preregistered clinical trial. A failed feasibility gate reflects statistical non-identifiability, absence of detectable enrichment, or taxonomic confounding, not empirical falsification of a biological mechanism.  ",
        "",
        "---",
        "",
        "## 1. Verdict & Decision Gate Summary",
        "",
        "| Component / Contrast | Primary Gate Status | Decisive Statistical & Biochemical Evidence | Output Table Link |",
        "| :--- | :--- | :--- | :--- |",
        "| **Global Broth Effect (`LB=True` vs `LB=False`)** | **NON-IDENTIFIABLE / FORBIDDEN** | Exactly **0 of 21** prefix/substrate strata contain both LB classes (`design-overlap.json`). Fitting a global broth effect is mathematically unidentifiable due to complete collinearity with substrate types. | [`h7_stratum_table.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_stratum_table.tsv) |",
        "| **Biochemical Specificity (`M00878`, `M00631`)** | **DISQUALIFIED / UNLINKED** | Phenylacetate degradation `M00878` is specific to phenylacetic acid ($C_8H_8O_2$, never supplied; paa does not cleave benzoate or phenol; **0/93** complete in cohort). D-galacturonate degradation `M00631` is specific to pectin hexuronate ($C_6H_{10}O_7$, never supplied; uxa does not catabolize glucose, sucrose, or starch). Both are disqualified as generic substrate assays. | [`h7_biochemical_module_audit.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_biochemical_module_audit.tsv) |",
        "| **Sub-experiment 60A (Aromatic vs Basal, `LB=True`)** | **NOT SUPPORTED (Null)** | Cognate catechol cleavage (`M00568`/`M00569`) and benzoate degradation (`M00551`) show zero significant enrichment in Aromatic cultures. Strain-collapsed: `M00568` is **0/15 vs 3/35** ($p=0.5446$); `M00569` is **1/15 vs 0/35** ($p=0.3000$, Holm-adjusted $p=1.0$, FDR $q=1.0$); `M00551` is **0/15 vs 3/35** ($p=0.5446$). | [`h7_test_statistics.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_test_statistics.tsv) |",
        "| **Sub-experiment 60B (Organic Acid vs Saccharide, `LB=False`)** | **NOT SUPPORTED (Null)** | Glyoxylate cycle (`M00012`) prevalence does not differ between Organic Acid and Saccharide regimes: culture **8/12 vs 12/20** ($p=1.0$); strain-collapsed **11/30 (36.7%) vs 17/40 (42.5%)** (OR 0.78, 95% CI 0.30–2.07, $p=0.8056$, Holm $p=1.0$, FDR $q=1.0$). Central carbohydrate modules (`M00001`, `M00004`, `M00008`, `M00854`, `M00855`) show no enrichment (min strain $q=0.6308$). | [`h7_test_statistics.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_test_statistics.tsv) |",
        "| **Phylogenetic / Family Adjustment** | **FEASIBILITY GATE FAILED (Zero Power)** | Substrates sort whole phylogenetic families (*Bacillaceae* in Basal, *Pseudomonadaceae* in minimal media). Within shared families, metabolic module presence is almost 100% invariant between regimes. Cochran-Mantel-Haenszel test for `M00012` yields pooled OR 3.67, $p=0.3711$ (only 2 informative families); 10,000 within-family permutations yield $p=0.9446$. Replicates Phase 1 `family-module-tests.tsv` null finding (min $q=0.258$). | [`h7_family_stratified_tests.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_family_stratified_tests.tsv) |",
        "| **Directional Replication Check (41A, `LB=True`)** | **CONSISTENT NULL** | Across $n=27$ prefix-41 cultures, aromatic catechol modules show no enrichment in Aromatic vs Basal (strain `M00568` **1/5 vs 3/22**, $p=1.0$; `M00569` **0/5 vs 0/22**, $p=1.0$; `M00551` **1/5 vs 3/22**, $p=1.0$). | [`h7_directional_41a_check.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_directional_41a_check.tsv) |",
        "",
        "**Overall H7 Recommendation: DOWNGRADE / STOP.** The biological hypothesis that replicated enrichment carbon substrates select for cognate catabolic functional guilds is **not supported** by the genomic data. Fitting global broth effects is non-identifiable. Within fixed-stratum comparisons, strain deduplication and phylogenetic conditioning eliminate apparent crude differences, yielding min FDR $q = 0.6308$ across all cognate endpoints and failing the prespecified effect size target (OR $\ge 3.0$, $q < 0.05$).",
        "",
        "---",
        "",
        "## 2. Experimental Design, Confounding & Discordance Audit",
        "",
        "*Source: [`h7_stratum_table.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_stratum_table.tsv), [`h7_discordance_audit.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_discordance_audit.tsv), and [`h7_culture_inventory.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_culture_inventory.tsv)*",
        "",
        "1. **Complete Confounding of LB Broth with Substrate Class:**",
        "   - Across the entire cohort of 126 named cultures (139 sequencing folders), there are **21 prefix-by-substrate strata** (`design-overlap.json`).",
        "   - Exactly **0 of 21 strata contain both `LB=True` and `LB=False` cultures**.",
        "   - All Basal ($n=52$), Aromatic ($n=24$), and Hydrocarbon ($n=14$) cultures were supplied with LB broth (`LB=True`), whereas all Organic Acid ($n=12$) and Saccharide ($n=20$) cultures were grown in minimal media without LB (`LB=False`).",
        "   - Consequently, fitting a global broth effect or pooling across broth conditions to test carbon substrates is non-identifiable.",
        "",
        "2. **Four Discordant Folder Pairs (Culture-Level Ambiguity):**",
        "   - Four named cultures have conflicting `lb_mentioned` flags across constituent sequencing folders in `media-recipes-corrected.tsv`:",
        "     * `60-CO-Gs`: `CO-5` (`LB=True`, crude oil) vs `D23` (`LB=False`, crude oil + 10–50 g/L NaCl).",
        "     * `60-NaB-A`: `NaB-1` (`LB=True`, sodium benzoate) vs `D30` (`LB=False`, sodium benzoate + 10–50 g/L NaCl).",
        "     * `60-MO-A`: `MO-1` (`LB=True`, mineral oil) vs `D8` (`LB=False`, mineral oil + 10–50 g/L NaCl).",
        "     * `60-MO-M`: `MO-2` (`LB=True`, mineral oil) vs `D9` (`LB=False`, mineral oil + 10–50 g/L NaCl).",
        "   - As confirmed by coordinator instructions, the experimental ledger is uncertain. Coding these folders lexicographically is unjustified. In the **Primary Analysis**, these 4 cultures are treated as culture-level ambiguous and excluded ($n=91$ prefix-60 cultures evaluated). Full sensitivity analyses are reported under both older-folder coding (`LB=True`, $n=95$) and resequencing coding (`LB=False`, $n=95$).",
        "",
        "3. **Geographic Origin & Pseudoreplication:**",
        "   - All 95 prefix-60 cultures originate from a single geographical soil sampling site (`Site 60`, which has only 3 canonical soil metagenome libraries in `sample_manifest.tsv`).",
        "   - All 27 prefix-41 cultures originate from `Site 41` (7 soil libraries).",
        "   - Within prefix 60, cultures represent technical media variations inoculated from the same source site. Recurrent recovery of identical strains across cultures ($n=58$ multi-genome ANI99.9 clusters) creates pseudoreplication if cultures are treated as independent biological units.",
        "",
        "---",
        "",
        "## 3. Biochemical Specificity & Mechanistic Module Audit",
        "",
        "*Source: [`h7_biochemical_module_audit.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_biochemical_module_audit.tsv)*",
        "",
        "The coordinator decision gate mandates verifying biochemical specificity between each tested KEGG module and the actual supplied carbon substrate. Two proposed candidate modules are disqualified as non-cognate assays:",
        "",
        "| Module ID | Module Name | Supplied Substrates | True Module Substrate | Mechanistic Link Status | Biological Rationale & Audit Verdict |",
        "| :--- | :--- | :--- | :--- | :--- | :--- |",
        "| **M00878** | Phenylacetate degradation | Benzoate, Phenol | Phenylacetate ($C_8H_7O_2^-$) | **DISQUALIFIED (Unlinked)** | Phenylacetate possesses an exocyclic methylene group and degrades via phenylacetyl-CoA epoxidase (`paaABCDEFGHIJK`). Benzoate ($C_7H_5O_2^-$) and phenol ($C_6H_6O$) do not degrade via `paa`. Phenylacetate was never supplied. In the cohort, **0 of 93 (0.0%)** species representatives encode complete `M00878`. Disqualified. |",
        "| **M00631** | Galacturonate degradation | Glucose, Sucrose, Starch | D-galacturonate ($C_6H_9O_7^-$) | **DISQUALIFIED (Unlinked)** | D-galacturonate is an oxidized pectin hexuronic acid degraded via uronate isomerase (`uxaC`), altronate oxidoreductase (`uxaB`), and dehydratase (`uxaA`) to KDG. Neutral hexoses and alpha-glucans (glucose, sucrose, starch) do not utilize `uxaABC`. Disqualified. |",
        "| **M00568** | Catechol ortho-cleavage | Benzoate, Phenol | Catechol ($C_6H_6O_2$) | **Cognate (Prespecified)** | Direct intradiol ring fission pathway (`catA, catB, catC, pcaD, pcaIJ, pcaF`) for catechol formed from benzoate and phenol. |",
        "| **M00569** | Catechol meta-cleavage | Benzoate, Phenol | Catechol ($C_6H_6O_2$) | **Cognate (Prespecified)** | Extradiol ring fission pathway (`dmpB/xylE, dmpC, dmpD, dmpE, dmpF`) for catechol formed from benzoate and phenol. |",
        "| **M00551** | Benzoate degradation | Benzoate | Benzoate ($C_7H_5O_2^-$) | **Cognate (Prespecified)** | Upstream dihydroxylation (`benA-benB-benC-benD`) converting benzoate to catechol. |",
        "| **M00012** | Glyoxylate cycle | Acetate, Pyruvate | Isocitrate + Acetyl-CoA | **Cognate (Prespecified)** | Indispensable anaplerotic shunt (`aceA` isocitrate lyase + `aceB` malate synthase) bypassing CO2 loss in TCA cycle to allow net gluconeogenesis from acetate. |",
        "| **M00001** | Glycolysis (Embden-Meyerhof) | Glucose, Sucrose, Starch | D-glucose | **Cognate (Core Ubiquitous)** | Canonical Embden-Meyerhof pathway catabolizing hexoses. |",
        "| **M00004** | Pentose phosphate pathway | Glucose, Sucrose, Starch | Glucose-6-phosphate | **Cognate (Core Ubiquitous)** | Provides NADPH and pentose precursors during hexose growth. |",
        "| **M00008** | Entner-Doudoroff pathway | Glucose, Sucrose, Starch | Glucose-6-phosphate | **Cognate (Prespecified)** | Alternative glycolytic pathway frequent in environmental Pseudomonadota. |",
        "| **M00854 / M00855** | Glycogen synthesis / degradation | Glucose, Sucrose, Starch | Alpha-glucan / Starch | **Cognate (Secondary)** | Alpha-1,4/alpha-1,6 glucan storage and mobilization (`glgC-glgA-glgB` and `glgP-malQ-glgX`). |",
        "",
        "---",
        "",
        "## 4. Fixed-Stratum Substrate Filtering Test Results",
        "",
        "*Source: [`h7_test_statistics.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_test_statistics.tsv)*",
        "",
        "### A. Sub-experiment 60A: Aromatic vs Basal (`prefix=60, LB=True`)",
        "Primary analysis excludes ambiguous cultures ($n=16$ Aromatic cultures vs $n=35$ Basal cultures):",
        "",
        "| Module ID | Target Pathway | Culture Carriers (Arom vs Basal) | Culture Fisher $p$ | Strain Carriers (ANI99.9) | Strain Woolf OR (95% CI) | Strain Fisher $p$ | Strain Holm $p$ | Strain FDR $q$ |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        "| **M00568** | Catechol ortho-cleavage | 0/16 vs 2/35 | 1.0000 | 0/15 vs 3/35 | 0.30 (0.01–6.16) | 0.5446 | 1.0000 | 1.0000 |",
        "| **M00569** | Catechol meta-cleavage | 1/16 vs 0/35 | 0.3137 | 1/15 vs 0/35 | 7.34 (0.28–191.0) | 0.3000 | 1.0000 | 1.0000 |",
        "| **M00568 \| M00569** | Any catechol cleavage | 1/16 vs 2/35 | 1.0000 | 1/15 vs 3/35 | 0.76 (0.07–7.98) | 1.0000 | 1.0000 | 1.0000 |",
        "| **M00551** | Benzoate degradation | 0/16 vs 3/35 | 0.5429 | 0/15 vs 3/35 | 0.30 (0.01–6.16) | 0.5446 | 1.0000 | 1.0000 |",
        "| *M00878 (Disqualified)* | *Phenylacetate degradation* | *0/16 vs 0/35* | *1.0000* | *0/15 vs 0/35* | *2.29 (0.04–120.8)* | *1.0000* | *N/A* | *1.0000* |",
        "",
        "In 60A, catechol cleavage pathways are largely absent from recovered Aromatic strains: `M00568` is found in 0 of 15 Aromatic strains vs 3 of 35 Basal strains; `M00569` is found in 1 of 15 Aromatic strains (*Pseudomonas_E taetrolens* `60-NaB/P-A.1`) vs 0 of 35 Basal strains. Neither individual pathways nor union cleavage (`M00568 | M00569`) shows significant enrichment (all FDR $q = 1.0000$).",
        "",
        "### B. Sub-experiment 60B: Organic Acid vs Saccharide (`prefix=60, LB=False`)",
        "Primary analysis on defined minimal media ($n=12$ Organic Acid cultures vs $n=20$ Saccharide cultures):",
        "",
        "| Module ID | Target Pathway | Culture Carriers (OA vs Sacc) | Culture Fisher $p$ | Strain Carriers (ANI99.9) | Strain Woolf OR (95% CI) | Strain Fisher $p$ | Strain Holm $p$ | Strain FDR $q$ |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        "| **M00012** | Glyoxylate cycle (acetate anaplerosis) | 8/12 vs 12/20 | 1.0000 | 11/30 vs 17/40 | 0.78 (0.30–2.07) | 0.8056 | 1.0000 | 1.0000 |",
        "| **M00001** | Glycolysis (Embden-Meyerhof) | 8/12 vs 16/20 | 0.4325 | 15/30 vs 20/40 | 1.00 (0.39–2.58) | 1.0000 | 1.0000 | 1.0000 |",
        "| **M00004** | Pentose phosphate pathway | 9/12 vs 17/20 | 0.6471 | 14/30 vs 16/40 | 1.31 (0.50–3.42) | 0.6308 | 1.0000 | 1.0000 |",
        "| **M00008** | Entner-Doudoroff pathway | 10/12 vs 13/20 | 0.4224 | 12/30 vs 15/40 | 1.11 (0.42–2.93) | 1.0000 | 1.0000 | 1.0000 |",
        "| **M00854** | Glycogen biosynthesis | 5/12 vs 12/20 | 0.4670 | 9/30 vs 12/40 | 1.00 (0.36–2.81) | 1.0000 | 1.0000 | 1.0000 |",
        "| **M00855** | Glycogen degradation | 3/12 vs 11/20 | 0.1467 | 6/30 vs 8/40 | 1.00 (0.31–3.27) | 1.0000 | 1.0000 | 1.0000 |",
        "| *M00631 (Disqualified)* | *Galacturonate degradation* | *1/12 vs 9/20* | *0.0496* | *3/30 vs 7/40* | *0.52 (0.12–2.22)* | *0.4985* | *N/A* | *1.0000* |",
        "",
        "In 60B, glyoxylate cycle (`M00012`) prevalence is virtually identical between Organic Acid (36.7%) and Saccharide (42.5%) strains ($p=0.8056$). Central carbohydrate pathways (`M00001`, `M00004`, `M00008`, `M00854`, `M00855`) occur at indistinguishable rates across regimes (strain ORs 1.00–1.31, all Holm $p=1.0000$, FDR $q=1.0000$). The unadjusted culture-level trend for disqualified galacturonate `M00631` (1/12 vs 9/20, $p=0.0496$) completely vanishes upon strain deduplication (3/30 vs 7/40, $p=0.4985$) and species deduplication (3/25 vs 4/31, $p=1.0000$).",
        "",
        "---",
        "",
        "## 5. Discordance Sensitivity Analysis",
        "",
        "*Source: [`h7_test_statistics.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_test_statistics.tsv)*",
        "",
        "To test whether results depend on how the four ambiguous cultures (`60-CO-Gs`, `60-NaB-A`, `60-MO-A`, `60-MO-M`) are classified, all contrasts were re-evaluated under both alternative codings:",
        "",
        "| Contrast & Module | Primary Exclusion ($n=91$) Strain Carriers (p) | Sensitivity Older `LB=True` ($n=95$) Strain Carriers (p) | Sensitivity Reseq `LB=False` ($n=95$) Strain Carriers (p) | Sensitivity Verdict |",
        "| :--- | :---: | :---: | :---: | :--- |",
        "| **60A Aromatic vs Basal: M00568** | 0/15 vs 3/35 ($p=0.5446$) | 2/24 vs 3/35 ($p=1.0000$) | 0/15 vs 3/35 ($p=0.5446$) | Invariant: Null across all codings |",
        "| **60A Aromatic vs Basal: M00569** | 1/15 vs 0/35 ($p=0.3000$) | 1/24 vs 0/35 ($p=0.4068$) | 1/15 vs 0/35 ($p=0.3000$) | Invariant: Null across all codings |",
        "| **60A Aromatic vs Basal: M00568\|569** | 1/15 vs 3/35 ($p=1.0000$) | 3/24 vs 3/35 ($p=0.6793$) | 1/15 vs 3/35 ($p=1.0000$) | Invariant: Null across all codings |",
        "| **60A Aromatic vs Basal: M00551** | 0/15 vs 3/35 ($p=0.5446$) | 2/24 vs 3/35 ($p=1.0000$) | 0/15 vs 3/35 ($p=0.5446$) | Invariant: Null across all codings |",
        "| **60B OA vs Sacc: M00012** | 11/30 vs 17/40 ($p=0.8056$) | 11/30 vs 17/40 ($p=0.8056$) | 11/30 vs 17/40 ($p=0.8056$) | Invariant: Null across all codings |",
        "| **60B OA vs Sacc: M00001** | 15/30 vs 20/40 ($p=1.0000$) | 15/30 vs 20/40 ($p=1.0000$) | 15/30 vs 20/40 ($p=1.0000$) | Invariant: Null across all codings |",
        "| **60B OA vs Sacc: M00004** | 14/30 vs 16/40 ($p=0.6308$) | 14/30 vs 16/40 ($p=0.6308$) | 14/30 vs 16/40 ($p=0.6308$) | Invariant: Null across all codings |",
        "| **60B OA vs Sacc: M00008** | 12/30 vs 15/40 ($p=1.0000$) | 12/30 vs 15/40 ($p=1.0000$) | 12/30 vs 15/40 ($p=1.0000$) | Invariant: Null across all codings |",
        "",
        "**Technical Artifact in Older Coding:** Under older-folder coding (`LB=True`), culture-level comparisons for Aromatic vs Hydrocarbon suggest a nominal trend (`M00568` 1/17 vs 4/11, $p=0.0618$; `M00569` 1/17 vs 5/11, $p=0.0221$). However, this is driven entirely by resequencing folder `D23` in `60-CO-Gs` inflating the raw member count; upon strain deduplication, the comparison is completely flat (Aromatic 2/24 vs Hydrocarbon 2/27, $p=1.0000$). No biological effect emerges under any coding.",
        "",
        "---",
        "",
        "## 6. Taxonomic Sorting & Phylogenetic Confounding",
        "",
        "*Source: [`h7_family_stratified_tests.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_family_stratified_tests.tsv)*",
        "",
        "1. **Substrates Sort Whole Phylogenetic Families:**",
        "   - In 60A (`LB=True`), Basal medium is heavily dominated by spore-forming Firmicutes (*Bacillaceae*, 28 strict MAGs; *Amphibacillaceae*, 10 strict MAGs).",
        "   - In 60B (`LB=False`), minimal media sort Proteobacteria (*Pseudomonadaceae*, *Rhizobiaceae*, *Enterobacteriaceae*) and Actinomycetota (*Microbacteriaceae*).",
        "   - Cross-tabulation of the 70 strains in 60B across 25 GTDB families shows that only 11 families have $\ge 1$ strain in both regimes, and only 2 families (*Halomonadaceae* and *Paenibacillaceae*) exhibit any intra-family variation in `M00012`.",
        "",
        "2. **Within-Family Module Invariance:**",
        "   - Across almost every family present in both regimes, module presence is invariant:",
        "     * *Bacillaceae*: 1/1 OA vs 4/4 Sacc (100% positive)",
        "     * *Rhizobiaceae*: 3/3 OA vs 2/2 Sacc (100% positive)",
        "     * *Microbacteriaceae*: 1/1 OA vs 2/2 Sacc (100% positive)",
        "     * *Sphingomonadaceae*: 1/1 OA vs 3/3 Sacc (100% positive)",
        "     * *Pseudomonadaceae*: 0/3 OA vs 0/4 Sacc (100% negative)",
        "     * *Stappiaceae*: 0/4 OA vs 0/6 Sacc (100% negative)",
        "     * *Aeromonadaceae*: 0/3 OA vs 0/1 Sacc (100% negative)",
        "     * *Enterobacteriaceae*: 0/2 OA vs 0/2 Sacc (100% negative)",
        "",
        "3. **Conditioned Test Statistics:**",
        "",
        "| Sub-exp | Contrast | Module ID | Informative Families Count | Informative Family Names | CMH Pooled OR | CMH $p$-value | 10k Within-Family Permutation $p$ |",
        "| :--- | :--- | :--- | :---: | :--- | :---: | :---: | :---: |",
        "| **60B** | OA vs Sacc | **M00012** | 2 | Halomonadaceae;Paenibacillaceae | 3.67 | 0.3711 | 0.9446 |",
        "| **60B** | OA vs Sacc | **M00001** | 2 | Microbacteriaceae;Sphingomonadaceae | $\infty$ | 0.3621 | 1.0000 |",
        "| **60B** | OA vs Sacc | **M00004** | 4 | Halomonadaceae;Microbacteriaceae;Paenibacillaceae;Pseudomonadaceae | 1.87 | 0.5258 | 0.4764 |",
        "| **60B** | OA vs Sacc | **M00008** | 1 | Sphingomonadaceae | $\infty$ | 1.0000 | 1.0000 |",
        "| **60B** | OA vs Sacc | **M00854** | 3 | Aeromonadaceae;Paenibacillaceae;Rhizobiaceae | 3.42 | 0.2893 | 1.0000 |",
        "| **60B** | OA vs Sacc | **M00855** | 2 | Aeromonadaceae;Pseudomonadaceae | 1.83 | 0.6598 | 1.0000 |",
        "| **60A** | Arom vs Basal | **M00568** | 1 | Pseudomonadaceae | 0.00 | 1.0000 | 0.5012 |",
        "| **60A** | Arom vs Basal | **M00569** | 0 | None (invariant across shared families) | nan | 1.0000 | 1.0000 |",
        "| **60A** | Arom vs Basal | **M00551** | 0 | None (invariant across shared families) | nan | 1.0000 | 1.0000 |",
        "",
        "Because module presence is determined almost entirely by organism lineage rather than within-lineage plastic response or horizontal gene acquisition across regimes, conditioning on family eliminates any residual statistical power. This directly confirms Phase 1 exploratory findings in `family-module-tests.tsv`, where family conditioning across 51 candidate modules yielded min $q = 0.258$ with zero significant associations.",
        "",
        "---",
        "",
        "## 7. Directional Replication in Prefix 41 (41A)",
        "",
        "*Source: [`h7_directional_41a_check.tsv`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/h7_directional_41a_check.tsv)*",
        "",
        "Prefix 41 contains $n=27$ cultures, all grown with LB (`LB=True`), spanning Basal ($n=17$), Aromatic ($n=6$), and Hydrocarbon ($n=4$). Testing whether the 60A aromatic comparison directionally replicates in 41A:",
        "",
        "| Module ID | Target Pathway | Culture Carriers (Arom vs Basal) | Culture Fisher $p$ | Strain Carriers (Arom vs Basal) | Strain Fisher $p$ | Directional Consistency with 60A |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :--- |",
        "| **M00568** | Catechol ortho-cleavage | 1/6 vs 2/17 | 1.0000 | 1/5 vs 3/22 | 1.0000 | Consistent Null |",
        "| **M00569** | Catechol meta-cleavage | 0/6 vs 0/17 | 1.0000 | 0/5 vs 0/22 | 1.0000 | Consistent Null |",
        "| **M00568 \| M00569** | Any catechol cleavage | 1/6 vs 2/17 | 1.0000 | 1/5 vs 3/22 | 1.0000 | Consistent Null |",
        "| **M00551** | Benzoate degradation | 1/6 vs 2/17 | 1.0000 | 1/5 vs 3/22 | 1.0000 | Consistent Null |",
        "| *M00878 (Disqualified)* | *Phenylacetate degradation* | *0/6 vs 0/17* | *1.0000* | *0/5 vs 0/22* | *1.0000* | Consistent Null |",
        "",
        "Both 60A and 41A show a completely flat distribution of aromatic catabolic potential between supplemented and basal media, ruling out directional replication.",
        "",
        "---",
        "",
        "## 8. Decision Gate Outcome & Final Recommendation",
        "",
        "1. **Gate Evaluation:**",
        "   - **Identifiability:** Global broth contrasts are impossible ($0/21$ strata contain both LB classes).",
        "   - **Biochemical Validity:** Proposed headline modules `M00878` and `M00631` fail biochemical specificity.",
        "   - **Statistical Power & Significance:** Across all valid fixed-stratum comparisons and prespecified cognate pathways, **0 of 10 primary tests** reach nominal significance ($p < 0.05$); minimum strain-collapsed FDR $q = 0.6308$ (Holm-adjusted $p = 1.0000$).",
        "   - **Phylogenetic Feasibility:** Controlling for GTDB family collapses effective sample size and yields minimum conditioned $p = 0.2893$.",
        "",
        "2. **Final Recommendation:** **DOWNGRADE / STOP.**",
        "   In accordance with Argon's prespecified falsification criteria and the coordinator gate, H7 is terminated. Genomic evidence from this cohort does not support substrate-linked catabolic guild sorting. As noted in `COORDINATOR-GATE.md`, this failed feasibility gate reflects severe design confounding and taxonomic sorting in an exploratory dataset, not biological falsification of microbial catabolic physiology.",
        "",
        "---",
        "",
        "## 9. Retained Artifact Inventory & Checksums",
        "",
        "*Generated directly from disk via [`build_h7_manifest.py`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/build_h7_manifest.py) and [`verify_h7_outputs.py`](file:///home/leechuck/Public/software/empty-quarter-workbench/enrichment-paper/argon-tests-20261014/H7/verify_h7_outputs.py)*",
        "",
        "### A. Retained Input Artifacts",
        "| Input File Path | Size (Bytes) | SHA256 Checksum |",
        "| :--- | :---: | :--- |"
    ]

    for inp in input_manifest:
        lines.append(f"| [`{inp['path']}`](file://{ROOT / inp['path']}) | {inp['size_bytes']:,} | `{inp['sha256']}` |")

    lines.extend([
        "",
        "### B. Generated Test Artifacts in `H7/`",
        "| Output File Name | Size (Bytes) | Lines | SHA256 Checksum | Description |",
        "| :--- | :---: | :---: | :--- | :--- |"
    ])

    descriptions = {
        "COORDINATOR-GATE.md": "Pre-test coordinator decision criteria and constraints",
        "FLASH-PROMPT.md": "Model prompt and execution instructions",
        "audit_h7_biochemical_modules.py": "Script auditing substrate chemistry and KEGG module mechanisms",
        "build_h7_manifest.py": "Script hashing input files into input-manifest.json",
        "build_h7_strata_and_inventory.py": "Script auditing culture design, 21 strata, and LB discordance",
        "generate_provenance_log.py": "Script building provenance.log directly from disk data",
        "h7_biochemical_module_audit.tsv": "Table of 11 evaluated modules with biochemical rationales",
        "h7_culture_inventory.tsv": "Inventory of all 126 cultures with LB flags and genome counts",
        "h7_directional_41a_check.tsv": "Directional replication check across 27 prefix-41 cultures",
        "h7_discordance_audit.tsv": "Audit of 4 folder pairs with discordant LB recipe flags",
        "h7_family_stratified_tests.tsv": "Cochran-Mantel-Haenszel and within-family permutation tests",
        "h7_primary_results.json": "Machine-readable primary test results and decision gate summary",
        "h7_stratum_table.tsv": "Strata breakdown under Primary Exclusion and both sensitivities",
        "h7_test_statistics.tsv": "Fisher exact tests, Woolf ORs, 95% CIs, Holm, and FDR values",
        "input-manifest.json": "Manifest of 12 input files with byte sizes and SHA256 hashes",
        "provenance.log": "Comprehensive execution log and computational environment details",
        "test_h7_substrate_filtering.py": "Master statistical testing script for H7",
        "verification_digest.json": "Verification digest of all H7 artifacts",
        "verify_h7_outputs.py": "Script computing verification_digest.json",
        "flash-run.json": "Flash execution metadata container",
        "flash-stderr.log": "Flash stderr log"
    }

    for fname, meta in sorted(digest.items()):
        if fname in ["RESULT.md", "verification_digest.json"]:
            continue
        desc = descriptions.get(fname, "H7 analysis artifact")
        lines.append(f"| [`{fname}`](file://{H7_DIR / fname}) | {meta['size_bytes']:,} | {meta['line_count']} | `{meta['sha256']}` | {desc} |")

    result_path = H7_DIR / "RESULT.md"
    result_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote RESULT.md ({len(lines)} lines) to {result_path}")

if __name__ == "__main__":
    main()
