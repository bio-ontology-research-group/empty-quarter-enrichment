#!/usr/bin/env python3
"""Audit biochemical specificity and mechanistic links between supplied substrates and proposed KEGG modules."""

import os
import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])))
H7_DIR = ROOT / "enrichment-paper/argon-tests-20261014/H7"
P2 = ROOT / "enrichment-paper/review-loop-20261013/phase2/analysis"

def load_tsv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

MODULE_AUDIT_SPEC = [
    {
        "module": "M00568",
        "name": "Catechol ortho-cleavage, catechol => 3-oxoadipate",
        "sub_experiment": "60A (and 41A)",
        "target_regime": "Aromatic",
        "supplied_substrates": "Sodium benzoate, Phenol",
        "module_substrate": "Catechol (1,2-dihydroxybenzene, C6H6O2)",
        "mechanistic_link_status": "Cognate (Downstream ring cleavage)",
        "key_enzymes_and_kos": "catA (K03381), catB (K01856), catC (K03464), pcaD (K01607), pcaIJ (K01031/K01032), pcaF (K01055)",
        "biochemical_rationale": "Direct downstream ring fission pathway for catechol produced by mono- or dioxygenation of supplied benzoate and phenol.",
        "eval_category": "Prespecified Cognate Test"
    },
    {
        "module": "M00569",
        "name": "Catechol meta-cleavage, catechol => acetyl-CoA / pyruvate",
        "sub_experiment": "60A (and 41A)",
        "target_regime": "Aromatic",
        "supplied_substrates": "Sodium benzoate, Phenol",
        "module_substrate": "Catechol (1,2-dihydroxybenzene, C6H6O2)",
        "mechanistic_link_status": "Cognate (Alternative downstream cleavage)",
        "key_enzymes_and_kos": "dmpB/xylE (K00446), dmpC/xylG (K07104), dmpD/xylF (K00155), dmpE/xylJ (K01666), dmpF/xylQ (K02554)",
        "biochemical_rationale": "Alternative extradiol ring cleavage pathway for catechol, common in environmental Pseudomonas strains growing on aromatic rings.",
        "eval_category": "Prespecified Cognate Test"
    },
    {
        "module": "M00551",
        "name": "Benzoate degradation, benzoate => catechol",
        "sub_experiment": "60A (and 41A)",
        "target_regime": "Aromatic",
        "supplied_substrates": "Sodium benzoate",
        "module_substrate": "Benzoate (benzenecarboxylate, C7H5O2-)",
        "mechanistic_link_status": "Cognate (Upstream aromatic activation)",
        "key_enzymes_and_kos": "benA-benB-benC (K05549-K05551), benD (K05784)",
        "biochemical_rationale": "Upstream dihydroxylation of benzoate to cis-1,2-dihydroxycyclohexa-3,5-diene-1-carboxylate and dehydrogenation to catechol.",
        "eval_category": "Prespecified Cognate Test"
    },
    {
        "module": "M00878",
        "name": "Phenylacetate degradation, phenylacetate => acetyl-CoA/succinyl-CoA",
        "sub_experiment": "60A (and 41A)",
        "target_regime": "Aromatic",
        "supplied_substrates": "Sodium benzoate, Phenol",
        "module_substrate": "Phenylacetate (2-phenylacetate, C8H7O2-)",
        "mechanistic_link_status": "UNLINKED / DISQUALIFIED",
        "key_enzymes_and_kos": "paaK (K01912), paaABCDE (K02610-K02613, K02615), paaG (K02617), paaZ (K02618), paaJ (K02614)",
        "biochemical_rationale": "DISQUALIFIED: Phenylacetate was never supplied in any culture. Benzoate (C7) and phenol (C6) do not degrade through the phenylacetyl-CoA epoxidase (paa) pathway. M00878 is chemically specific to phenylacetic acid and does not assay benzoate or phenol catabolism.",
        "eval_category": "Disqualified Non-Cognate Assay"
    },
    {
        "module": "M00012",
        "name": "Glyoxylate cycle, isocitrate => malate + succinate",
        "sub_experiment": "60B",
        "target_regime": "Organic_Acid",
        "supplied_substrates": "Sodium acetate, Sodium pyruvate",
        "module_substrate": "Isocitrate + Acetyl-CoA",
        "mechanistic_link_status": "Cognate (Indispensable anaplerosis on acetate)",
        "key_enzymes_and_kos": "aceA (K01637, isocitrate lyase), aceB/glcB (K01638, malate synthase)",
        "biochemical_rationale": "Essential anaplerotic bypass required for net carbon assimilation and gluconeogenesis when growing on acetate as sole carbon source, preventing carbon loss as CO2 in TCA cycle.",
        "eval_category": "Prespecified Cognate Test"
    },
    {
        "module": "M00001",
        "name": "Glycolysis (Embden-Meyerhof pathway), glucose => pyruvate",
        "sub_experiment": "60B",
        "target_regime": "Saccharide",
        "supplied_substrates": "D-glucose, Sucrose, Soluble starch",
        "module_substrate": "D-glucose (C6H12O6)",
        "mechanistic_link_status": "Cognate (Central carbohydrate catabolism)",
        "key_enzymes_and_kos": "glk (K00844), pgi (K01810), pfkA (K00850), fbaA (K01623), tpiA (K01803), gapA (K00134), pgk (K00927), gpmA (K01834), eno (K01689), pyk (K00873)",
        "biochemical_rationale": "Canonical core pathway for catabolizing hexoses derived directly from glucose, hydrolyzed sucrose (invertase), or hydrolyzed starch (amylase).",
        "eval_category": "Prespecified Cognate Test (Ubiquitous Core)"
    },
    {
        "module": "M00004",
        "name": "Pentose phosphate pathway, non-oxidative and oxidative",
        "sub_experiment": "60B",
        "target_regime": "Saccharide",
        "supplied_substrates": "D-glucose, Sucrose, Soluble starch",
        "module_substrate": "Glucose-6-phosphate",
        "mechanistic_link_status": "Cognate (Central carbohydrate catabolism)",
        "key_enzymes_and_kos": "zwf (K00036), pgl (K01057), gnd (K00033), rpiA (K01807), rpe (K01783), tktA (K00615), talA (K00616)",
        "biochemical_rationale": "Provides NADPH and pentose precursors during hexose growth; alternative route for glucose catabolism.",
        "eval_category": "Prespecified Cognate Test (Ubiquitous Core)"
    },
    {
        "module": "M00008",
        "name": "Entner-Doudoroff pathway, glucose-6P => pyruvate + G3P",
        "sub_experiment": "60B",
        "target_regime": "Saccharide",
        "supplied_substrates": "D-glucose, Sucrose, Soluble starch",
        "module_substrate": "Glucose-6-phosphate",
        "mechanistic_link_status": "Cognate (Alternative hexose catabolism)",
        "key_enzymes_and_kos": "zwf (K00036), pgl (K01057), edd (K01690), eda (K01625)",
        "biochemical_rationale": "Alternative glycolytic pathway widely used by aerobic environmental Pseudomonadota for glucose utilization.",
        "eval_category": "Prespecified Cognate Test"
    },
    {
        "module": "M00854",
        "name": "Glycogen biosynthesis, glucose-1P => glycogen/starch",
        "sub_experiment": "60B",
        "target_regime": "Saccharide",
        "supplied_substrates": "D-glucose, Sucrose, Soluble starch",
        "module_substrate": "Glucose-1-phosphate",
        "mechanistic_link_status": "Cognate (Alpha-glucan storage)",
        "key_enzymes_and_kos": "glgC (K00975), glgA (K00700), glgB (K00703)",
        "biochemical_rationale": "Alpha-1,4/alpha-1,6 glucan storage synthesis pathway, physiologically active under carbon excess (saccharide culture).",
        "eval_category": "Secondary Glucan Pathway"
    },
    {
        "module": "M00855",
        "name": "Glycogen degradation, glycogen => glucose-6P",
        "sub_experiment": "60B",
        "target_regime": "Saccharide",
        "supplied_substrates": "D-glucose, Sucrose, Soluble starch",
        "module_substrate": "Glycogen / Alpha-glucan",
        "mechanistic_link_status": "Cognate (Alpha-glucan mobilization)",
        "key_enzymes_and_kos": "glgP (K00688), malQ (K00705), glgX (K02438), pgm (K01835)",
        "biochemical_rationale": "Mobilization of intracellular or extracellular alpha-glucans, directly relevant to starch utilization.",
        "eval_category": "Secondary Glucan Pathway"
    },
    {
        "module": "M00631",
        "name": "Galacturonate degradation, galacturonate => pyruvate + G3P",
        "sub_experiment": "60B",
        "target_regime": "Saccharide",
        "supplied_substrates": "D-glucose, Sucrose, Soluble starch",
        "module_substrate": "D-galacturonate (hexuronic acid, C6H10O7)",
        "mechanistic_link_status": "UNLINKED / DISQUALIFIED",
        "key_enzymes_and_kos": "uxaC (K01812), uxaB (K00067), uxaA (K01710), kdgK (K00874), kdaF/eda (K01625)",
        "biochemical_rationale": "DISQUALIFIED: D-galacturonate was never supplied in any culture. The supplied substrates are neutral hexoses/polysaccharides (glucose, sucrose, starch). Hexuronate degradation (uxaABC) is specific to pectin breakdown products and does not metabolize glucose, sucrose, or starch.",
        "eval_category": "Disqualified Non-Cognate Assay"
    }
]

def main():
    print("Loading module matrix...")
    mod_rows = load_tsv(P2 / "metabolism-summary-v1/module-matrix.tsv")
    
    # Calculate prevalence across 93 strict species reps at th=1.0 and th=0.8
    mod_stats = {}
    for r in mod_rows:
        if r["origin"] == "enrichment":
            th = r["threshold_ratio"]
            m = r["module"]
            comp = (r["complete_upper"] == "True")
            if (m, th) not in mod_stats:
                mod_stats[(m, th)] = {"complete": 0, "total": 0}
            mod_stats[(m, th)]["total"] += 1
            if comp:
                mod_stats[(m, th)]["complete"] += 1

    out_rows = []
    for spec in MODULE_AUDIT_SPEC:
        m = spec["module"]
        th10 = mod_stats.get((m, "1.0"), {"complete": 0, "total": 93})
        th08 = mod_stats.get((m, "0.8"), {"complete": 0, "total": 93})
        
        c10 = th10["complete"]
        t10 = th10["total"]
        c08 = th08["complete"]
        t08 = th08["total"]

        out_rows.append({
            "module_id": m,
            "module_name": spec["name"],
            "sub_experiment": spec["sub_experiment"],
            "target_regime": spec["target_regime"],
            "supplied_substrates": spec["supplied_substrates"],
            "module_substrate": spec["module_substrate"],
            "mechanistic_link_status": spec["mechanistic_link_status"],
            "eval_category": spec["eval_category"],
            "cohort_prevalence_th_1.0": f"{c10}/{t10} ({c10/t10:.1%})",
            "cohort_prevalence_th_0.8": f"{c08}/{t08} ({c08/t08:.1%})",
            "key_enzymes_and_kos": spec["key_enzymes_and_kos"],
            "biochemical_rationale": spec["biochemical_rationale"]
        })

    out_path = H7_DIR / "h7_biochemical_module_audit.tsv"
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    print(f"Wrote biochemical module audit ({len(out_rows)} modules) to {out_path}")

if __name__ == "__main__":
    main()
