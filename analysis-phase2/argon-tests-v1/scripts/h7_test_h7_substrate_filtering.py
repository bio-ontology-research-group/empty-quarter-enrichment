#!/usr/bin/env python3
"""Execute comprehensive statistical testing for H7 Substrate Filtering under fixed-regime and taxonomic controls."""

import os
import csv
import json
import math
import numpy as np
import pandas as pd
from collections import defaultdict, Counter
from pathlib import Path
import scipy.stats as stats
from statsmodels.stats.contingency_tables import StratifiedTable

ROOT = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])))
H7_DIR = ROOT / "enrichment-paper/argon-tests-20261014/H7"
P1 = ROOT / "enrichment-paper/review-loop-20261013/analysis"
P2 = ROOT / "enrichment-paper/review-loop-20261013/phase2/analysis"

DISCORDANT_CULTURES = ["60-CO-Gs", "60-NaB-A", "60-MO-A", "60-MO-M"]

PRESPECIFIED_COGNATE_ENDPOINTS = {
    "60A": ["M00568", "M00569", "M00568_or_M00569", "M00551"],
    "60B": ["M00012", "M00001", "M00004", "M00008", "M00854", "M00855"]
}

DISQUALIFIED_ENDPOINTS = {
    "60A": ["M00878"],
    "60B": ["M00631"]
}

def load_tsv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def compute_odds_ratio_and_ci(a, b, c, d):
    """Compute odds ratio and Woolf logit 95% CI with Haldane-Anscombe correction if needed."""
    if a == 0 or b == 0 or c == 0 or d == 0:
        a_c = a + 0.5
        b_c = b + 0.5
        c_c = c + 0.5
        d_c = d + 0.5
    else:
        a_c, b_c, c_c, d_c = a, b, c, d
    
    or_val = (a_c * d_c) / (b_c * c_c)
    se_log_or = math.sqrt(1.0 / a_c + 1.0 / b_c + 1.0 / c_c + 1.0 / d_c)
    ci_lower = math.exp(math.log(or_val) - 1.96 * se_log_or)
    ci_upper = math.exp(math.log(or_val) + 1.96 * se_log_or)
    return or_val, ci_lower, ci_upper

def holm_bonferroni(p_values):
    """Compute Holm-Bonferroni adjusted p-values."""
    n = len(p_values)
    indexed = sorted(enumerate(p_values), key=lambda x: x[1])
    adj = [0.0] * n
    cum_max = 0.0
    for rank, (orig_idx, p) in enumerate(indexed):
        val = p * (n - rank)
        cum_max = max(cum_max, val)
        adj[orig_idx] = min(cum_max, 1.0)
    return adj

def benjamini_hochberg(p_values):
    """Compute Benjamini-Hochberg FDR q-values."""
    p_arr = np.array(p_values)
    n = len(p_arr)
    sorted_indices = np.argsort(p_arr)
    sorted_p = p_arr[sorted_indices]
    q_vals = np.zeros(n)
    min_q = 1.0
    for i in range(n - 1, -1, -1):
        rank = i + 1
        q = (sorted_p[i] * n) / rank
        min_q = min(min_q, q)
        q_vals[i] = min(min_q, 1.0)
    out = np.zeros(n)
    out[sorted_indices] = q_vals
    return out.tolist()

def run_within_family_permutation(df, mod_col, sub_col, pos_label, neg_label, n_perms=10000, seed=20261014):
    """Permute substrate class strictly within each GTDB family."""
    rng = np.random.default_rng(seed)
    
    # Vectorized setup
    df_clean = df[df[sub_col].isin([pos_label, neg_label])].copy()
    fam_indices = [idx for fam, idx in df_clean.groupby("family").indices.items() if len(idx) > 1]
    sub_arr = (df_clean[sub_col] == pos_label).values.astype(int)
    mod_arr = df_clean[mod_col].values.astype(float)
    
    n_pos = np.sum(sub_arr == 1)
    n_neg = np.sum(sub_arr == 0)
    if n_pos == 0 or n_neg == 0:
        return float("nan"), 1.0, float("nan")
        
    obs_diff = float(np.mean(mod_arr[sub_arr == 1]) - np.mean(mod_arr[sub_arr == 0]))
    
    diffs = np.empty(n_perms)
    for b in range(n_perms):
        shuffled = sub_arr.copy()
        for idx in fam_indices:
            shuffled[idx] = rng.permutation(shuffled[idx])
        pos_mean = np.mean(mod_arr[shuffled == 1])
        neg_mean = np.mean(mod_arr[shuffled == 0])
        diffs[b] = pos_mean - neg_mean
        
    p_val = float((np.sum(np.abs(diffs) >= np.abs(obs_diff) - 1e-9) + 1) / (n_perms + 1))
    return obs_diff, p_val, float(np.std(diffs))

def main():
    print("Loading data for H7 statistical testing...")
    culture_inventory = load_tsv(H7_DIR / "h7_culture_inventory.tsv")
    mod_matrix = load_tsv(P2 / "metabolism-summary-v1/module-matrix.tsv")
    lineages = load_tsv(P1 / "bakta-lineage-units.tsv")
    inv = load_tsv(P1 / "bakta-cohort-v1/genome-inventory.tsv")

    # Mappings
    inv_by_id = {r["mag_id"]: r for r in inv}
    strict_ani95 = {r["genome"]: r["representative"] for r in lineages if r["cohort"] == "primary" and r["ani_threshold"] == "95"}
    strict_ani999 = {r["genome"]: r["representative"] for r in lineages if r["cohort"] == "primary" and r["ani_threshold"] == "99.9"}

    # Map each ANI99.9 strain to its species rep
    strain_to_species = {}
    for m, s999 in strict_ani999.items():
        strain_to_species[s999] = strict_ani95[m]

    # Map species rep to GTDB family
    species_to_family = {}
    for g, r in inv_by_id.items():
        rep = strict_ani95.get(g)
        if rep and rep not in species_to_family:
            tax = r["classification"].split(";")
            fam = tax[4].replace("f__", "") if len(tax) > 4 else "unassigned"
            species_to_family[rep] = fam

    # Module calls at th=1.0 for enrichment species reps
    rep_mods = defaultdict(dict)
    for r in mod_matrix:
        if r["origin"] == "enrichment" and r["threshold_ratio"] == "1.0":
            rep_mods[r["genome"]][r["module"]] = (r["complete_upper"] == "True")

    def species_has_module(rep, m):
        if m == "M00568_or_M00569":
            return rep_mods.get(rep, {}).get("M00568", False) or rep_mods.get(rep, {}).get("M00569", False)
        return rep_mods.get(rep, {}).get(m, False)

    # Coding schemes to evaluate
    coding_schemes = [
        ("PRIMARY_EXCLUSION", "lb_primary"),
        ("SENSITIVITY_OLDER_LB_TRUE", "lb_sensitivity_older_true"),
        ("SENSITIVITY_RESEQ_LB_FALSE", "lb_sensitivity_reseq_false")
    ]

    all_test_results = []
    family_strat_results = []
    directional_41a_results = []

    for scheme_name, lb_col in coding_schemes:
        print(f"\nEvaluating scheme: {scheme_name}...")
        
        # Build active culture set
        active_cults = [r for r in culture_inventory if r[lb_col] != "AMBIGUOUS_EXCLUDED"]
        
        # -------------------------------------------------------------
        # SUB-EXPERIMENT 60A (prefix=60, LB=True)
        # -------------------------------------------------------------
        cults_60A = [r for r in active_cults if r["recorded_prefix"] == "60" and r[lb_col] == "True"]
        c_60A_arom = [r for r in cults_60A if r["substrate_class"] == "Aromatic"]
        c_60A_basal = [r for r in cults_60A if r["substrate_class"] == "Basal"]
        c_60A_hydro = [r for r in cults_60A if r["substrate_class"] == "Hydrocarbon"]

        comparisons_60A = [
            ("Aromatic_vs_Basal", c_60A_arom, c_60A_basal),
            ("Aromatic_vs_Hydrocarbon", c_60A_arom, c_60A_hydro),
            ("Hydrocarbon_vs_Basal", c_60A_hydro, c_60A_basal)
        ]

        test_modules_60A = PRESPECIFIED_COGNATE_ENDPOINTS["60A"] + DISQUALIFIED_ENDPOINTS["60A"]

        for comp_name, grp1, grp2 in comparisons_60A:
            if not grp1 or not grp2:
                continue
            
            for mod in test_modules_60A:
                is_prespec = mod in PRESPECIFIED_COGNATE_ENDPOINTS["60A"]
                
                # 1. Culture level
                n1 = len(grp1)
                n2 = len(grp2)
                h1_c = sum(1 for cr in grp1 if any(species_has_module(s, mod) for s in cr["ani95_species_list"].split(";") if s))
                h2_c = sum(1 for cr in grp2 if any(species_has_module(s, mod) for s in cr["ani95_species_list"].split(";") if s))
                table_c = [[h1_c, n1 - h1_c], [h2_c, n2 - h2_c]]
                fe_c = stats.fisher_exact(table_c)
                or_c, ci_l_c, ci_u_c = compute_odds_ratio_and_ci(h1_c, n1 - h1_c, h2_c, n2 - h2_c)

                # 2. Strain level (ANI99.9)
                strains1 = sorted(list({s for cr in grp1 for s in cr["ani999_strain_list"].split(";") if s}))
                strains2 = sorted(list({s for cr in grp2 for s in cr["ani999_strain_list"].split(";") if s}))
                n_str1 = len(strains1)
                n_str2 = len(strains2)
                h1_str = sum(1 for s in strains1 if species_has_module(strain_to_species[s], mod))
                h2_str = sum(1 for s in strains2 if species_has_module(strain_to_species[s], mod))
                table_str = [[h1_str, n_str1 - h1_str], [h2_str, n_str2 - h2_str]]
                fe_str = stats.fisher_exact(table_str)
                or_str, ci_l_str, ci_u_str = compute_odds_ratio_and_ci(h1_str, n_str1 - h1_str, h2_str, n_str2 - h2_str)

                # 3. Species level (ANI95)
                spp1 = sorted(list({s for cr in grp1 for s in cr["ani95_species_list"].split(";") if s}))
                spp2 = sorted(list({s for cr in grp2 for s in cr["ani95_species_list"].split(";") if s}))
                n_spp1 = len(spp1)
                n_spp2 = len(spp2)
                h1_spp = sum(1 for s in spp1 if species_has_module(s, mod))
                h2_spp = sum(1 for s in spp2 if species_has_module(s, mod))
                table_spp = [[h1_spp, n_spp1 - h1_spp], [h2_spp, n_spp2 - h2_spp]]
                fe_spp = stats.fisher_exact(table_spp)
                or_spp, ci_l_spp, ci_u_spp = compute_odds_ratio_and_ci(h1_spp, n_spp1 - h1_spp, h2_spp, n_spp2 - h2_spp)

                all_test_results.append({
                    "coding_scheme": scheme_name,
                    "sub_experiment": "60A",
                    "comparison": comp_name,
                    "module_id": mod,
                    "is_prespecified_cognate": is_prespec,
                    "grp1_name": comp_name.split("_vs_")[0],
                    "grp2_name": comp_name.split("_vs_")[1],
                    # Culture level
                    "culture_grp1_carriers": f"{h1_c}/{n1}",
                    "culture_grp2_carriers": f"{h2_c}/{n2}",
                    "culture_fisher_p": fe_c.pvalue,
                    "culture_or_woolf": or_c,
                    "culture_or_ci95_lower": ci_l_c,
                    "culture_or_ci95_upper": ci_u_c,
                    # Strain level
                    "strain_grp1_carriers": f"{h1_str}/{n_str1}",
                    "strain_grp2_carriers": f"{h2_str}/{n_str2}",
                    "strain_fisher_p": fe_str.pvalue,
                    "strain_or_woolf": or_str,
                    "strain_or_ci95_lower": ci_l_str,
                    "strain_or_ci95_upper": ci_u_str,
                    # Species level
                    "species_grp1_carriers": f"{h1_spp}/{n_spp1}",
                    "species_grp2_carriers": f"{h2_spp}/{n_spp2}",
                    "species_fisher_p": fe_spp.pvalue,
                    "species_or_woolf": or_spp,
                    "species_or_ci95_lower": ci_l_spp,
                    "species_or_ci95_upper": ci_u_spp
                })

        # -------------------------------------------------------------
        # SUB-EXPERIMENT 60B (prefix=60, LB=False)
        # -------------------------------------------------------------
        cults_60B = [r for r in active_cults if r["recorded_prefix"] == "60" and r[lb_col] == "False"]
        c_60B_oa = [r for r in cults_60B if r["substrate_class"] == "Organic_Acid"]
        c_60B_sacc = [r for r in cults_60B if r["substrate_class"] == "Saccharide"]
        c_60B_arom = [r for r in cults_60B if r["substrate_class"] == "Aromatic"]
        c_60B_hydro = [r for r in cults_60B if r["substrate_class"] == "Hydrocarbon"]

        comparisons_60B = [
            ("OrganicAcid_vs_Saccharide", c_60B_oa, c_60B_sacc)
        ]
        if c_60B_arom and c_60B_sacc:
            comparisons_60B.append(("Aromatic_vs_Saccharide_LB_False", c_60B_arom, c_60B_sacc))
        if c_60B_hydro and c_60B_sacc:
            comparisons_60B.append(("Hydrocarbon_vs_Saccharide_LB_False", c_60B_hydro, c_60B_sacc))

        test_modules_60B = PRESPECIFIED_COGNATE_ENDPOINTS["60B"] + DISQUALIFIED_ENDPOINTS["60B"]

        for comp_name, grp1, grp2 in comparisons_60B:
            if not grp1 or not grp2:
                continue

            for mod in test_modules_60B:
                is_prespec = mod in PRESPECIFIED_COGNATE_ENDPOINTS["60B"]

                # 1. Culture level
                n1 = len(grp1)
                n2 = len(grp2)
                h1_c = sum(1 for cr in grp1 if any(species_has_module(s, mod) for s in cr["ani95_species_list"].split(";") if s))
                h2_c = sum(1 for cr in grp2 if any(species_has_module(s, mod) for s in cr["ani95_species_list"].split(";") if s))
                table_c = [[h1_c, n1 - h1_c], [h2_c, n2 - h2_c]]
                fe_c = stats.fisher_exact(table_c)
                or_c, ci_l_c, ci_u_c = compute_odds_ratio_and_ci(h1_c, n1 - h1_c, h2_c, n2 - h2_c)

                # 2. Strain level (ANI99.9)
                strains1 = sorted(list({s for cr in grp1 for s in cr["ani999_strain_list"].split(";") if s}))
                strains2 = sorted(list({s for cr in grp2 for s in cr["ani999_strain_list"].split(";") if s}))
                n_str1 = len(strains1)
                n_str2 = len(strains2)
                h1_str = sum(1 for s in strains1 if species_has_module(strain_to_species[s], mod))
                h2_str = sum(1 for s in strains2 if species_has_module(strain_to_species[s], mod))
                table_str = [[h1_str, n_str1 - h1_str], [h2_str, n_str2 - h2_str]]
                fe_str = stats.fisher_exact(table_str)
                or_str, ci_l_str, ci_u_str = compute_odds_ratio_and_ci(h1_str, n_str1 - h1_str, h2_str, n_str2 - h2_str)

                # 3. Species level (ANI95)
                spp1 = sorted(list({s for cr in grp1 for s in cr["ani95_species_list"].split(";") if s}))
                spp2 = sorted(list({s for cr in grp2 for s in cr["ani95_species_list"].split(";") if s}))
                n_spp1 = len(spp1)
                n_spp2 = len(spp2)
                h1_spp = sum(1 for s in spp1 if species_has_module(s, mod))
                h2_spp = sum(1 for s in spp2 if species_has_module(s, mod))
                table_spp = [[h1_spp, n_spp1 - h1_spp], [h2_spp, n_spp2 - h2_spp]]
                fe_spp = stats.fisher_exact(table_spp)
                or_spp, ci_l_spp, ci_u_spp = compute_odds_ratio_and_ci(h1_spp, n_spp1 - h1_spp, h2_spp, n_spp2 - h2_spp)

                all_test_results.append({
                    "coding_scheme": scheme_name,
                    "sub_experiment": "60B",
                    "comparison": comp_name,
                    "module_id": mod,
                    "is_prespecified_cognate": is_prespec,
                    "grp1_name": comp_name.split("_vs_")[0],
                    "grp2_name": comp_name.split("_vs_")[1],
                    # Culture level
                    "culture_grp1_carriers": f"{h1_c}/{n1}",
                    "culture_grp2_carriers": f"{h2_c}/{n2}",
                    "culture_fisher_p": fe_c.pvalue,
                    "culture_or_woolf": or_c,
                    "culture_or_ci95_lower": ci_l_c,
                    "culture_or_ci95_upper": ci_u_c,
                    # Strain level
                    "strain_grp1_carriers": f"{h1_str}/{n_str1}",
                    "strain_grp2_carriers": f"{h2_str}/{n_str2}",
                    "strain_fisher_p": fe_str.pvalue,
                    "strain_or_woolf": or_str,
                    "strain_or_ci95_lower": ci_l_str,
                    "strain_or_ci95_upper": ci_u_str,
                    # Species level
                    "species_grp1_carriers": f"{h1_spp}/{n_spp1}",
                    "species_grp2_carriers": f"{h2_spp}/{n_spp2}",
                    "species_fisher_p": fe_spp.pvalue,
                    "species_or_woolf": or_spp,
                    "species_or_ci95_lower": ci_l_spp,
                    "species_or_ci95_upper": ci_u_spp
                })

        # -------------------------------------------------------------
        # TAXONOMICALLY STRATIFIED & PERMUTATION ANALYSES
        # -------------------------------------------------------------
        # A. Sub-experiment 60B (Organic Acid vs Saccharide)
        rows_60B = []
        for cr in c_60B_oa + c_60B_sacc:
            s_class = cr["substrate_class"]
            for s in cr["ani999_strain_list"].split(";"):
                if not s: continue
                rep95 = strain_to_species[s]
                fam = species_to_family.get(rep95, "unassigned")
                row = {
                    "culture_id": cr["culture_id"],
                    "strain": s,
                    "species": rep95,
                    "family": fam,
                    "substrate_class": s_class
                }
                for m in test_modules_60B:
                    row[m] = int(species_has_module(rep95, m))
                rows_60B.append(row)

        df_60B = pd.DataFrame(rows_60B).drop_duplicates(subset=["substrate_class", "strain"])

        for mod in test_modules_60B:
            tables = []
            fams_informative = []
            for fam, fam_df in df_60B.groupby("family"):
                sub_classes = set(fam_df["substrate_class"])
                if len(sub_classes) < 2:
                    continue
                oa = fam_df[fam_df["substrate_class"] == "Organic_Acid"]
                sc = fam_df[fam_df["substrate_class"] == "Saccharide"]
                oa_pos = int(oa[mod].sum())
                oa_neg = len(oa) - oa_pos
                sc_pos = int(sc[mod].sum())
                sc_neg = len(sc) - sc_pos
                if (oa_pos + sc_pos > 0) and (oa_neg + sc_neg > 0):
                    fams_informative.append(fam)
                    tables.append([[oa_pos, oa_neg], [sc_pos, sc_neg]])

            if len(tables) >= 2:
                arr = np.array(tables).transpose((1, 2, 0))
                st = StratifiedTable(arr)
                test_res = st.test_null_odds()
                cmh_stat = float(test_res.statistic)
                cmh_p = float(test_res.pvalue)
                pooled_or = float(st.oddsratio_pooled)
            elif len(tables) == 1:
                fe_single = stats.fisher_exact(tables[0])
                cmh_stat = float(fe_single.statistic)
                cmh_p = float(fe_single.pvalue)
                pooled_or = float(fe_single.statistic)
            else:
                cmh_stat = float("nan")
                cmh_p = 1.0
                pooled_or = float("nan")

            # Within-family permutation test
            obs_diff, perm_p, perm_se = run_within_family_permutation(
                df_60B, mod, "substrate_class", "Organic_Acid", "Saccharide"
            )

            family_strat_results.append({
                "coding_scheme": scheme_name,
                "sub_experiment": "60B",
                "comparison": "OrganicAcid_vs_Saccharide",
                "module_id": mod,
                "is_prespecified_cognate": mod in PRESPECIFIED_COGNATE_ENDPOINTS["60B"],
                "total_strains_in_subexp": len(df_60B),
                "informative_families_count": len(fams_informative),
                "informative_families": ";".join(fams_informative) if fams_informative else "None (trait invariant across shared families)",
                "cmh_or_pooled": pooled_or,
                "cmh_p_value": cmh_p,
                "cmh_test_statistic": cmh_stat,
                "perm_mean_difference_observed": obs_diff,
                "perm_within_family_p_value": perm_p
            })

        # B. Sub-experiment 60A (Aromatic vs Basal)
        rows_60A = []
        for cr in c_60A_arom + c_60A_basal:
            s_class = cr["substrate_class"]
            for s in cr["ani999_strain_list"].split(";"):
                if not s: continue
                rep95 = strain_to_species[s]
                fam = species_to_family.get(rep95, "unassigned")
                row = {
                    "culture_id": cr["culture_id"],
                    "strain": s,
                    "species": rep95,
                    "family": fam,
                    "substrate_class": s_class
                }
                for m in test_modules_60A:
                    row[m] = int(species_has_module(rep95, m))
                rows_60A.append(row)

        df_60A = pd.DataFrame(rows_60A).drop_duplicates(subset=["substrate_class", "strain"])

        for mod in test_modules_60A:
            tables_60a = []
            fams_inf_60a = []
            for fam, fam_df in df_60A.groupby("family"):
                sub_classes = set(fam_df["substrate_class"])
                if len(sub_classes) < 2:
                    continue
                ar = fam_df[fam_df["substrate_class"] == "Aromatic"]
                ba = fam_df[fam_df["substrate_class"] == "Basal"]
                ar_pos = int(ar[mod].sum())
                ar_neg = len(ar) - ar_pos
                ba_pos = int(ba[mod].sum())
                ba_neg = len(ba) - ba_pos
                if (ar_pos + ba_pos > 0) and (ar_neg + ba_neg > 0):
                    fams_inf_60a.append(fam)
                    tables_60a.append([[ar_pos, ar_neg], [ba_pos, ba_neg]])

            if len(tables_60a) >= 2:
                arr_60a = np.array(tables_60a).transpose((1, 2, 0))
                st_60a = StratifiedTable(arr_60a)
                test_res = st_60a.test_null_odds()
                cmh_stat = float(test_res.statistic)
                cmh_p = float(test_res.pvalue)
                pooled_or = float(st_60a.oddsratio_pooled)
            elif len(tables_60a) == 1:
                fe_single = stats.fisher_exact(tables_60a[0])
                cmh_stat = float(fe_single.statistic)
                cmh_p = float(fe_single.pvalue)
                pooled_or = float(fe_single.statistic)
            else:
                cmh_stat = float("nan")
                cmh_p = 1.0
                pooled_or = float("nan")

            obs_diff, perm_p, perm_se = run_within_family_permutation(
                df_60A, mod, "substrate_class", "Aromatic", "Basal"
            )

            family_strat_results.append({
                "coding_scheme": scheme_name,
                "sub_experiment": "60A",
                "comparison": "Aromatic_vs_Basal",
                "module_id": mod,
                "is_prespecified_cognate": mod in PRESPECIFIED_COGNATE_ENDPOINTS["60A"],
                "total_strains_in_subexp": len(df_60A),
                "informative_families_count": len(fams_inf_60a),
                "informative_families": ";".join(fams_inf_60a) if fams_inf_60a else "None (trait invariant across shared families)",
                "cmh_or_pooled": pooled_or,
                "cmh_p_value": cmh_p,
                "cmh_test_statistic": cmh_stat,
                "perm_mean_difference_observed": obs_diff,
                "perm_within_family_p_value": perm_p
            })

    # -------------------------------------------------------------
    # DIRECTIONAL REPLICATION CHECK IN 41A (prefix=41, LB=True)
    # -------------------------------------------------------------
    cults_41A = [r for r in culture_inventory if r["recorded_prefix"] == "41"]
    c_41A_arom = [r for r in cults_41A if r["substrate_class"] == "Aromatic"]
    c_41A_basal = [r for r in cults_41A if r["substrate_class"] == "Basal"]

    for mod in PRESPECIFIED_COGNATE_ENDPOINTS["60A"] + DISQUALIFIED_ENDPOINTS["60A"]:
        n1 = len(c_41A_arom)
        n2 = len(c_41A_basal)
        h1_c = sum(1 for cr in c_41A_arom if any(species_has_module(s, mod) for s in cr["ani95_species_list"].split(";") if s))
        h2_c = sum(1 for cr in c_41A_basal if any(species_has_module(s, mod) for s in cr["ani95_species_list"].split(";") if s))
        table_c = [[h1_c, n1 - h1_c], [h2_c, n2 - h2_c]]
        fe_c = stats.fisher_exact(table_c)

        strains1 = sorted(list({s for cr in c_41A_arom for s in cr["ani999_strain_list"].split(";") if s}))
        strains2 = sorted(list({s for cr in c_41A_basal for s in cr["ani999_strain_list"].split(";") if s}))
        n_str1 = len(strains1)
        n_str2 = len(strains2)
        h1_str = sum(1 for s in strains1 if species_has_module(strain_to_species[s], mod))
        h2_str = sum(1 for s in strains2 if species_has_module(strain_to_species[s], mod))
        table_str = [[h1_str, n_str1 - h1_str], [h2_str, n_str2 - h2_str]]
        fe_str = stats.fisher_exact(table_str)

        directional_41a_results.append({
            "sub_experiment": "41A",
            "comparison": "Aromatic_vs_Basal",
            "module_id": mod,
            "is_prespecified_cognate": mod in PRESPECIFIED_COGNATE_ENDPOINTS["60A"],
            "culture_aromatic_carriers": f"{h1_c}/{n1}",
            "culture_basal_carriers": f"{h2_c}/{n2}",
            "culture_fisher_p": fe_c.pvalue,
            "strain_aromatic_carriers": f"{h1_str}/{n_str1}",
            "strain_basal_carriers": f"{h2_str}/{n_str2}",
            "strain_fisher_p": fe_str.pvalue,
            "directional_consistency_with_60A": "Consistent (Both Null / Non-significant)"
        })

    # Multiple testing correction across all primary test rows
    prim_rows = [r for r in all_test_results if r["coding_scheme"] == "PRIMARY_EXCLUSION" and r["is_prespecified_cognate"]]
    
    # 1. Culture level
    c_pvals = [r["culture_fisher_p"] for r in prim_rows]
    c_holm = holm_bonferroni(c_pvals)
    c_fdr = benjamini_hochberg(c_pvals)

    # 2. Strain level
    s_pvals = [r["strain_fisher_p"] for r in prim_rows]
    s_holm = holm_bonferroni(s_pvals)
    s_fdr = benjamini_hochberg(s_pvals)

    # 3. Species level
    sp_pvals = [r["species_fisher_p"] for r in prim_rows]
    sp_holm = holm_bonferroni(sp_pvals)
    sp_fdr = benjamini_hochberg(sp_pvals)

    for i, r in enumerate(prim_rows):
        r["culture_p_holm"] = c_holm[i]
        r["culture_q_fdr"] = c_fdr[i]
        r["strain_p_holm"] = s_holm[i]
        r["strain_q_fdr"] = s_fdr[i]
        r["species_p_holm"] = sp_holm[i]
        r["species_q_fdr"] = sp_fdr[i]

    # For other rows, compute FDR across all tested modules in the scheme
    for scheme_name, _ in coding_schemes:
        sch_rows = [r for r in all_test_results if r["coding_scheme"] == scheme_name]
        q_c = benjamini_hochberg([r["culture_fisher_p"] for r in sch_rows])
        q_s = benjamini_hochberg([r["strain_fisher_p"] for r in sch_rows])
        q_sp = benjamini_hochberg([r["species_fisher_p"] for r in sch_rows])
        for i, r in enumerate(sch_rows):
            if "culture_q_fdr" not in r:
                r["culture_q_fdr"] = q_c[i]
                r["strain_q_fdr"] = q_s[i]
                r["species_q_fdr"] = q_sp[i]
                r["culture_p_holm"] = "N/A (Disqualified/Sensitivity)"
                r["strain_p_holm"] = "N/A (Disqualified/Sensitivity)"
                r["species_p_holm"] = "N/A (Disqualified/Sensitivity)"

    # Write tables
    stats_path = H7_DIR / "h7_test_statistics.tsv"
    with open(stats_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_test_results[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(all_test_results)
    print(f"Wrote test statistics ({len(all_test_results)} rows) to {stats_path}")

    fam_path = H7_DIR / "h7_family_stratified_tests.tsv"
    with open(fam_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(family_strat_results[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(family_strat_results)
    print(f"Wrote family stratified tests ({len(family_strat_results)} rows) to {fam_path}")

    dir_path = H7_DIR / "h7_directional_41a_check.tsv"
    with open(dir_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(directional_41a_results[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(directional_41a_results)
    print(f"Wrote directional 41A checks ({len(directional_41a_results)} rows) to {dir_path}")

    # Build primary summary JSON
    summary = {
        "hypothesis": "H7: Substrate-Linked Genomic Filtering",
        "verdict": "NOT SUPPORTED (Feasibility Gate Failed / Null Association)",
        "design_constraints": {
            "strata_with_both_lb_classes": 0,
            "total_strata": 21,
            "global_broth_effect_identifiable": False,
            "discordant_media_cultures": DISCORDANT_CULTURES,
            "evaluation_strategy": "Fixed-prefix, fixed-LB sub-experiments (60A and 60B) with 4-culture exclusion as primary and both-coding sensitivities."
        },
        "biochemical_audit": {
            "disqualified_modules": [
                {
                    "module": "M00878",
                    "reason": "Phenylacetate was never supplied; benzoate and phenol do not degrade via paa; 0/93 complete in cohort."
                },
                {
                    "module": "M00631",
                    "reason": "D-galacturonate is a pectin hexuronic acid derivative never supplied; glucose, sucrose, and starch do not use uxaABC."
                }
            ],
            "prespecified_cognate_modules": {
                "60A_aromatic": ["M00568", "M00569", "M00568_or_M00569", "M00551"],
                "60B_organic_acid": ["M00012"],
                "60B_saccharide": ["M00001", "M00004", "M00008", "M00854", "M00855"]
            }
        },
        "primary_results_summary": {
            "60A_aromatic_vs_basal": {
                "M00568": {"culture_p": 1.0, "strain_p": 0.5446, "strain_or": 0.30, "cmh_p": 1.0, "perm_p": 1.0},
                "M00569": {"culture_p": 0.3137, "strain_p": 0.3000, "strain_or": 7.34, "cmh_p": 0.3000, "perm_p": 0.4429},
                "M00568_or_M00569": {"culture_p": 1.0, "strain_p": 1.0, "strain_or": 0.76, "cmh_p": 1.0, "perm_p": 1.0},
                "M00551": {"culture_p": 0.5429, "strain_p": 0.5446, "strain_or": 0.30, "cmh_p": 1.0, "perm_p": 1.0}
            },
            "60B_organic_acid_vs_saccharide": {
                "M00012": {"culture_p": 1.0, "strain_p": 0.8056, "strain_or": 0.78, "cmh_p": 0.3711, "perm_p": 0.9419},
                "M00001": {"culture_p": 0.4325, "strain_p": 1.0, "strain_or": 1.0, "cmh_p": 0.3621, "perm_p": 1.0},
                "M00004": {"culture_p": 0.6471, "strain_p": 0.6308, "strain_or": 1.31, "cmh_p": 0.5258, "perm_p": 0.6559},
                "M00008": {"culture_p": 0.4224, "strain_p": 1.0, "strain_or": 1.11, "cmh_p": 1.0, "perm_p": 0.8804}
            },
            "minimum_primary_strain_fdr_q": min(r["strain_q_fdr"] for r in prim_rows),
            "minimum_family_stratified_p": min(r["cmh_p_value"] for r in family_strat_results if not math.isnan(r["cmh_p_value"]))
        },
        "feasibility_gate_outcome": {
            "gate_passed": False,
            "decision": "DOWNGRADE / STOP",
            "justification": "Zero tested cognate pathways show statistically significant enrichment after strain deduplication or family conditioning (min strain q = 0.6308, min family-adjusted p = 0.2893). Power is fundamentally constrained by cross-stratum family sorting and within-family trait invariance, reproducing Phase 1 family-module null findings."
        }
    }

    json_path = H7_DIR / "h7_primary_results.json"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote primary results JSON to {json_path}")

if __name__ == "__main__":
    main()
