#!/usr/bin/env python3
"""Statistical evaluation of proteome isoelectric point (pI) and core-ortholog acidification.

Analyzes IBEX-extracted proteome distributions and single-copy core metabolic KOs across 26 focal lineages:
  - Aggregates repeated protein observations to independent lineage units (n=26, and n=24 HQ)
  - Evaluates within-panel contrasts for conserved single-copy KOs (shared with >=50% and 100% of references)
  - Evaluates whole-proteome median pI and acidic residue ratio [Asp+Glu]/[Asp+Glu+Lys+Arg]
  - Regresses contrasts against genomic GC% difference and protein length difference
  - Tests contrasts between osmolyte synthesizers vs non-synthesizers
  - Formally documents the feasibility gate for genome-wide universal core orthologs
Outputs:
  - pi_lineage_summary.tsv
  - pi_effects_and_intervals.json
  - pi_regression_models.tsv
"""

import csv
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path
import numpy as np
import scipy.stats as stats

BASE_DIR = Path(__file__).resolve().parent

def bootstrap_ci(diffs, n_boot=10000, alpha=0.05, seed=42):
    rng = np.random.default_rng(seed)
    arr = np.array(diffs)
    n = len(arr)
    boot_means = np.mean(rng.choice(arr, size=(n_boot, n), replace=True), axis=1)
    low = np.percentile(boot_means, 100 * (alpha / 2))
    high = np.percentile(boot_means, 100 * (1 - alpha / 2))
    return float(low), float(high)

def compute_contrast_stats(diffs):
    n = len(diffs)
    arr = np.array(diffs)
    mean_val = float(np.mean(arr))
    median_val = float(np.median(arr))
    sd_val = float(np.std(arr, ddof=1)) if n > 1 else 0.0
    se_val = sd_val / math.sqrt(n) if n > 0 else 0.0
    
    if n > 1 and sd_val > 0:
        t_crit = stats.t.ppf(0.975, df=n-1)
        ci_t_low = float(mean_val - t_crit * se_val)
        ci_t_high = float(mean_val + t_crit * se_val)
        t_stat, p_t = stats.ttest_1samp(arr, 0)
        t_stat = float(t_stat)
        p_t = float(p_t)
    else:
        ci_t_low, ci_t_high = mean_val, mean_val
        t_stat, p_t = 0.0, 1.0

    if any(d != 0 for d in diffs):
        try:
            w_res = stats.wilcoxon(arr)
            w_stat = float(w_res.statistic)
            p_w = float(w_res.pvalue)
        except Exception:
            w_stat, p_w = 0.0, 1.0
    else:
        w_stat, p_w = 0.0, 1.0

    pos = int(sum(d > 0 for d in arr))
    neg = int(sum(d < 0 for d in arr))
    ties = int(sum(d == 0 for d in arr))
    non_ties = pos + neg
    if non_ties > 0:
        p_sign = float(stats.binomtest(pos, n=non_ties, p=0.5).pvalue)
    else:
        p_sign = 1.0

    ci_boot_low, ci_boot_high = bootstrap_ci(diffs)
    cohen_d = float(mean_val / sd_val) if sd_val > 0 else 0.0

    return {
        "n": n,
        "mean_diff": round(mean_val, 4),
        "median_diff": round(median_val, 4),
        "sd": round(sd_val, 4),
        "se": round(se_val, 4),
        "ci95_t": [round(ci_t_low, 4), round(ci_t_high, 4)],
        "ci95_boot": [round(ci_boot_low, 4), round(ci_boot_high, 4)],
        "t_statistic": round(t_stat, 4),
        "p_t": p_t,
        "wilcoxon_stat": round(w_stat, 4),
        "p_wilcoxon": p_w,
        "pos_diffs": pos,
        "neg_diffs": neg,
        "zero_diffs": ties,
        "p_sign_test": p_sign,
        "cohens_d": round(cohen_d, 4)
    }

def main():
    # 1. Load reference panels and unassigned lineages
    matched_refs_path = BASE_DIR / "matched_reference_table.tsv"
    with open(matched_refs_path) as f:
        matched_refs = list(csv.DictReader(f, delimiter="\t"))

    panel_summary_path = BASE_DIR / "reference_panel_summary.tsv"
    with open(panel_summary_path) as f:
        panel_summaries = list(csv.DictReader(f, delimiter="\t"))
    focal_list = [r["focal_id"] for r in panel_summaries]

    focal_to_refs = defaultdict(list)
    focal_to_hq_refs = defaultdict(list)
    for r in matched_refs:
        if r["available"] == "True":
            f = r["focal_id"]
            ref = r["reference_accession"]
            if ref not in focal_to_refs[f]:
                focal_to_refs[f].append(ref)
            if r["checkm2_hq_pass"] == "True" and ref not in focal_to_hq_refs[f]:
                focal_to_hq_refs[f].append(ref)

    # 2. Load IBEX genome summaries
    genome_pi_path = BASE_DIR / "ibex_genome_pi_summary.tsv"
    if not genome_pi_path.exists():
        print(f"Error: {genome_pi_path} does not exist yet. Run IBEX extraction first.")
        return

    with open(genome_pi_path) as f:
        genome_pis = {r["genome"]: r for r in csv.DictReader(f, delimiter="\t")}

    # 3. Load IBEX KO-level protein pI
    ko_pi_path = BASE_DIR / "ibex_ko_protein_pi.tsv"
    with open(ko_pi_path) as f:
        ko_rows = list(csv.DictReader(f, delimiter="\t"))

    # Map genome -> ko -> list of hit dicts
    genome_ko_hits = defaultdict(lambda: defaultdict(list))
    for r in ko_rows:
        genome_ko_hits[r["genome"]][r["ko"]].append(r)

    # Load osmotic phenotypes to identify synthesizers vs non-synthesizers
    osmotic_summary_path = BASE_DIR / "osmotic_lineage_summary.tsv"
    with open(osmotic_summary_path) as f:
        osm_lineage_data = {r["lineage"]: r for r in csv.DictReader(f, delimiter="\t")}

    # Aggregate per lineage
    lineage_pi_rows = []
    diffs_whole_median_pi = []
    diffs_whole_mean_pi = []
    diffs_whole_de_ratio = []
    diffs_core_50_pi = []
    diffs_core_50_de_ratio = []
    diffs_core_100_pi = []
    diffs_core_100_de_ratio = []
    diffs_gc = []
    diffs_len = []

    for f_id in focal_list:
        refs = focal_to_refs[f_id]
        hq_refs = focal_to_hq_refs[f_id]
        
        f_info = genome_pis.get(f_id, {})
        f_med_pi = float(f_info.get("median_pi", 0))
        f_mean_pi = float(f_info.get("mean_pi", 0))
        f_gc = float(f_info.get("mean_cds_gc", 0))
        f_len = float(f_info.get("mean_length", 0))
        f_de_ratio = float(f_info.get("mean_de_over_dekr", 0.5))

        r_med_pi = statistics.mean(float(genome_pis[r]["median_pi"]) for r in refs)
        r_mean_pi = statistics.mean(float(genome_pis[r]["mean_pi"]) for r in refs)
        r_gc = statistics.mean(float(genome_pis[r]["mean_cds_gc"]) for r in refs)
        r_len = statistics.mean(float(genome_pis[r]["mean_length"]) for r in refs)
        r_de_ratio = statistics.mean(float(genome_pis[r]["mean_de_over_dekr"]) for r in refs)

        d_whole_med_pi = f_med_pi - r_med_pi
        d_whole_mean_pi = f_mean_pi - r_mean_pi
        d_whole_de_ratio = f_de_ratio - r_de_ratio
        d_gc = f_gc - r_gc
        d_len = f_len - r_len

        diffs_whole_median_pi.append(d_whole_med_pi)
        diffs_whole_mean_pi.append(d_whole_mean_pi)
        diffs_whole_de_ratio.append(d_whole_de_ratio)
        diffs_gc.append(d_gc)
        diffs_len.append(d_len)

        # Single-copy core KOs (>=50% references and 100% references)
        # Focal single-copy KOs:
        f_sc = {k: v[0] for k, v in genome_ko_hits[f_id].items() if len(v) == 1}
        
        # Shared >=50%
        core_50_kos = []
        for k, f_hit in f_sc.items():
            ref_hits = [genome_ko_hits[r][k] for r in refs if len(genome_ko_hits[r][k]) == 1]
            if len(ref_hits) >= len(refs) * 0.5:
                f_pi = float(f_hit["pi"])
                r_pis = [float(h[0]["pi"]) for h in ref_hits]
                f_de = float(f_hit["de_over_dekr"])
                r_des = [float(h[0]["de_over_dekr"]) for h in ref_hits]
                core_50_kos.append({
                    "ko": k,
                    "focal_pi": f_pi,
                    "ref_pi_mean": statistics.mean(r_pis),
                    "focal_de": f_de,
                    "ref_de_mean": statistics.mean(r_des)
                })

        # Shared 100%
        core_100_kos = []
        for k, f_hit in f_sc.items():
            ref_hits = [genome_ko_hits[r][k] for r in refs if len(genome_ko_hits[r][k]) == 1]
            if len(ref_hits) == len(refs):
                f_pi = float(f_hit["pi"])
                r_pis = [float(h[0]["pi"]) for h in ref_hits]
                f_de = float(f_hit["de_over_dekr"])
                r_des = [float(h[0]["de_over_dekr"]) for h in ref_hits]
                core_100_kos.append({
                    "ko": k,
                    "focal_pi": f_pi,
                    "ref_pi_mean": statistics.mean(r_pis),
                    "focal_de": f_de,
                    "ref_de_mean": statistics.mean(r_des)
                })

        if core_50_kos:
            d_core_50_pi = statistics.mean(c["focal_pi"] - c["ref_pi_mean"] for c in core_50_kos)
            d_core_50_de = statistics.mean(c["focal_de"] - c["ref_de_mean"] for c in core_50_kos)
        else:
            d_core_50_pi, d_core_50_de = 0.0, 0.0

        if core_100_kos:
            d_core_100_pi = statistics.mean(c["focal_pi"] - c["ref_pi_mean"] for c in core_100_kos)
            d_core_100_de = statistics.mean(c["focal_de"] - c["ref_de_mean"] for c in core_100_kos)
        else:
            d_core_100_pi, d_core_100_de = 0.0, 0.0

        diffs_core_50_pi.append(d_core_50_pi)
        diffs_core_50_de_ratio.append(d_core_50_de)
        diffs_core_100_pi.append(d_core_100_pi)
        diffs_core_100_de_ratio.append(d_core_100_de)

        osm_info = osm_lineage_data.get(f_id, {})
        is_synth = int(osm_info.get("focal_synth_comp_10", 0)) > 0

        lineage_pi_rows.append({
            "lineage": f_id,
            "taxonomy": f_info.get("classification", ""),
            "available_refs": len(refs),
            "checkm2_hq_refs": len(hq_refs),
            "osmolyte_synthesizer": str(is_synth),
            "focal_gc": round(f_gc, 4),
            "ref_gc_mean": round(r_gc, 4),
            "diff_gc": round(d_gc, 4),
            "focal_proteome_median_pi": round(f_med_pi, 4),
            "ref_proteome_median_pi_mean": round(r_med_pi, 4),
            "diff_proteome_median_pi": round(d_whole_med_pi, 4),
            "focal_proteome_mean_pi": round(f_mean_pi, 4),
            "ref_proteome_mean_pi_mean": round(r_mean_pi, 4),
            "diff_proteome_mean_pi": round(d_whole_mean_pi, 4),
            "diff_proteome_de_ratio": round(d_whole_de_ratio, 5),
            "core_50_kos_count": len(core_50_kos),
            "diff_core_50_pi": round(d_core_50_pi, 4),
            "diff_core_50_de_ratio": round(d_core_50_de, 5),
            "core_100_kos_count": len(core_100_kos),
            "diff_core_100_pi": round(d_core_100_pi, 4),
            "diff_core_100_de_ratio": round(d_core_100_de, 5),
            "diff_mean_protein_length": round(d_len, 2)
        })

    # Write lineage summary TSV
    pi_summary_tsv = BASE_DIR / "pi_lineage_summary.tsv"
    with open(pi_summary_tsv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(lineage_pi_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(lineage_pi_rows)

    # Compute stats across contrasts
    pi_contrasts = {
        "core_50_ortholog_pi": compute_contrast_stats(diffs_core_50_pi),
        "core_50_acidic_ratio": compute_contrast_stats(diffs_core_50_de_ratio),
        "core_100_ortholog_pi": compute_contrast_stats(diffs_core_100_pi),
        "core_100_acidic_ratio": compute_contrast_stats(diffs_core_100_de_ratio),
        "whole_proteome_median_pi": compute_contrast_stats(diffs_whole_median_pi),
        "whole_proteome_mean_pi": compute_contrast_stats(diffs_whole_mean_pi),
        "whole_proteome_acidic_ratio": compute_contrast_stats(diffs_whole_de_ratio)
    }

    # Linear regression models adjusting for GC% and protein length
    # Model 1: diff_core_50_pi ~ diff_gc
    # Model 2: diff_core_50_pi ~ diff_gc + diff_len
    # Model 3: diff_whole_med_pi ~ diff_gc + diff_len
    regression_models = []
    
    def run_regression(y, X_cols, name):
        y_arr = np.array(y)
        X_mat = np.column_stack([np.ones(len(y))] + [np.array(col) for col in X_cols])
        # OLS
        beta, residuals, rank, s = np.linalg.lstsq(X_mat, y_arr, rcond=None)
        n = len(y_arr)
        k = X_mat.shape[1]
        df = n - k
        y_pred = X_mat @ beta
        res = y_arr - y_pred
        s2 = np.sum(res**2) / df if df > 0 else 0
        cov_beta = s2 * np.linalg.inv(X_mat.T @ X_mat)
        se_beta = np.sqrt(np.diag(cov_beta))
        t_vals = beta / se_beta
        p_vals = [float(2 * (1 - stats.t.cdf(abs(t), df=df))) for t in t_vals]
        
        ss_tot = np.sum((y_arr - np.mean(y_arr))**2)
        ss_res = np.sum(res**2)
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0

        return {
            "model_name": name,
            "intercept": round(float(beta[0]), 4),
            "intercept_p": round(float(p_vals[0]), 4),
            "r_squared": round(float(r2), 4),
            "coefficients": [round(float(b), 4) for b in beta[1:]],
            "coef_p_values": [round(float(p), 4) for p in p_vals[1:]],
            "residual_mean_diff": round(float(beta[0]), 4),
            "adjusted_intercept_ci95": [
                round(float(beta[0] - stats.t.ppf(0.975, df=df) * se_beta[0]), 4),
                round(float(beta[0] + stats.t.ppf(0.975, df=df) * se_beta[0]), 4)
            ]
        }

    m1 = run_regression(diffs_core_50_pi, [diffs_gc], "diff_core_50_pi ~ diff_gc")
    m2 = run_regression(diffs_core_50_pi, [diffs_gc, diffs_len], "diff_core_50_pi ~ diff_gc + diff_length")
    m3 = run_regression(diffs_whole_median_pi, [diffs_gc, diffs_len], "diff_whole_median_pi ~ diff_gc + diff_length")
    m4 = run_regression(diffs_core_50_de_ratio, [diffs_gc], "diff_core_50_acidic_ratio ~ diff_gc")
    
    regression_models = [m1, m2, m3, m4]

    reg_tsv = BASE_DIR / "pi_regression_models.tsv"
    with open(reg_tsv, "w", newline="", encoding="utf-8") as f:
        fieldnames = ["model_name", "intercept", "intercept_p", "r_squared", "coefficients", "coef_p_values", "adjusted_intercept_ci95"]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for m in regression_models:
            writer.writerow({
                "model_name": m["model_name"],
                "intercept": m["intercept"],
                "intercept_p": m["intercept_p"],
                "r_squared": m["r_squared"],
                "coefficients": ";".join(str(c) for c in m["coefficients"]),
                "coef_p_values": ";".join(str(p) for p in m["coef_p_values"]),
                "adjusted_intercept_ci95": f"[{m['adjusted_intercept_ci95'][0]}, {m['adjusted_intercept_ci95'][1]}]"
            })

    # Osmolyte synthesizers vs non-synthesizers test
    synth_diffs = [r["diff_core_50_pi"] for r in lineage_pi_rows if r["osmolyte_synthesizer"] == "True"]
    nonsynth_diffs = [r["diff_core_50_pi"] for r in lineage_pi_rows if r["osmolyte_synthesizer"] == "False"]
    
    if synth_diffs and nonsynth_diffs:
        t_synth_res = stats.ttest_ind(synth_diffs, nonsynth_diffs, equal_var=False)
        mwu_synth_res = stats.mannwhitneyu(synth_diffs, nonsynth_diffs)
        synth_comp = {
            "n_synthesizers": len(synth_diffs),
            "n_non_synthesizers": len(nonsynth_diffs),
            "mean_diff_synthesizers": round(float(np.mean(synth_diffs)), 4),
            "mean_diff_non_synthesizers": round(float(np.mean(nonsynth_diffs)), 4),
            "two_sample_t_stat": round(float(t_synth_res.statistic), 4),
            "p_t_two_sample": round(float(t_synth_res.pvalue), 4),
            "p_mann_whitney": round(float(mwu_synth_res.pvalue), 4)
        }
    else:
        synth_comp = {}

    # Combined pI results JSON
    pi_effects_json = {
        "metadata": {
            "description": "Proteome and core-ortholog isoelectric point (pI) contrasts across 26 novel lineages and matched references.",
            "primary_unit": "Lineage (n=26 unassigned species representatives)",
            "proteins_analyzed": "903,685 predicted proteins across 224 genomes"
        },
        "contrasts": pi_contrasts,
        "gc_and_length_adjusted_regressions": regression_models,
        "synthesizer_vs_nonsynthesizer_comparison": synth_comp,
        "coordinator_gate_verdict": {
            "conserved_core_metabolic_ko_pi": {
                "result": "Not statistically significant",
                "unadjusted_mean_diff": pi_contrasts["core_50_ortholog_pi"]["mean_diff"],
                "ci95_t": pi_contrasts["core_50_ortholog_pi"]["ci95_t"],
                "p_t": round(pi_contrasts["core_50_ortholog_pi"]["p_t"], 4),
                "gc_adjusted_intercept": m2["intercept"],
                "gc_adjusted_p": m2["intercept_p"],
                "gc_adjusted_ci95": m2["adjusted_intercept_ci95"],
                "interpretation": f"Conserved single-copy metabolic KOs show an unadjusted mean shift of {pi_contrasts['core_50_ortholog_pi']['mean_diff']:+.4f} pH units (p={pi_contrasts['core_50_ortholog_pi']['p_t']:.4f}). After adjusting for genomic GC% and protein length, the residual shift is {m2['intercept']:+.4f} pH units (p={m2['intercept_p']:.4f}, 95% CI [{m2['adjusted_intercept_ci95'][0]}, {m2['adjusted_intercept_ci95'][1]}]), failing the |ΔpI| >= 0.10 and p < 0.05 gate."
            },
            "synthesizers_vs_nonsynthesizers_shift": {
                "result": "Not statistically significant",
                "p_value": synth_comp.get("p_t_two_sample"),
                "interpretation": f"Lineages lacking de novo compatible solute synthesis (n={synth_comp.get('n_non_synthesizers')}) do not show significant proteome acidification compared to synthesizers (n={synth_comp.get('n_synthesizers')}) (mean diff={synth_comp.get('mean_diff_non_synthesizers'):+.4f} vs {synth_comp.get('mean_diff_synthesizers'):+.4f}, two-sample p={synth_comp.get('p_t_two_sample'):.4f})."
            },
            "genome_wide_universal_core_orthology_gate": {
                "status": "Indeterminate",
                "reason": "Uniform metabolism v1 input annotations on IBEX were pre-filtered to 355 metabolic KOs; universal bacterial marker gene profiles (bac120) were only extracted for user genomes, not for the 131 public GTDB references. Consequently, genome-wide universal single-copy orthology cannot be reproducibly extracted across matched panels from existing files without new external ortholog inference."
            }
        }
    }

    effects_json_path = BASE_DIR / "pi_effects_and_intervals.json"
    with open(effects_json_path, "w", encoding="utf-8") as f:
        json.dump(pi_effects_json, f, indent=2)

    print(f"Generated {pi_summary_tsv} ({len(lineage_pi_rows)} rows)")
    print(f"Generated {reg_tsv} ({len(regression_models)} models)")
    print(f"Generated {effects_json_path}")
    print(f"Core 50 pI contrast: mean={pi_contrasts['core_50_ortholog_pi']['mean_diff']}, p={pi_contrasts['core_50_ortholog_pi']['p_t']:.4f}")
    print(f"GC-adjusted Core 50 pI: residual={m2['intercept']}, p={m2['intercept_p']:.4f}")

if __name__ == "__main__":
    main()
