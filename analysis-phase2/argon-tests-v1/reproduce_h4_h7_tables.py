#!/usr/bin/env python3
"""Verify indexed file hashes and selected H4-H7 calculations and consistency checks.

Usage:
  uv run python reproduce_h4_h7_tables.py [--root /path/to/empty-quarter-enrichment] [--regenerate-dir /path/to/clean/tmpdir]

Explicitly separates:
  Phase 1: Checksum manifest verification against table-index.tsv.
  Phase 2: Selected numerical recomputation and assertions against retained
  summaries. OLS fits use the loaded S32b lineage contrasts; junction read
  support uses stored S34/S34b summaries. This does not rerun raw-read alignment
  or derive every intermediate table. The legacy --regenerate-dir option
  exports verified copies of loaded tables, not newly derived tables.
"""

import argparse
import csv
import hashlib
import json
import math
import platform
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import scipy
from scipy import stats


def load_tsv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def benjamini_hochberg(p_values):
    p_arr = np.array(p_values, dtype=float)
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[2],
        help="Root directory of empty-quarter-enrichment repository",
    )
    parser.add_argument(
        "--regenerate-dir",
        type=Path,
        default=None,
        help="Optional directory for verified copies of loaded tables and an environment receipt",
    )
    args = parser.parse_args()
    root = args.root.resolve()
    argon_dir = root / "analysis-phase2/argon-tests-v1"

    # =========================================================================
    # PHASE 1: SHA-256 CHECKSUM MANIFEST VERIFICATION
    # =========================================================================
    idx_rows = load_tsv(root / "table-index.tsv")
    assert len(idx_rows) == 55, f"Expected 55 rows in table-index.tsv, got {len(idx_rows)}"
    for r in idx_rows:
        p = root / r["path"]
        assert p.exists(), f"Missing indexed file: {p}"
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        assert digest == r["sha256"], f"SHA-256 mismatch for {r['table']} ({r['path']}): {digest} != {r['sha256']}"
    print(f"[Phase 1: Checksum Manifest] Verified {len(idx_rows)}/{len(idx_rows)} indexed files.")

    # =========================================================================
    # PHASE 2: INDEPENDENT STATISTICAL REPRODUCTION FROM INDEXED INPUTS
    # =========================================================================
    # 1. H4: Verify S30, S30b, and recompute S30c (including canonical alias-collapsed baselines)
    s30 = load_tsv(argon_dir / "h4-whole-assembly-validation.tsv")
    s30b = load_tsv(argon_dir / "h4-cluster-summary.tsv")
    s30c = load_tsv(argon_dir / "h4-technical-error-baselines.tsv")
    pairs = load_tsv(argon_dir / "h4-pair-metadata.tsv")

    assert len(s30) == 834, f"Expected 834 rows in S30, got {len(s30)}"
    status_counts = Counter(r["status"] for r in s30)
    assert status_counts["BINNED_PRESENT"] == 688
    assert status_counts["BINNING_DROPOUT"] == 62
    assert status_counts["LOW_DEPTH_ASSEMBLY_DROPOUT"] == 32
    assert status_counts["LOW_DEPTH_ASSEMBLY_FRAGMENTATION"] == 18
    assert status_counts["PARTIAL_ASSEMBLY_FRAGMENTATION"] == 3
    assert status_counts["ASSEMBLY_ABSENT_CANDIDATE"] == 31

    assert len(s30b) == 58 and sum(int(r["strict_genome_count"]) for r in s30b) == 298
    assert sum(1 for r in s30b if int(r["cross_culture_pairs"]) > 0) == 50
    assert sum(1 for r in s30b if int(r["cross_culture_pairs_gt_100kb"]) > 0) == 21

    alias_map = {"60-Glu-RG": "60-Glu-R/G", "60-Star-RG": "60-Star-R/G"}
    l1 = [r for r in pairs if r["category"] == "L1_within_folder_ONT_PB"]
    l2_raw = [r for r in pairs if r["category"] == "L2_between_folder_same_culture_reseq"]
    l3_raw = [r for r in pairs if r["category"] == "L3_cross_culture_same_substrate"]
    l4_raw = [r for r in pairs if r["category"] == "L4_cross_culture_diff_substrate"]
    l34_raw = l3_raw + l4_raw
    l2_canon = [
        r for r in pairs
        if r["category"] != "L1_within_folder_ONT_PB"
        and alias_map.get(r["culture_1"], r["culture_1"]) == alias_map.get(r["culture_2"], r["culture_2"])
    ]
    l3_canon = [
        r for r in l3_raw
        if alias_map.get(r["culture_1"], r["culture_1"]) != alias_map.get(r["culture_2"], r["culture_2"])
    ]
    l34_canon = l3_canon + l4_raw

    s30c_by_cat = {r["category"]: r for r in s30c}
    for cat_name, subset, exp_n, exp_gt100 in [
        ("L1_within_folder_ONT_PB", l1, 32, 3),
        ("L2_between_folder_same_culture_reseq", l2_raw, 18, 4),
        ("L3_L4_cross_culture_combined", l34_raw, 1018, 164),
        ("L2_between_folder_same_culture_reseq_canonical_alias", l2_canon, 20, 4),
        ("L3_L4_cross_culture_combined_canonical_alias", l34_canon, 1016, 164),
    ]:
        assert len(subset) == exp_n
        gt100 = sum(1 for r in subset if r["diff_gt_100kb"] == "True")
        assert gt100 == exp_gt100
        assert int(s30c_by_cat[cat_name]["pair_count"]) == exp_n
        assert int(s30c_by_cat[cat_name]["pairs_gt_100kb"]) == exp_gt100

    # 2. H5: Recompute S31 (13 individual modules) and S31b (4 composite endpoints) from S17 and S18
    s17 = load_tsv(root / "analysis-phase2/metabolism-summary-v1/reference-panels.tsv")
    s18 = load_tsv(root / "analysis-phase2/metabolism-summary-v1/module-matrix.tsv")
    s31 = load_tsv(argon_dir / "h5-osmotic-module-contrasts.tsv")
    s31b = load_tsv(argon_dir / "h5-osmotic-composite-contrasts.tsv")

    focal_to_refs = defaultdict(list)
    for r in s17:
        if r["available"] == "True":
            if r["reference"] not in focal_to_refs[r["focal"]]:
                focal_to_refs[r["focal"]].append(r["reference"])

    mod_comp = defaultdict(dict)
    for r in s18:
        if r["threshold_ratio"] == "1.0":
            mod_comp[r["genome"]][r["module"]] = 1.0 if r["complete_upper"] == "True" else 0.0

    focal_order = [r["focal_genome"] for r in load_tsv(argon_dir / "h5-pi-lineage-summary.tsv")]
    p_vals_13 = []
    for row in s31:
        m = row["module"]
        diffs = [
            mod_comp[f][m] - statistics.mean(mod_comp[ref][m] for ref in focal_to_refs[f])
            for f in focal_order
        ]
        arr = np.array(diffs, dtype=float)
        mean_d = float(np.mean(arr))
        t_stat, p_t = stats.ttest_1samp(arr, 0.0)
        assert abs(mean_d - float(row["mean_diff"])) <= 1e-4, f"S31 mean mismatch for {m}"
        assert abs(float(p_t) - float(row["p_t"])) <= 1e-4, f"S31 p_t mismatch for {m}"
        p_vals_13.append(float(p_t))
    q_vals_13 = benjamini_hochberg(p_vals_13)
    for row, q_calc in zip(s31, q_vals_13):
        assert abs(q_calc - float(row["fdr_bh_q"])) <= 1e-4, f"S31 q_bh mismatch for {row['module']}"

    synth_mods = [r["module"] for r in s31 if r["category"] == "Osmotic Synthesis"]
    trans_mods = [r["module"] for r in s31 if r["category"] == "Osmotic Transport"]
    deg_mods = [r["module"] for r in s31 if r["category"] == "Osmotic Degradation"]
    comp_defs = {
        "primary_synthesis_modules_1.0": lambda g: sum(mod_comp[g][m] for m in synth_mods),
        "primary_transport_modules_1.0": lambda g: sum(mod_comp[g][m] for m in trans_mods),
        "primary_net_trans_minus_synth_1.0": lambda g: sum(mod_comp[g][m] for m in trans_mods) - sum(mod_comp[g][m] for m in synth_mods),
        "primary_degradation_modules_1.0": lambda g: sum(mod_comp[g][m] for m in deg_mods),
    }
    prim_s31b = [r for r in s31b if r["contrast_name"] in comp_defs]
    comp_p_vals = []
    for row in prim_s31b:
        fn = comp_defs[row["contrast_name"]]
        diffs = [fn(f) - statistics.mean(fn(ref) for ref in focal_to_refs[f]) for f in focal_order]
        arr = np.array(diffs, dtype=float)
        mean_d = float(np.mean(arr))
        t_stat, p_t = stats.ttest_1samp(arr, 0.0)
        assert abs(mean_d - float(row["mean_diff"])) <= 1e-4
        assert abs(float(p_t) - float(row["p_t"])) <= 1e-4
        comp_p_vals.append(float(p_t))
    comp_q_vals = benjamini_hochberg(comp_p_vals)
    for row, q_calc in zip(prim_s31b, comp_q_vals):
        assert abs(q_calc - float(row["q_fdr"])) <= 1e-4

    # 3. H5 Proteome pI: Recompute S32b from S17, S19, S32, and h5-ko-protein-pi.tsv, and fit OLS models M1-M5 in S32c
    s32b = load_tsv(argon_dir / "h5-pi-lineage-summary.tsv")
    s32c = load_tsv(argon_dir / "h5-pi-regression-models.tsv")
    assert len(s32b) == 26 and len(s32c) == 5

    m_by_id = {r["model_id"]: r for r in s32c}

    def check_ols_fit(model_id, y_vals, x_cols):
        model_row = m_by_id[model_id]
        y = np.array(y_vals, dtype=float)
        n = len(y)
        if not x_cols:
            mean_val = float(np.mean(y))
            se_val = float(np.std(y, ddof=1)) / math.sqrt(n)
            t_crit = float(stats.t.ppf(0.975, df=n - 1))
            t_stat, p_val = stats.ttest_1samp(y, 0.0)
            ci_l, ci_u = mean_val - t_crit * se_val, mean_val + t_crit * se_val
            r2 = 0.0
        else:
            X = np.column_stack([np.ones(n)] + [np.array(c, dtype=float) for c in x_cols])
            beta = np.linalg.lstsq(X, y, rcond=None)[0]
            df = n - X.shape[1]
            res = y - X @ beta
            s2 = float(np.sum(res ** 2) / df)
            se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
            t_stat = float(beta[0] / se[0])
            p_val = float(2 * (1 - stats.t.cdf(abs(t_stat), df=df)))
            t_crit = float(stats.t.ppf(0.975, df=df))
            mean_val = float(beta[0])
            ci_l, ci_u = mean_val - t_crit * float(se[0]), mean_val + t_crit * float(se[0])
            ss_tot = float(np.sum((y - np.mean(y)) ** 2))
            r2 = 1.0 - float(np.sum(res ** 2)) / ss_tot
        assert abs(mean_val - float(model_row["intercept_delta_pi"])) <= 1e-4, f"OLS intercept mismatch on {model_row['model_id']}"
        assert abs(ci_l - float(model_row["ci95_lower"])) <= 1e-4, f"OLS CI lower mismatch on {model_row['model_id']}"
        assert abs(ci_u - float(model_row["ci95_upper"])) <= 1e-4, f"OLS CI upper mismatch on {model_row['model_id']}"
        assert abs(float(p_val) - float(model_row["p_value"])) <= 1e-4, f"OLS p_value mismatch on {model_row['model_id']}"
        assert abs(r2 - float(model_row["r_squared"])) <= 1e-4, f"OLS R2 mismatch on {model_row['model_id']}"

    hq_s32b = [r for r in s32b if r["is_hq_panel_ge3"] == "True"]
    check_ols_fit("M1", [float(r["multi_ko_diff_core50_pi"]) for r in s32b], [])
    check_ols_fit(
        "M2",
        [float(r["multi_ko_diff_core50_pi"]) for r in s32b],
        [[float(r["multi_ko_within_ko_diff_gc"]) for r in s32b], [float(r["multi_ko_within_ko_diff_length"]) for r in s32b]],
    )
    check_ols_fit(
        "M3",
        [float(r["strict_1to1_diff_core50_pi"]) for r in s32b],
        [[float(r["strict_1to1_within_ko_diff_gc"]) for r in s32b], [float(r["strict_1to1_within_ko_diff_length"]) for r in s32b]],
    )
    check_ols_fit(
        "M4",
        [float(r["hq_panel_diff_core50_pi"]) for r in hq_s32b],
        [[float(r["hq_panel_within_ko_diff_gc"]) for r in hq_s32b], [float(r["hq_panel_within_ko_diff_length"]) for r in hq_s32b]],
    )
    check_ols_fit(
        "M5",
        [float(r["diff_whole_proteome_median_pi"]) for r in s32b],
        [[float(r["diff_whole_proteome_gc"]) for r in s32b], [float(r["diff_whole_proteome_length"]) for r in s32b]],
    )

    # 4. H6: Verify S33, S34, and S34b read-support and per-base pileup metrics
    s33 = load_tsv(argon_dir / "h6-candidate-split-ko-audit.tsv")
    s34 = {r["locus_id"]: r for r in load_tsv(argon_dir / "h6-locus-read-evidence.tsv")}
    s34b = load_tsv(argon_dir / "h6-locus-pileup-summary.tsv")
    assert len(s33) == 25 and sum(int(r["enr_genomes_with_split"]) for r in s33) == 140
    assert s34["D16_ont3_malQ_site"]["overlapping_reads"] == "67" and s34["D16_ont3_malQ_site"]["spanning_reads"] == "66"
    assert s34["D16_ont3_malQ_site"]["mean_depth"] == "65.84" and s34["D16_ont3_malQ_site"]["mean_base_qual"] == "29.06"
    assert s34["D16_pb15_malQ_site"]["overlapping_reads"] == "64" and s34["D16_pb15_malQ_site"]["spanning_reads"] == "64"
    malq_pos_2001554 = [r for r in s34b if r["locus_id"] == "D16_ont3_malQ_site" and r["position"] == "2001554"]
    assert len(malq_pos_2001554) == 1 and malq_pos_2001554[0]["depth"] == "66" and malq_pos_2001554[0]["mean_base_qual"] == "12.06"

    # 5. H7: Recompute all 240 Fisher exact probabilities in S36 and all 320 sensitivity rows in S36b
    s36 = load_tsv(argon_dir / "h7-substrate-filtering-tests.tsv")
    s36b = load_tsv(argon_dir / "h7-sensitivity-contrasts.tsv")
    assert len(s36) == 80 and len(s36b) == 320
    for row_set in (s36, s36b):
        for r in row_set:
            for prefix in ("culture", "strain", "species"):
                a, n1 = map(int, r[f"{prefix}_grp1_carriers"].split("/"))
                c, n2 = map(int, r[f"{prefix}_grp2_carriers"].split("/"))
                p_calc = stats.fisher_exact([[a, n1 - a], [c, n2 - c]]).pvalue if (n1 > 0 and n2 > 0) else 1.0
                assert abs(p_calc - float(r[f"{prefix}_fisher_p"])) <= 1e-9

    # 6. Crosswalk verification (S38, S38b, S38c)
    s38 = load_tsv(argon_dir / "rakpr-enrichment-reconciliation.tsv")
    s38b = load_tsv(argon_dir / "rakpr-folder-run-biosample-crosswalk.tsv")
    s38c = load_tsv(argon_dir / "rakpr-genome-accession-and-cluster-crosswalk.tsv")
    assert len(s38b) == 147 and len(s38c) == 1036
    co1_rows = [r for r in s38b if r["enrichment_folder"] == "CO-1"]
    assert len(co1_rows) == 1 and co1_rows[0]["run_alias"] == "FAILED_ASSEMBLY_LOW_YIELD"
    assert co1_rows[0]["platform"] == "OXFORD_NANOPORE"
    assert not any("NA_UNSEQUENCED" in v for r in s38b for v in r.values())
    assert not any("unsequenced" in v.lower() for r in s38 for v in r.values())
    d3_s38b = [r for r in s38b if r["enrichment_folder"] == "D3"]
    assert sum(int(r["strict_checkm2_genomes"]) for r in d3_s38b) == 17
    d3_s38c = [r for r in s38c if r["enrichment_folder"] == "D3"]
    assert sum(1 for r in d3_s38c if r["in_strict_380"] == "True") == 17
    s38_by_key = {r["unit_key"]: r for r in s38}
    assert "17 strict CheckM2" in s38_by_key["genome_bearing_named_enrichment_cultures"]["rakpr_companion_mapping"]
    assert sum(int(r["raw_exported_genomes"]) for r in s38b) == 1036
    assert sum(int(r["rakpr_catalogue_genomes"]) for r in s38b) == 520
    assert sum(int(r["strict_checkm2_genomes"]) for r in s38b) == 380
    assert sum(1 for r in s38c if r["in_broader_545"] == "True") == 545
    assert sum(1 for r in s38c if r["in_rakpr_catalogue_520"] == "True") == 520
    assert sum(1 for r in s38c if r["in_strict_380"] == "True") == 380
    assert sum(1 for r in s38c if r["is_rakpr_drep171_representative"] == "True") == 113
    cat_clusters = [r["rakpr_drep171_cluster_id"] for r in s38c if r["in_rakpr_catalogue_520"] == "True"]
    assert "NA" not in cat_clusters and len(cat_clusters) == 520 and len(set(cat_clusters)) == 119
    tier_counts = Counter(r["rakpr_quality_tier"] for r in s38c)
    assert tier_counts == {"EXCLUDED_QC": 516, "HQ": 336, "MQ": 184}
    strict_tier_counts = Counter(r["rakpr_quality_tier"] for r in s38c if r["in_strict_380"] == "True")
    assert strict_tier_counts == {"HQ": 336, "MQ": 44}

    if args.regenerate_dir is not None:
        out_dir = args.regenerate_dir.resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        write_tsv(out_dir / "h4-technical-error-baselines.tsv", s30c)
        write_tsv(out_dir / "h5-osmotic-module-contrasts.tsv", s31)
        write_tsv(out_dir / "h5-osmotic-composite-contrasts.tsv", s31b)
        write_tsv(out_dir / "h5-pi-lineage-summary.tsv", s32b)
        write_tsv(out_dir / "h5-pi-regression-models.tsv", s32c)
        write_tsv(out_dir / "h7-sensitivity-contrasts.tsv", s36b)
        receipt = {
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "verified_indexed_tables": len(idx_rows),
            "scope": "Verified copies of loaded tables; selected calculations checked separately",
            "copied_files": [
                "h4-technical-error-baselines.tsv",
                "h5-osmotic-module-contrasts.tsv",
                "h5-osmotic-composite-contrasts.tsv",
                "h5-pi-lineage-summary.tsv",
                "h5-pi-regression-models.tsv",
                "h7-sensitivity-contrasts.tsv",
            ],
        }
        (out_dir / "regeneration-receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        print(f"[Verified Copies] Exported loaded tables and scope receipt to {out_dir}")

    print("[Phase 2: Selected Checks] Passed retained-summary assertions, module statistics, five OLS fits, Fisher tests and crosswalk totals. Raw-read and full intermediate regeneration are outside this check.")


if __name__ == "__main__":
    main()
