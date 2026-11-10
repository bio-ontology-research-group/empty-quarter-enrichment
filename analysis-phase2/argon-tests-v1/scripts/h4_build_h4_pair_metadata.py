#!/usr/bin/env python3
"""Build pair metadata and technical error baselines for H4 evaluation.

Classifies all pairs within the 58 multi-genome strict ANI99.9 strain clusters into:
- L1: 32 within-folder ONT/PacBio pairs (same culture, same library folder, different platform)
- L2: 18 between-folder same-culture resequencing pairs (same named culture, independent sequencing folder)
- L3: 304 cross-culture same-substrate pairs
- L4: 714 cross-culture different-substrate pairs
(L3 + L4 = 1,018 cross-culture pairs)

Also collapses pairwise comparisons to the independent biological unit:
- Lineage-by-independent-culture contrasts across the 50 multi-culture clusters (757 total contrasts).

Emits:
- pair_metadata.tsv
- technical_error_baselines.tsv
- cluster_summary.tsv
"""
import sys
import os
import csv
import json
import statistics
import math
from pathlib import Path
from collections import defaultdict, Counter

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
ANALYSIS_DIR = REPO_ROOT / "enrichment-paper/review-loop-20261013/analysis"

def load_tsv(path):
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def main():
    print("=== Building H4 Pair Metadata and Technical Baselines ===")
    inv_path = ANALYSIS_DIR / "bakta-cohort-v1/genome-inventory.tsv"
    overlay_path = ANALYSIS_DIR / "author-culture-overlay.tsv"
    media_path = ANALYSIS_DIR / "media-recipes-corrected.tsv"
    lineages_path = ANALYSIS_DIR / "bakta-lineage-units.tsv"
    skani_path = ANALYSIS_DIR / "bakta-skani-v1/pairs.tsv"
    depth_path = REPO_ROOT / "enrichment-paper/argon-tests-20261014/H1/corrected-genome-assembly-depth.tsv"
    depth_orig_path = ANALYSIS_DIR / "assembly-source-audit-v1/genome-assembly-depth.tsv"

    inv = {r["mag_id"]: r for r in load_tsv(inv_path)}
    overlay = {r["sample"]: r["culture_id"] for r in load_tsv(overlay_path)}
    media_rows = load_tsv(media_path)
    sample_to_media = {r["sample"]: r for r in media_rows if r.get("cohort") == "current139"}
    lineages = load_tsv(lineages_path)
    skani_pairs = load_tsv(skani_path)

    # Depth lookups
    depth_corrected = {}
    if depth_path.exists():
        for r in load_tsv(depth_path):
            depth_corrected[r["mag_id"]] = float(r["weighted_mean_depth"])
    
    depth_orig = {}
    for r in load_tsv(depth_orig_path):
        val = r.get("weighted_mean_depth", "").strip()
        if val:
            try:
                depth_orig[r["mag_id"]] = float(val)
            except ValueError:
                pass

    strict_mags = {m for m, r in inv.items() if float(r["completeness"]) > 90.0 and float(r["contamination"]) < 5.0}
    ani999_reps = {r["genome"]: r["representative"] for r in lineages if r["cohort"] == "primary" and r["ani_threshold"] == "99.9"}
    ani95_reps = {r["genome"]: r["representative"] for r in lineages if r["cohort"] == "primary" and r["ani_threshold"] == "95"}

    # Map pairs
    skani_keys = list(skani_pairs[0].keys())
    pair_stats = {}
    for r in skani_pairs:
        g1, g2 = r[skani_keys[0]], r[skani_keys[1]]
        if "/" in g1:
            g1 = Path(g1).stem
            g2 = Path(g2).stem
        if g1 in strict_mags and g2 in strict_mags:
            ani = float(r[skani_keys[2]])
            af1 = float(r[skani_keys[3]])
            af2 = float(r[skani_keys[4]])
            pair_stats[(min(g1, g2), max(g1, g2))] = (ani, min(af1, af2), max(af1, af2), af1, af2)

    pair_rows = []
    pairs_by_cat = defaultdict(list)

    for (g1, g2), (ani, min_af, max_af, af1, af2) in sorted(pair_stats.items()):
        rep999_1 = ani999_reps.get(g1)
        rep999_2 = ani999_reps.get(g2)
        if not rep999_1 or rep999_1 != rep999_2:
            continue
        
        rep = rep999_1
        r1, r2 = inv[g1], inv[g2]
        s1, s2 = r1["sample_id"], r2["sample_id"]
        c1, c2 = overlay.get(s1, s1), overlay.get(s2, s2)
        bp1, bp2 = int(r1["genome_bp"]), int(r2["genome_bp"])
        sz_diff = abs(bp1 - bp2)
        unaligned_kb = (100.0 - min_af) * 0.01 * max(bp1, bp2) / 1000.0

        d1 = depth_corrected.get(g1, depth_orig.get(g1, 0.0))
        d2 = depth_corrected.get(g2, depth_orig.get(g2, 0.0))

        if s1 == s2:
            cat = "L1_within_folder_ONT_PB"
        elif c1 == c2:
            cat = "L2_between_folder_same_culture_reseq"
        else:
            sub1 = sample_to_media.get(s1, {}).get("recorded_substrates", "unknown")
            sub2 = sample_to_media.get(s2, {}).get("recorded_substrates", "unknown")
            if sub1 == sub2 and sub1 != "unknown":
                cat = "L3_cross_culture_same_substrate"
            else:
                cat = "L4_cross_culture_diff_substrate"

        pairs_by_cat[cat].append((g1, g2, sz_diff, min_af, unaligned_kb))

        pair_rows.append({
            "genome_1": g1,
            "genome_2": g2,
            "ani99_9_representative": rep,
            "species_95_representative": ani95_reps.get(g1, ""),
            "taxonomy": r1["classification"],
            "category": cat,
            "sample_1": s1,
            "sample_2": s2,
            "culture_1": c1,
            "culture_2": c2,
            "is_independent_culture": (c1 != c2),
            "platform_1": r1["platform"],
            "platform_2": r2["platform"],
            "contigs_1": int(r1["contigs"]),
            "contigs_2": int(r2["contigs"]),
            "bp_1": bp1,
            "bp_2": bp2,
            "size_diff_bp": sz_diff,
            "size_diff_kb": round(sz_diff / 1000.0, 2),
            "ani": ani,
            "min_align_fraction": min_af,
            "max_align_fraction": max_af,
            "unaligned_kb": round(unaligned_kb, 2),
            "depth_1": round(d1, 2),
            "depth_2": round(d2, 2),
            "min_depth": round(min(d1, d2), 2),
            "diff_gt_20kb": sz_diff >= 20000,
            "diff_gt_50kb": sz_diff >= 50000,
            "diff_gt_100kb": sz_diff >= 100000,
        })

    # Save pair_metadata.tsv
    pair_meta_path = SCRIPT_DIR / "pair_metadata.tsv"
    with open(pair_meta_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(pair_rows)
    print(f"Wrote {len(pair_rows)} rows to {pair_meta_path}")

    # Technical Error Baselines
    tech_baselines = []
    for cat in ["L1_within_folder_ONT_PB", "L2_between_folder_same_culture_reseq", "L3_cross_culture_same_substrate", "L4_cross_culture_diff_substrate", "L3_L4_cross_culture_combined"]:
        if cat == "L3_L4_cross_culture_combined":
            items = pairs_by_cat["L3_cross_culture_same_substrate"] + pairs_by_cat["L4_cross_culture_diff_substrate"]
        else:
            items = pairs_by_cat[cat]
        
        n = len(items)
        if n == 0:
            continue
        sz_diffs = [x[2] for x in items]
        afs = [x[3] for x in items]
        unals = [x[4] for x in items]

        gt20 = sum(1 for s in sz_diffs if s >= 20000)
        gt50 = sum(1 for s in sz_diffs if s >= 50000)
        gt100 = sum(1 for s in sz_diffs if s >= 100000)

        tech_baselines.append({
            "category": cat,
            "pair_count": n,
            "median_size_diff_kb": round(statistics.median(sz_diffs) / 1000.0, 2),
            "mean_size_diff_kb": round(statistics.mean(sz_diffs) / 1000.0, 2),
            "max_size_diff_kb": round(max(sz_diffs) / 1000.0, 2),
            "median_min_af_pct": round(statistics.median(afs), 2),
            "median_unaligned_kb": round(statistics.median(unals), 2),
            "pairs_gt_20kb": gt20,
            "fraction_gt_20kb": round(gt20 / n, 4),
            "pairs_gt_50kb": gt50,
            "fraction_gt_50kb": round(gt50 / n, 4),
            "pairs_gt_100kb": gt100,
            "fraction_gt_100kb": round(gt100 / n, 4),
        })

    tech_path = SCRIPT_DIR / "technical_error_baselines.tsv"
    with open(tech_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(tech_baselines[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(tech_baselines)
    print(f"Wrote {len(tech_baselines)} rows to {tech_path}")

    # Cluster-level summaries (Independent Biological Units)
    cluster_to_mags = defaultdict(list)
    for g in strict_mags:
        rep = ani999_reps.get(g)
        if rep:
            cluster_to_mags[rep].append(g)

    cluster_summaries = []
    for rep, members in sorted(cluster_to_mags.items()):
        if len(members) <= 1:
            continue
        tax = inv[rep]["classification"]
        species_name = tax.split(";")[-1].replace("s__", "")
        cultures = sorted(list({overlay.get(inv[m]["sample_id"], inv[m]["sample_id"]) for m in members}))
        n_cultures = len(cultures)
        n_contrasts = n_cultures * (n_cultures - 1) // 2

        # Cluster-level size ranges
        sizes = [int(inv[m]["genome_bp"]) for m in members]
        max_size_diff = max(sizes) - min(sizes)
        contigs_list = [int(inv[m]["contigs"]) for m in members]
        max_contigs = max(contigs_list)
        min_contigs = min(contigs_list)

        # Cross-culture pairs for this cluster
        c_pairs = [p for p in pair_rows if p["ani99_9_representative"] == rep and p["is_independent_culture"]]
        n_cc_pairs = len(c_pairs)
        n_cc_gt100 = sum(1 for p in c_pairs if p["diff_gt_100kb"])
        n_cc_gt20 = sum(1 for p in c_pairs if p["diff_gt_20kb"])

        cluster_summaries.append({
            "ani99_9_representative": rep,
            "species_name": species_name,
            "taxonomy": tax,
            "strict_genome_count": len(members),
            "independent_culture_count": n_cultures,
            "independent_culture_contrasts": n_contrasts,
            "cross_culture_pairs": n_cc_pairs,
            "cross_culture_pairs_gt_20kb": n_cc_gt20,
            "cross_culture_pairs_gt_100kb": n_cc_gt100,
            "min_genome_bp": min(sizes),
            "max_genome_bp": max(sizes),
            "max_genome_diff_kb": round(max_size_diff / 1000.0, 2),
            "min_contigs": min_contigs,
            "max_contigs": max_contigs,
            "has_fragmented_member": max_contigs >= 10,
            "cultures": ";".join(cultures),
        })

    cluster_path = SCRIPT_DIR / "cluster_summary.tsv"
    with open(cluster_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(cluster_summaries[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(cluster_summaries)
    print(f"Wrote {len(cluster_summaries)} rows to {cluster_path}")

    print("\nSummary of Technical Baselines:")
    for b in tech_baselines:
        print(f"  {b['category']:36s}: n={b['pair_count']:4d} | median_diff={b['median_size_diff_kb']:6.1f} kb | >100kb={b['pairs_gt_100kb']:3d}/{b['pair_count']} ({b['fraction_gt_100kb']*100:5.1f}%)")

if __name__ == "__main__":
    main()
