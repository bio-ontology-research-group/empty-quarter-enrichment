#!/usr/bin/env python3
"""
Generate Figure 2: Maximum-likelihood phylogeny of the 93 species representatives,
GTDB R226 novelty, osmotic-homeostasis repertoire, and clade-conditioned module
and proteome isoelectric point (pI) contrasts across the 26 unassigned species.
Outputs:
  - publication-figures/species-phylogeny.pdf
  - publication-figures/species-phylogeny.png
"""
import os
import csv
import math
from collections import Counter
from pathlib import Path

from Bio import Phylo
import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch, Wedge
import numpy as np

BASE = Path(os.environ.get("EQ_REPO_ROOT", str(Path(__file__).resolve().parents[2])))
OUT = BASE / "publication-figures"
OUT.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Companion paper exact taxonomic colour palette
TAXON_COLORS = {
    "Gammaproteobacteria": "#1F4E9A",
    "Alphaproteobacteria": "#9CC3E6",
    "Bacilli":             "#E8A05C",
    "Clostridia":          "#8C4A1C",
    "Actinomycetota":      "#2A9D6F",
    "Bacteroidota":        "#6A3D9A",
    "Verrucomicrobiota":   "#C77CB0",
    "Spirochaetota":       "#E6C229",
}
NOVEL_SPECIES_COLOR = "#D81B60"
NOVEL_GENUS_COLOR = "#991B1B"


def load_tsv(rel_path: str):
    with open(BASE / rel_path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def parse_gtdb(tax_str: str):
    ranks = {}
    for part in tax_str.split(";"):
        part = part.strip()
        if "__" in part:
            k, v = part.split("__", 1)
            ranks[k] = v.strip()
    return ranks


def taxon_group(ranks: dict) -> str:
    p = ranks.get("p", "")
    c = ranks.get("c", "")
    if p == "Pseudomonadota":
        if c in ("Gammaproteobacteria", "Alphaproteobacteria"):
            return c
    if p == "Bacillota":
        if c == "Bacilli":
            return "Bacilli"
        if c == "Clostridia":
            return "Clostridia"
    if p in TAXON_COLORS:
        return p
    return "Gammaproteobacteria"


def polar_xy(r, theta):
    return r * math.cos(theta), r * math.sin(theta)


def arc_pts(r, theta1, theta2, n=32):
    if abs(theta2 - theta1) < 1e-6:
        return [polar_xy(r, theta1), polar_xy(r, theta2)]
    n_steps = max(4, int(n * abs(theta2 - theta1) / (math.pi / 4)))
    ts = np.linspace(theta1, theta2, n_steps)
    return [(r * math.cos(t), r * math.sin(t)) for t in ts]


def build_figure_2():
    msa_map = load_tsv("analysis-phase2/phylogeny-v1/species93_msa_map.tsv")
    s6 = load_tsv("analysis-20261013/bakta-lineage-units.tsv")
    s10 = load_tsv("analysis-20261013/catalog-audit-v2/unassigned-species-representatives.tsv")
    s16 = load_tsv("analysis-20261013/author-culture-overlay.tsv")
    s18 = load_tsv("analysis-phase2/metabolism-summary-v1/module-matrix.tsv")
    s31 = load_tsv("analysis-phase2/argon-tests-v1/h5-osmotic-module-contrasts.tsv")
    s31b = load_tsv("analysis-phase2/argon-tests-v1/h5-osmotic-composite-contrasts.tsv")
    s32 = load_tsv("analysis-phase2/argon-tests-v1/h5-genome-pi-summary.tsv")
    s32b = load_tsv("analysis-phase2/argon-tests-v1/h5-pi-lineage-summary.tsv")
    s32c = load_tsv("analysis-phase2/argon-tests-v1/h5-pi-regression-models.tsv")

    folder_to_culture = {r["sample"]: r["culture_id"] for r in s16}
    unassigned_26 = {r["mag_id"] for r in s10}

    rep_tax = {}
    rep_group = {}
    rep_novelty = {}
    for r in msa_map:
        rep = r["species_representative"]
        ranks = parse_gtdb(r["gtdb_classification"])
        rep_tax[rep] = ranks
        rep_group[rep] = taxon_group(ranks)
        if rep in unassigned_26:
            rep_novelty[rep] = "genus" if not ranks.get("g", "") else "species"
        else:
            rep_novelty[rep] = "named"

    cluster_s60 = Counter()
    cluster_s41 = Counter()
    for r in s6:
        if r["cohort"] == "primary" and r["ani_threshold"] == "95":
            rep = r["representative"]
            cult = folder_to_culture.get(r["sample"], "")
            if cult.startswith("41-"):
                cluster_s41[rep] += 1
            else:
                cluster_s60[rep] += 1

    synth_mods = {"M00033", "M00555", "OtsAB", "M00565", "TreS"}
    trans_mods = {"KdpABC", "TrkKtr", "ProU", "OpuA", "ProP", "BCCT"}
    rep_synth_cnt = Counter()
    rep_trans_cnt = Counter()
    for r in s18:
        if r["origin"] == "enrichment" and r["threshold_ratio"] == "1.0" and r["complete_upper"] == "True":
            g = r["genome"]
            m = r["module"]
            if m in synth_mods:
                rep_synth_cnt[g] += 1
            elif m in trans_mods:
                rep_trans_cnt[g] += 1

    pi_map = {r["genome"]: float(r["median_pi"]) for r in s32}

    tree_path = BASE / "analysis-phase2/phylogeny-v1/species93_bac120.fasttree.nwk"
    tree = Phylo.read(str(tree_path), "newick")
    tree.root_at_midpoint()
    tree.ladderize()

    terminals = tree.get_terminals()
    n_tips = len(terminals)
    assert n_tips == 93, f"Expected 93 tips, found {n_tips}"

    start_deg = 102.0
    span_deg = 336.0
    tip_angles = {}
    for i, clade in enumerate(terminals):
        deg = start_deg - (i / (n_tips - 1)) * span_deg
        tip_angles[clade] = math.radians(deg)

    node_angles = dict(tip_angles)
    for clade in tree.get_nonterminals(order="postorder"):
        ch = [node_angles[c] for c in clade.clades]
        node_angles[clade] = float(np.mean(ch))

    depths = tree.depths()
    max_depth = max(depths[t] for t in terminals)

    def assign_majority_group(clade):
        tips = clade.get_terminals()
        counts = Counter(rep_group[t.name] for t in tips)
        top_g, top_n = counts.most_common(1)[0]
        return top_g if top_n / len(tips) >= 0.75 else None

    clade_group = {c: assign_majority_group(c) for c in tree.find_clades()}

    # =========================================================================
    # CREATE FIGURE LAYOUT
    # =========================================================================
    fig = plt.figure(figsize=(14.6, 10.2))
    ax_tree = fig.add_axes([0.005, 0.145, 0.515, 0.795])
    ax_leg = fig.add_axes([0.012, 0.012, 0.505, 0.125])
    ax_leg.axis("off")
    ax_b = fig.add_axes([0.665, 0.535, 0.315, 0.39])
    ax_c1 = fig.add_axes([0.575, 0.065, 0.175, 0.365])
    ax_c2 = fig.add_axes([0.825, 0.065, 0.155, 0.365])

    fig.text(
        0.012, 0.958,
        "A  Maximum-likelihood phylogeny of the 93 species representatives (GTDB-Tk bac120)",
        ha="left", va="bottom", fontweight="bold", fontsize=10.0
    )

    # =========================================================================
    # PANEL A: CIRCULAR PHYLOGENY + 5 CONCENTRIC ANNOTATION RINGS
    # =========================================================================
    R_TREE = 0.92
    d_angle = math.radians(span_deg / (n_tips - 1))

    tip_groups = [rep_group[t.name] for t in terminals]
    run_start = 0
    for i in range(1, n_tips + 1):
        if i == n_tips or tip_groups[i] != tip_groups[run_start]:
            grp = tip_groups[run_start]
            if (i - run_start) >= 2:
                th1 = math.degrees(tip_angles[terminals[i - 1]] - d_angle * 0.48)
                th2 = math.degrees(tip_angles[terminals[run_start]] + d_angle * 0.48)
                w = Wedge((0, 0), R_TREE, th1, th2, facecolor=TAXON_COLORS[grp], edgecolor="none", alpha=0.09, zorder=1)
                ax_tree.add_patch(w)
            run_start = i

    radial_segs, radial_cols, radial_lws = [], [], []
    arc_segs, arc_cols, arc_lws = [], [], []

    for parent in tree.get_nonterminals(order="preorder"):
        r_p = (depths[parent] / max_depth) * R_TREE
        ch_angles = [node_angles[c] for c in parent.clades]
        pg = clade_group.get(parent)
        arc_col = TAXON_COLORS[pg] if pg else "#64748b"
        pts = arc_pts(r_p, min(ch_angles), max(ch_angles))
        for a, b in zip(pts[:-1], pts[1:]):
            arc_segs.append([a, b])
            arc_cols.append(arc_col)
            arc_lws.append(1.0)

        for child in parent.clades:
            r_c = R_TREE if child.is_terminal() else (depths[child] / max_depth) * R_TREE
            th_c = node_angles[child]
            cg = clade_group.get(child)
            if child.is_terminal() and rep_novelty[child.name] in ("genus", "species"):
                b_col = NOVEL_GENUS_COLOR if rep_novelty[child.name] == "genus" else NOVEL_SPECIES_COLOR
                b_lw = 1.55
            else:
                b_col = TAXON_COLORS[cg] if cg else "#64748b"
                b_lw = 1.05 if child.is_terminal() else 1.15
            radial_segs.append([polar_xy(r_p, th_c), polar_xy(r_c, th_c)])
            radial_cols.append(b_col)
            radial_lws.append(b_lw)

    ax_tree.add_collection(LineCollection(arc_segs, colors=arc_cols, linewidths=arc_lws, capstyle="round", zorder=2))
    ax_tree.add_collection(LineCollection(radial_segs, colors=radial_cols, linewidths=radial_lws, capstyle="round", zorder=3))

    # Concentric rings geometry
    R1_IN, R1_OUT = 0.945, 0.995   # Ring 1: Taxonomic Class/Phylum
    R2_IN, R2_OUT = 1.010, 1.055   # Ring 2: GTDB R226 Novelty
    R3_IN, R3_OUT = 1.070, 1.115   # Ring 3: Osmotic Module Repertoire Count
    R4_IN, R4_OUT = 1.130, 1.175   # Ring 4: Whole-Proteome Median pI
    R5_IN, R5_MAX = 1.190, 1.320   # Ring 5: Primary-Cohort Genome Count (Site 60 + Site 41)

    cmap_osm = plt.get_cmap("YlGnBu")
    norm_osm = mcolors.Normalize(vmin=0, vmax=8)
    cmap_pi = plt.get_cmap("RdBu_r")
    norm_pi = mcolors.Normalize(vmin=5.6, vmax=7.0)

    max_genomes = max(cluster_s60[t.name] + cluster_s41[t.name] for t in terminals)

    for t in terminals:
        rep = t.name
        th = tip_angles[t]
        th1 = math.degrees(th - d_angle * 0.46)
        th2 = math.degrees(th + d_angle * 0.46)

        col_tax = TAXON_COLORS[rep_group[rep]]
        ax_tree.add_patch(Wedge((0, 0), R1_OUT, th1, th2, width=R1_OUT - R1_IN, facecolor=col_tax, edgecolor="none", zorder=4))

        nov = rep_novelty[rep]
        col_nov = NOVEL_GENUS_COLOR if nov == "genus" else (NOVEL_SPECIES_COLOR if nov == "species" else "#e2e8f0")
        ax_tree.add_patch(Wedge((0, 0), R2_OUT, th1, th2, width=R2_OUT - R2_IN, facecolor=col_nov, edgecolor="none", zorder=4))

        n_osm = rep_synth_cnt[rep] + rep_trans_cnt[rep]
        col_osm = cmap_osm(norm_osm(n_osm))
        ax_tree.add_patch(Wedge((0, 0), R3_OUT, th1, th2, width=R3_OUT - R3_IN, facecolor=col_osm, edgecolor="none", zorder=4))

        pi_val = pi_map.get(rep, 6.45)
        col_pi = cmap_pi(norm_pi(pi_val))
        ax_tree.add_patch(Wedge((0, 0), R4_OUT, th1, th2, width=R4_OUT - R4_IN, facecolor=col_pi, edgecolor="none", zorder=4))

        n60 = cluster_s60[rep]
        n41 = cluster_s41[rep]
        ntot = n60 + n41
        if ntot > 0:
            bar_h = (R5_MAX - R5_IN) * (math.log1p(ntot) / math.log1p(max_genomes))
            h60 = bar_h * (n60 / ntot)
            h41 = bar_h * (n41 / ntot)
            if h60 > 0:
                ax_tree.add_patch(Wedge((0, 0), R5_IN + h60, th1, th2, width=h60, facecolor="#0f766e", edgecolor="none", zorder=4))
            if h41 > 0:
                ax_tree.add_patch(Wedge((0, 0), R5_IN + h60 + h41, th1, th2, width=h41, facecolor="#2563eb", edgecolor="none", zorder=4))

        if nov == "genus":
            tx, ty = polar_xy(R_TREE, th)
            ax_tree.scatter(tx, ty, marker="*", s=70, color="#f59e0b", edgecolors="#7f1d1d", linewidths=0.7, zorder=6)

    gap_rad = math.radians(109.5)
    for r_mid, r_txt in [
        ((R1_IN + R1_OUT) / 2, "1"),
        ((R2_IN + R2_OUT) / 2, "2"),
        ((R3_IN + R3_OUT) / 2, "3"),
        ((R4_IN + R4_OUT) / 2, "4"),
        ((R5_IN + R5_MAX) / 2, "5"),
    ]:
        gx, gy = polar_xy(r_mid, gap_rad)
        ax_tree.text(gx, gy, r_txt, ha="center", va="center", fontsize=6.5, fontweight="bold", color="#0f172a")

    # Horizontal leader-line callouts around the circle (rep_id: (label, color, is_bold, r_elbow, dy_nudge))
    callouts = {
        "MO-5.3":     ("Prescottella sp. (MO-5.3; M00569)", NOVEL_SPECIES_COLOR, True, 1.38, 0.04),
        "D16_pb.20":  ("Demequina sediminis\n(D16_pb.20; split ppgK)", "#0f172a", True, 1.38, 0.03),
        "NaB-G.1":    ("Tissierellales gen. nov.\n(NaB-G.1★; intact kdpABC)", NOVEL_GENUS_COLOR, True, 1.36, 0.05),
        "P-G.22":     ("Aminipila sp.\n(P-G.22; ProU/OpuA)", NOVEL_SPECIES_COLOR, True, 1.35, -0.02),
        "MO-1.4":     ("Lysinibacillus capsici (MO-1.4)", "#334155", False, 1.35, 0.00),
        "Hp-13.1":    ("Virgibacillus salarius (Hp-13.1)", "#334155", False, 1.35, 0.02),
        "D26_ont.1":  ("Bacillus_A paranthracis (D26_ont.1)", "#334155", False, 1.37, -0.03),
        "D3_pb.1":    ("Bacillus_AB sp. (D3_pb.1)", NOVEL_SPECIES_COLOR, False, 1.38, -0.04),
        "D11_pb.4":   ("Salinicola sp. (D11_pb.4)", NOVEL_SPECIES_COLOR, False, 1.37, 0.02),
        "D16_ont.3":  ("Oceanipulchritudinaceae gen. nov.\n(D16_ont.3★; split kdpA)", NOVEL_GENUS_COLOR, True, 1.40, -0.04),
        "D13_ont.19": ("Chitinophagaceae gen. nov.\n(D13_ont.19★)", NOVEL_GENUS_COLOR, True, 1.46, -0.10),
        "C-27.9":     ("Sphingomonas sp.\n(C-27.9; 193.4-kb replicon)", NOVEL_SPECIES_COLOR, True, 1.41, -0.04),
        "C-15.2":     ("Martelella sp. (C-15.2)", NOVEL_SPECIES_COLOR, False, 1.37, 0.00),
        "D14_ont.5":  ("Halomonas sp. (D14_ont.5)", NOVEL_SPECIES_COLOR, False, 1.35, 0.00),
        "Hp-9.1":     ("Marinobacter sp029264995 (Hp-9.1)", "#334155", False, 1.36, -0.02),
        "D23_ont.2":  ("Pseudomonas_E khazarica (D23_ont.2)", "#334155", False, 1.38, 0.03),
    }

    tip_by_name = {t.name: t for t in terminals}
    for rep_id, (lab_txt, lab_col, is_bold, r_elb, dy_nudge) in callouts.items():
        if rep_id not in tip_by_name:
            continue
        t = tip_by_name[rep_id]
        th = tip_angles[t]
        ntot = cluster_s60[rep_id] + cluster_s41[rep_id]
        r_start = R5_IN + (R5_MAX - R5_IN) * (math.log1p(ntot) / math.log1p(max_genomes)) + 0.012
        x0, y0 = polar_xy(r_start, th)
        x1, y1 = polar_xy(r_elb, th)
        y1_adj = y1 + dy_nudge

        deg_norm = math.degrees(th) % 360.0
        is_left = 90.0 < deg_norm <= 270.0
        x2 = x1 - 0.06 if is_left else x1 + 0.06
        ha = "right" if is_left else "left"
        tx = x2 - 0.015 if is_left else x2 + 0.015

        ax_tree.plot([x0, x1, x2], [y0, y1_adj, y1_adj], color=lab_col, lw=0.8, alpha=0.88, zorder=5)
        ax_tree.text(
            tx, y1_adj, lab_txt,
            ha=ha, va="center",
            fontsize=6.5 if not is_bold else 6.8,
            fontweight="bold" if is_bold else "normal",
            color=lab_col, linespacing=1.1, zorder=6
        )

    ax_tree.set_xlim(-2.22, 2.28)
    ax_tree.set_ylim(-1.68, 1.58)
    ax_tree.set_aspect("equal")
    ax_tree.axis("off")

    tax_handles = [
        Patch(facecolor=c, edgecolor="none", label=f"{g} ({sum(1 for t in terminals if rep_group[t.name]==g)})")
        for g, c in TAXON_COLORS.items()
    ]
    leg1 = ax_leg.legend(
        handles=tax_handles, title="Ring 1: Taxonomic clade (n = 93 species clusters)",
        loc="center left", bbox_to_anchor=(0.0, 0.5), ncol=2, frameon=True,
        facecolor="white", edgecolor="#cbd5e1", fontsize=6.7, title_fontsize=7.1
    )
    ax_leg.add_artist(leg1)

    ring_handles = [
        Patch(facecolor=NOVEL_GENUS_COLOR, label="Ring 2: Unassigned genus (3★)"),
        Patch(facecolor=NOVEL_SPECIES_COLOR, label="Ring 2: Unassigned species (23)"),
        Patch(facecolor="#e2e8f0", label="Ring 2: Named GTDB species (67)"),
        Patch(facecolor=cmap_osm(0.75), label="Ring 3: Osmotic modules (0–8 of 11)"),
        Patch(facecolor=cmap_pi(0.25), label="Ring 4: Proteome median pI (5.6–7.0)"),
        Patch(facecolor="#0f766e", label="Ring 5: Genomes (Site 60 / Site 41)"),
    ]
    ax_leg.legend(
        handles=ring_handles, title="Concentric rings 2–5",
        loc="center right", bbox_to_anchor=(1.0, 0.5), ncol=2, frameon=True,
        facecolor="white", edgecolor="#cbd5e1", fontsize=6.6, title_fontsize=7.1
    )

    # =========================================================================
    # PANEL B: CLADE-CONDITIONED OSMOTIC MODULE CONTRASTS (S31, S31b)
    # =========================================================================
    b_rows = []
    short_names = {
        "M00033": "Ectoine synthesis (M00033)",
        "M00555": "Betaine synthesis (M00555)",
        "OtsAB":  "Trehalose synthesis (OtsAB)",
        "M00565": "Trehalose synthesis (M00565)",
        "TreS":   "Trehalose interconv. (TreS)",
        "KdpABC": "K+ uptake ATPase (KdpABC)",
        "TrkKtr": "K+ uptake (Trk/Ktr)",
        "ProU":   "Betaine/Pro ABC (ProU)",
        "OpuA":   "Osmoprotectant ABC (OpuA)",
        "ProP":   "Proline/betaine symp. (ProP)",
        "BCCT":   "BCCT family transporters",
        "M00919": "Ectoine degradation (M00919)",
        "M00975": "Betaine degradation (M00975)",
    }
    cat_colors = {
        "Osmotic Synthesis": "#0284c7",
        "Osmotic Transport": "#0f766e",
        "Osmotic Degradation": "#d97706",
        "Composite": "#6d28d9",
    }
    for r in s31:
        ci_str = r["ci95_t"].strip("[]")
        lo, hi = [float(x) for x in ci_str.split(",")]
        b_rows.append({
            "label": short_names.get(r["module"], r["module"]),
            "cat": r["category"],
            "diff": float(r["mean_diff"]),
            "lo": lo,
            "hi": hi,
            "q": float(r["fdr_bh_q"]),
        })

    comp_labels = {
        "primary_synthesis_modules_1.0": "Composite: Synthesis (5 mod.)",
        "primary_transport_modules_1.0": "Composite: Transport (6 mod.)",
        "primary_net_trans_minus_synth_1.0": "Composite: Transport − Synth.",
        "primary_degradation_modules_1.0": "Composite: Degradation (2 mod.)",
    }
    for r in s31b:
        if r["contrast_name"] in comp_labels:
            b_rows.append({
                "label": comp_labels[r["contrast_name"]],
                "cat": "Composite",
                "diff": float(r["mean_diff"]),
                "lo": float(r["ci95_low"]),
                "hi": float(r["ci95_high"]),
                "q": float(r["q_fdr"]),
            })

    b_rows = b_rows[::-1]
    y_b = np.arange(len(b_rows))

    ax_b.axvline(0.0, color="#334155", lw=1.0, ls="--", zorder=1)
    ax_b.axhline(3.5, color="#cbd5e1", lw=0.9, ls=":", zorder=1)

    for i, row in enumerate(b_rows):
        col = cat_colors[row["cat"]]
        ax_b.plot([row["lo"], row["hi"]], [i, i], color=col, lw=1.6, zorder=2)
        ax_b.scatter(row["diff"], i, s=30, color=col, zorder=3)
        ax_b.text(
            0.70, i, f"Δ={row['diff']:+.2f} (q={row['q']:.2f})",
            va="center", ha="left", fontsize=6.6, color="#334155"
        )

    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([r["label"] for r in b_rows], fontsize=7.1)
    for tick_label, r in zip(ax_b.get_yticklabels(), b_rows):
        if r["cat"] == "Composite":
            tick_label.set_fontweight("bold")
            tick_label.set_color("#4c1d95")

    ax_b.set_xlim(-0.35, 1.18)
    ax_b.set_xticks([-0.3, 0.0, 0.3, 0.6])
    ax_b.set_xlabel("Focal minus reference-panel mean difference (26 panels; 95% CI)", fontsize=8.0)
    ax_b.text(
        -0.46, 1.07,
        "B  Osmotic module contrasts across 26 unassigned species vs. 131 references (S31, S31b)",
        transform=ax_b.transAxes, ha="left", va="bottom", fontweight="bold", fontsize=9.4
    )
    cat_handles = [Patch(facecolor=c, label=k.replace("Osmotic ", "")) for k, c in cat_colors.items()]
    ax_b.legend(
        handles=cat_handles, loc="lower center", bbox_to_anchor=(0.45, 0.99),
        ncol=4, frameon=False, fontsize=6.8, handlelength=1.1, columnspacing=0.9
    )
    ax_b.spines[["top", "right"]].set_visible(False)

    # =========================================================================
    # PANEL C: CORE-ORTHOLOG AND WHOLE-PROTEOME pI CONTRASTS (S32, S32b, S32c)
    # =========================================================================
    focal_pis = []
    ref_pis = []
    cols_c1 = []
    for r in s32b:
        fg = r["focal_genome"]
        f_pi = pi_map[fg]
        diff_pi = float(r["diff_whole_proteome_median_pi"])
        r_pi = f_pi - diff_pi
        focal_pis.append(f_pi)
        ref_pis.append(r_pi)
        cols_c1.append(TAXON_COLORS[rep_group.get(fg, "Gammaproteobacteria")])

    ax_c1.plot([5.5, 7.6], [5.5, 7.6], color="#64748b", ls="--", lw=1.0, label="1:1 identity (ΔpI = 0)")
    ax_c1.scatter(ref_pis, focal_pis, c=cols_c1, s=36, alpha=0.9, edgecolors="#0f172a", linewidths=0.5, zorder=3)

    label_offsets = {
        "C-27.9":    (-0.55, 0.22),
        "D14_ont.5": (0.20, -0.10),
        "D16_ont.3": (0.20, -0.12),
        "P-G.22":    (-0.42, 0.22),
        "NaB-G.1":   (-0.45, 0.08),
    }
    for r, rx, fy in zip(s32b, ref_pis, focal_pis):
        fg = r["focal_genome"]
        if fg in label_offsets:
            dx_off, dy_off = label_offsets[fg]
            ax_c1.annotate(
                fg, xy=(rx, fy), xytext=(rx + dx_off, fy + dy_off),
                fontsize=6.5, fontweight="semibold", color="#0f172a",
                arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.65, shrinkA=0, shrinkB=3),
                zorder=5
            )

    ax_c1.set_xlim(5.52, 7.55)
    ax_c1.set_ylim(5.52, 7.55)
    ax_c1.set_xticks([5.6, 6.0, 6.4, 6.8, 7.2])
    ax_c1.set_yticks([5.6, 6.0, 6.4, 6.8, 7.2])
    ax_c1.set_xlabel("Reference-panel median proteome pI", fontsize=8.0)
    ax_c1.set_ylabel("Focal unassigned-species median pI", fontsize=8.0)
    ax_c1.text(
        -0.16, 1.04,
        "C  Lineage vs. reference pI (S32b)",
        transform=ax_c1.transAxes, ha="left", va="bottom", fontweight="bold", fontsize=9.4
    )
    ax_c1.legend(loc="upper left", frameon=True, facecolor="white", fontsize=6.8)
    ax_c1.spines[["top", "right"]].set_visible(False)

    # C2: Forest plot of the 5 regression models (M1-M5; S32c)
    m_labels = [
        "M1: Core-50 KOs\n(unadjusted, n=26)",
        "M2: Core-50 KOs\n(GC+len adj., n=26)",
        "M3: Strict 1:1 KOs\n(GC+len adj., n=26)",
        "M4: CheckM2 HQ panels\n(≥3 HQ refs, n=24)",
        "M5: Whole proteome\n(903,685 CDSs, n=26)",
    ]
    y_m = np.arange(len(s32c))[::-1]
    ax_c2.axvline(0.0, color="#334155", lw=1.0, ls="--", zorder=1)

    for yi, m_lab, r in zip(y_m, m_labels, s32c):
        est = float(r["intercept_delta_pi"])
        lo = float(r["ci95_lower"])
        hi = float(r["ci95_upper"])
        pval = float(r["p_value"])
        col = "#1d4ed8" if r["model_id"] != "M5" else "#0f766e"
        ax_c2.plot([lo, hi], [yi, yi], color=col, lw=2.0, zorder=2)
        ax_c2.scatter(est, yi, s=40, color=col, zorder=3)
        ax_c2.text(
            0.125, yi, f"{est:+.4f}\n(p={pval:.2f})",
            va="center", ha="left", fontsize=6.5, color="#1e293b"
        )

    ax_c2.set_yticks(y_m)
    ax_c2.set_yticklabels(m_labels, fontsize=6.9)
    ax_c2.set_xlim(-0.14, 0.24)
    ax_c2.set_xticks([-0.10, 0.0, 0.10])
    ax_c2.set_xlabel("Intercept ΔpI (focal − ref., pH units)", fontsize=8.0)
    ax_c2.text(
        -0.42, 1.04,
        "D  ΔpI regression models (S32c)",
        transform=ax_c2.transAxes, ha="left", va="bottom", fontweight="bold", fontsize=9.4
    )
    ax_c2.spines[["top", "right"]].set_visible(False)

    pdf_path = OUT / "species-phylogeny.pdf"
    png_path = OUT / "species-phylogeny.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=240)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


if __name__ == "__main__":
    build_figure_2()
