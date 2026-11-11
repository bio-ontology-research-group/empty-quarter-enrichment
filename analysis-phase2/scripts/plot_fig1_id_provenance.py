#!/usr/bin/env python3
"""
Generate Figure 1: Dataset architecture, identifier reconciliation tree ("ID tree"),
cross-culture clonal strain sharing, and within-cluster assembly span accounting.
Outputs:
  - publication-figures/id-provenance-tree.pdf
  - publication-figures/id-provenance-tree.png
"""
import os
import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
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


def load_tsv(rel_path: str):
    with open(BASE / rel_path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draw_box(ax, x, y, w, h, title, lines, facecolor="#f8fafc", edgecolor="#334155",
             title_bg=None, title_color="#0f172a", body_color="#1e293b", lw=1.2,
             title_fs=8.2, body_fs=7.2, pad=0.012):
    """Draw a rounded card box with an optional header band and body lines."""
    box = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle=f"round,pad=0.0,rounding_size={pad}",
        facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, zorder=3
    )
    ax.add_patch(box)
    if title_bg:
        header_h = min(h * 0.34, 0.048)
        hdr = FancyBboxPatch(
            (x - w / 2, y + h / 2 - header_h), w, header_h,
            boxstyle=f"round,pad=0.0,rounding_size={pad}",
            facecolor=title_bg, edgecolor=edgecolor, linewidth=lw * 0.8, zorder=3.5
        )
        ax.add_patch(hdr)
        ax.text(
            x, y + h / 2 - header_h / 2, title,
            ha="center", va="center", fontsize=title_fs, fontweight="bold",
            color=title_color, zorder=4
        )
        body_y_top = y + h / 2 - header_h - 0.008
        body_y_bot = y - h / 2 + 0.008
        body_center = (body_y_top + body_y_bot) / 2
    else:
        ax.text(
            x, y + h * 0.23, title,
            ha="center", va="center", fontsize=title_fs, fontweight="bold",
            color=title_color, zorder=4
        )
        body_center = y - h * 0.14

    if lines:
        text_str = "\n".join(lines)
        ax.text(
            x, body_center, text_str,
            ha="center", va="center", fontsize=body_fs, color=body_color,
            linespacing=1.24, zorder=4
        )


def connect_v(ax, x1, y1, x2, y2, color="#475569", lw=1.25, style="-"):
    """Draw an orthogonal vertical connector with arrow head at (x2, y2)."""
    mid_y = (y1 + y2) / 2
    if abs(x1 - x2) < 1e-4:
        ax.annotate(
            "", xy=(x2, y2), xytext=(x1, y1),
            arrowprops=dict(arrowstyle="-|>,head_width=0.30,head_length=0.42",
                            color=color, lw=lw, linestyle=style),
            zorder=2
        )
    else:
        ax.plot([x1, x1, x2], [y1, mid_y, mid_y], color=color, lw=lw, linestyle=style, zorder=2)
        ax.annotate(
            "", xy=(x2, y2), xytext=(x2, mid_y),
            arrowprops=dict(arrowstyle="-|>,head_width=0.30,head_length=0.42",
                            color=color, lw=lw, linestyle=style),
            zorder=2
        )


def build_figure_1():
    s16 = load_tsv("analysis-20261013/author-culture-overlay.tsv")
    s7 = load_tsv("analysis-20261013/recovery-breadth-v1/cross-folder-components.tsv")
    s30 = load_tsv("analysis-phase2/argon-tests-v1/h4-whole-assembly-validation.tsv")
    s30c = load_tsv("analysis-phase2/argon-tests-v1/h4-technical-error-baselines.tsv")
    s35b = load_tsv("analysis-phase2/argon-tests-v1/h7-culture-inventory-canonical.tsv")

    folder_to_culture = {r["sample"]: r["culture_id"] for r in s16}
    cult_to_class = {r["culture_id"]: r["substrate_class"] for r in s35b}

    fig = plt.figure(figsize=(14.4, 10.6))

    # =========================================================================
    # PANEL A: DATASET ARCHITECTURE & IDENTIFIER RECONCILIATION TREE ("ID TREE")
    # =========================================================================
    ax_a = fig.add_axes([0.012, 0.505, 0.976, 0.455])
    ax_a.set_xlim(0, 1)
    ax_a.set_ylim(0, 1)
    ax_a.axis("off")
    ax_a.set_title(
        "A  Dataset provenance and identifier reconciliation hierarchy across ENA PRJEB111735, the companion RAK-PR catalogue and this study",
        loc="left", fontweight="bold", fontsize=10.5, pad=6
    )

    tier_labels = [
        (0.90, "1. Field sites\n& cultures"),
        (0.69, "2. Sequencing\nfolders & runs"),
        (0.48, "3. Exported bins\n& quality screens"),
        (0.27, "4. Cross-paper\nID crosswalk"),
        (0.08, "5. Direct skani\nlineage tiers"),
    ]
    for ty, tlab in tier_labels:
        ax_a.text(
            0.004, ty, tlab, ha="left", va="center", fontsize=7.6,
            fontweight="bold", color="#334155",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#f1f5f9", edgecolor="#cbd5e1", lw=0.8)
        )

    # Row 1 (y=0.90): Site 41 / Site 60 / Culture Namespace
    draw_box(
        ax_a, 0.235, 0.90, 0.27, 0.145,
        "Site 41 Inocula (Trip 1, Mar 2023)",
        [
            "29 folders (27 main ONT + 2 pilot D1, D3)",
            "27 recorded & 27 merged cultures",
            "119 exported bins → 51 primary screen (64 RAK-PR)"
        ],
        facecolor="#eff6ff", edgecolor="#1d4ed8", title_bg="#dbeafe", title_color="#1e3a8a"
    )
    draw_box(
        ax_a, 0.555, 0.90, 0.30, 0.145,
        "Site 60 Inocula (Trip 1, Mar 2023)",
        [
            "110 folders (96 main ONT + 13 pilot + 1 negative CO-1)",
            "99 recorded → 97 merged cultures (incl. 4 composite LB)",
            "917 exported bins → 329 primary screen (456 RAK-PR)"
        ],
        facecolor="#ecfdf5", edgecolor="#047857", title_bg="#d1fae5", title_color="#065f46"
    )
    draw_box(
        ax_a, 0.865, 0.90, 0.24, 0.145,
        "Culture Namespace Reconciliation (S16, S35b)",
        [
            "139 folders → 126 recorded names (13 pilot repeats)",
            "Slash-alias merges: D15/C-10 (60-Glu-RG ↔ 60-Glu-R/G)",
            "& D16/C-28 (60-Star-RG ↔ 60-Star-R/G) → 124 merged"
        ],
        facecolor="#fffbeb", edgecolor="#b45309", title_bg="#fef3c7", title_color="#78350f"
    )
    ax_a.annotate(
        "", xy=(0.745, 0.90), xytext=(0.705, 0.90),
        arrowprops=dict(arrowstyle="-|>,head_width=0.3,head_length=0.4", color="#b45309", lw=1.2)
    )

    # Row 2 (y=0.69): Two-stage sequencing folders & ENA assemblies
    draw_box(
        ax_a, 0.245, 0.69, 0.29, 0.145,
        "Main Stage: 123 ONT Folders (123 runs)",
        [
            "PromethION R10.4.1 (SQK-RBK114-96, Dorado SUP)",
            "Flye v2.9.5-b1801 (--nano-hq --meta) + MetaBAT2 v2.15",
            "122 genome-yielding folders + 1 unbinned (Ht-29; rescued by D3)"
        ],
        facecolor="#f8fafc", edgecolor="#334155", title_bg="#e2e8f0"
    )
    draw_box(
        ax_a, 0.565, 0.69, 0.29, 0.145,
        "Pilot Stage: 15 Resequenced Folders (23 runs)",
        [
            "15 ONT PromethION (SQK-NBD114-24) + 8 paired PacBio Revio HiFi",
            "(D3, D8, D9, D11, D13, D16, D21, D23; Flye v2.9.1-b1781)",
            "Shared culture BioSamples (ERS29724692–ERS29724815)"
        ],
        facecolor="#f8fafc", edgecolor="#334155", title_bg="#e2e8f0"
    )
    draw_box(
        ax_a, 0.865, 0.69, 0.24, 0.145,
        "ENA Study PRJEB111735 (S38b)",
        [
            "139 folders total (incl. read-negative CO-1 / 60-CO-A)",
            "146 sequencing runs across 124 culture BioSamples",
            "138 primary assemblies (ERZ29108505–ERZ29140176)"
        ],
        facecolor="#f5f3ff", edgecolor="#6d28d9", title_bg="#ede9fe", title_color="#4c1d95"
    )

    connect_v(ax_a, 0.235, 0.827, 0.245, 0.763, color="#1d4ed8")
    connect_v(ax_a, 0.555, 0.827, 0.565, 0.763, color="#047857")
    connect_v(ax_a, 0.865, 0.827, 0.865, 0.763, color="#b45309")

    # Row 3 (y=0.48): 1,036 exported bins -> Broader 545 -> RAK-PR 520 & Primary 380
    draw_box(
        ax_a, 0.21, 0.48, 0.22, 0.145,
        "1,036 Exported Genome Bins",
        [
            "966 ONT + 70 PacBio HiFi records",
            "2,721,839 Bakta v1.12.0 CDSs",
            "872 CheckM2 v1.0.2 QC rows (-D23_pb.5)"
        ],
        facecolor="#f8fafc", edgecolor="#334155", title_bg="#e2e8f0"
    )
    draw_box(
        ax_a, 0.45, 0.48, 0.22, 0.145,
        "Broader Screen: 545 Genomes",
        [
            "CheckM2 ≥50% comp, ≤10% contam",
            "Sensitivity functional cohort",
            "125 skani 95% ANI species clusters"
        ],
        facecolor="#f1f5f9", edgecolor="#475569", title_bg="#e2e8f0"
    )
    draw_box(
        ax_a, 0.695, 0.48, 0.23, 0.145,
        "Companion RAK-PR: 520 Genomes",
        [
            "CheckM2 ≥50% & BUSCO v5.8.3 ≥50%",
            "336 HQ + 4 NC + 180 MQ (ERZ29140560–1078)",
            "108 dRep reps in 171-species joint catalogue"
        ],
        facecolor="#fdf2f8", edgecolor="#be185d", title_bg="#fce7f3", title_color="#831843"
    )
    draw_box(
        ax_a, 0.905, 0.48, 0.16, 0.145,
        "Primary Screen: 380",
        [
            "CheckM2 >90% comp,",
            "<5% contam (355 ONT,",
            "25 HiFi; 117 folders)"
        ],
        facecolor="#ecfdf5", edgecolor="#047857", title_bg="#a7f3d0", title_color="#064e3b", lw=1.6
    )

    connect_v(ax_a, 0.245, 0.617, 0.21, 0.553, color="#334155")
    connect_v(ax_a, 0.565, 0.617, 0.21, 0.553, color="#334155")
    ax_a.annotate("", xy=(0.34, 0.48), xytext=(0.32, 0.48),
                  arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.38", color="#334155", lw=1.2))
    ax_a.annotate("", xy=(0.58, 0.48), xytext=(0.56, 0.48),
                  arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.38", color="#be185d", lw=1.2))
    # Top arch from Broader 545 to Primary 380
    ax_a.plot([0.45, 0.45, 0.905], [0.553, 0.578, 0.578], color="#047857", lw=1.2, zorder=2)
    ax_a.annotate("", xy=(0.905, 0.553), xytext=(0.905, 0.578),
                  arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.38", color="#047857", lw=1.2), zorder=2)

    # Row 4 (y=0.27): Cross-Catalogue ID Reconciliation Bridge
    draw_box(
        ax_a, 0.545, 0.27, 0.85, 0.115,
        "Exact Identifier & Quality-Tier Crosswalk: Primary 380 vs. Companion RAK-PR 520 (Supplementary Tables S38 & S38c)",
        [
            "380 Primary Genomes = 336 MIMAG High-Quality (HQ) + 4 Near-Complete (NC) + 40 Medium-Quality (MQ with CheckM2 >90% comp, <5% contam, BUSCO <90%)",
            "Identifier join: 375 exact 1:1 ID strings + 5 single-bin '.1' suffix aliases (CO-7↔CO-7.1, Ht-24↔Ht-24.1, Ht-35↔Ht-35.1, NaB-5↔NaB-5.1, NaB-P-2↔NaB-P-2.1)"
        ],
        facecolor="#f8fafc", edgecolor="#0f766e", title_bg="#ccfbf1", title_color="#115e59", lw=1.3
    )
    connect_v(ax_a, 0.695, 0.407, 0.695, 0.328, color="#be185d")
    connect_v(ax_a, 0.905, 0.407, 0.86, 0.328, color="#047857")

    # Row 5 (y=0.08): Direct skani v0.3.1 lineage units
    draw_box(
        ax_a, 0.22, 0.08, 0.22, 0.13,
        "169 Clonal Components",
        [
            "≥99.99% ANI, ≥90% AF (S7)",
            "45 multi-folder (up to 15 folders)",
            "19 span Sites 41 & 60"
        ],
        facecolor="#eff6ff", edgecolor="#1d4ed8", title_bg="#dbeafe", title_color="#1e3a8a"
    )
    draw_box(
        ax_a, 0.46, 0.08, 0.22, 0.13,
        "140 Strain Clusters (99.9% ANI)",
        [
            "58 multi-genome (298 bins; S30b)",
            "59 Site-60 recovery units (S8)",
            "109 clusters at 99% ANI (S6)"
        ],
        facecolor="#eff6ff", edgecolor="#1d4ed8", title_bg="#dbeafe", title_color="#1e3a8a"
    )
    draw_box(
        ax_a, 0.70, 0.08, 0.22, 0.13,
        "93 Species Clusters (95% ANI)",
        [
            "67 named GTDB R226 species",
            "26 unassigned species (S10)",
            "3 unassigned genera"
        ],
        facecolor="#fdf2f8", edgecolor="#be185d", title_bg="#fbcfe8", title_color="#831843", lw=1.4
    )
    draw_box(
        ax_a, 0.905, 0.08, 0.16, 0.13,
        "Reference Panels & Loci",
        [
            "131 NCBI references (S17)",
            "C-27.9 193.4-kb replicon",
            "D16_ont.3 / D16_pb.20"
        ],
        facecolor="#fff7ed", edgecolor="#c2410c", title_bg="#ffedd5", title_color="#7c2d12"
    )

    for tx in [0.22, 0.46, 0.70, 0.905]:
        connect_v(ax_a, tx, 0.212, tx, 0.145, color="#0f766e")

    # =========================================================================
    # PANEL B: NAMED CLONAL STRAIN SHARING ACROSS SITES & SELECTIVE REGIMES
    # =========================================================================
    ax_b = fig.add_axes([0.235, 0.055, 0.265, 0.39])

    s7_sorted = sorted(s7, key=lambda r: (int(r["folders"]), int(r["recorded_names"]), r["component"]), reverse=True)
    top_comps = s7_sorted[:13]
    focal_ids = ["D23_ont.3", "C-13.2", "C-21.1", "C-27.12"]
    for fid in focal_ids:
        row = next(r for r in s7 if r["component"] == fid)
        if row not in top_comps:
            top_comps.append(row)

    top_comps = top_comps[::-1]
    y_pos = np.arange(len(top_comps))

    labels_b = []
    s60_counts = []
    s41_counts = []
    rec_names_counts = []
    regime_flags = []

    focal_highlight_notes = {
        "D23_ont.3": "Prescottella sp. (MO-5.3; M00569)",
        "C-13.2": "Sphingomonas sp. (C-27.9 replicon)",
        "C-21.1": "Oceanipulchritudinaceae (D16_ont.3)",
        "C-27.12": "Chitinophagaceae (D13_ont.19)",
    }

    for r in top_comps:
        cid = r["component"]
        samples = json.loads(r["samples"])
        taxa_raw = json.loads(r["taxa"])[0].split(";")
        genus = taxa_raw[-2].replace("g__", "")
        species = taxa_raw[-1].replace("s__", "")
        if cid in focal_highlight_notes:
            t_label = f"{focal_highlight_notes[cid]} [{cid}]"
        elif species:
            t_label = f"{species} [{cid}]"
        elif genus:
            t_label = f"{genus} sp. [{cid}]"
        else:
            t_label = f"Unassigned [{cid}]"
        labels_b.append(t_label)

        n41, n60 = 0, 0
        reg = [False] * 6  # [Salt, Hydro, OrgAc, Arom, Sacch, Pilot]
        for s in samples:
            cult = folder_to_culture.get(s, "")
            if cult.startswith("41-"):
                n41 += 1
            else:
                n60 += 1
            if s.startswith("D"):
                reg[5] = True
            sclass = cult_to_class.get(cult, "")
            if sclass == "Basal" or s.startswith(("Ht-", "Hp-")):
                reg[0] = True
            elif sclass == "Hydrocarbon" or s.startswith(("CO-", "MO-")):
                reg[1] = True
            if sclass == "Organic_Acid" or s.startswith("NaB"):
                reg[2] = True
            if sclass == "Aromatic" or "-P-" in s or s.startswith("P-"):
                reg[3] = True
            if sclass == "Saccharide" or s.startswith("C-"):
                reg[4] = True

        s60_counts.append(n60)
        s41_counts.append(n41)
        rec_names_counts.append(int(r["recorded_names"]))
        regime_flags.append(reg)

    ax_b.barh(y_pos, s60_counts, color="#0f766e", height=0.68, label="Site 60 folders")
    ax_b.barh(y_pos, s41_counts, left=s60_counts, color="#2563eb", height=0.68, label="Site 41 folders")

    for i, (n60, n41, n_names, reg, r) in enumerate(zip(s60_counts, s41_counts, rec_names_counts, regime_flags, top_comps)):
        tot = n60 + n41
        is_focal = r["component"] in focal_highlight_notes
        txt_col = "#9f1239" if is_focal else "#1e293b"
        ax_b.text(
            tot + 0.25, i, f"{tot} ({n_names} cult.)",
            va="center", ha="left", fontsize=7.0,
            fontweight="bold" if is_focal else "normal", color=txt_col
        )
        for j, active in enumerate(reg):
            dx = 20.3 + j * 0.90
            ax_b.scatter(
                dx, i, s=30 if active else 12,
                color="#0f172a" if active else "#e2e8f0",
                edgecolors="#334155" if active else "#cbd5e1",
                linewidths=0.6, zorder=4
            )

    regime_headers = ["Salt", "Hydro", "OrgAc", "Arom", "Sacch", "Pilot"]
    for j, rh in enumerate(regime_headers):
        dx = 20.3 + j * 0.90
        ax_b.text(dx, len(top_comps) - 0.35, rh, rotation=45, ha="left", va="bottom",
                  fontsize=6.8, fontweight="bold", color="#334155")

    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(labels_b, fontsize=7.4)
    for tick_label, r in zip(ax_b.get_yticklabels(), top_comps):
        if r["component"] in focal_highlight_notes:
            tick_label.set_color("#9f1239")
            tick_label.set_fontweight("bold")

    ax_b.set_xlim(0, 26.0)
    ax_b.set_xticks([0, 3, 6, 9, 12, 15])
    ax_b.set_xlabel("Sequencing folders yielding clonal component (≥99.99% ANI, ≥90% AF)", fontsize=8.2)
    ax_b.text(
        -0.82, 1.08,
        "B  Cross-culture and cross-site clonal strain sharing (45 multi-folder components of 169 total; S7)",
        transform=ax_b.transAxes, ha="left", va="bottom", fontweight="bold", fontsize=9.8
    )
    ax_b.legend(loc="lower right", bbox_to_anchor=(0.74, 0.01), frameon=True, facecolor="white", fontsize=7.2)
    ax_b.spines[["top", "right"]].set_visible(False)

    # =========================================================================
    # PANEL C: WITHIN-CLUSTER SPAN BASELINES (S30c)
    # =========================================================================
    ax_c1 = fig.add_axes([0.695, 0.275, 0.285, 0.17])
    s30c_map = {r["category"]: r for r in s30c}
    cats_c1 = [
        ("Within-folder ONT/PacBio\n(n = 32 pairs)", "L1_within_folder_ONT_PB", "3/32"),
        ("Same-culture resequencing\n(n = 18 pairs)", "L2_between_folder_same_culture_reseq", "4/18"),
        ("Cross-culture, same substrate\n(n = 304 pairs)", "L3_cross_culture_same_substrate", "56/304"),
        ("Cross-culture, diff. substrate\n(n = 714 pairs)", "L4_cross_culture_diff_substrate", "108/714"),
        ("All cross-culture pairs\n(n = 1,018 pairs)", "L3_L4_cross_culture_combined", "164/1,018"),
    ]
    y_c1 = np.arange(len(cats_c1))[::-1]
    pct_100 = [100.0 * float(s30c_map[k]["fraction_gt_100kb"]) for _, k, _ in cats_c1]
    pct_20 = [100.0 * float(s30c_map[k]["fraction_gt_20kb"]) for _, k, _ in cats_c1]

    ax_c1.barh(y_c1 + 0.17, pct_20, height=0.31, color="#94a3b8", label="Span difference ≥ 20 kb")
    ax_c1.barh(y_c1 - 0.17, pct_100, height=0.31, color="#1d4ed8", label="Span difference ≥ 100 kb")

    for yi, p20, p100, (_, k, k_str) in zip(y_c1, pct_20, pct_100, cats_c1):
        n20 = s30c_map[k]["pairs_gt_20kb"]
        n_tot = s30c_map[k]["pair_count"]
        ax_c1.text(p20 + 0.7, yi + 0.17, f"{p20:.1f}% ({n20}/{n_tot})", va="center", fontsize=6.9, color="#475569")
        ax_c1.text(p100 + 0.7, yi - 0.17, f"{p100:.1f}% ({k_str})", va="center", fontsize=7.0, fontweight="bold", color="#1e3a8a")

    ax_c1.axvline(14.0, color="#1d4ed8", ls="--", lw=0.9, alpha=0.7)
    ax_c1.set_yticks(y_c1)
    ax_c1.set_yticklabels([c[0] for c in cats_c1], fontsize=7.2)
    ax_c1.set_xlim(0, 68)
    ax_c1.set_xlabel("Pairwise genome span difference rate within 99.9% ANI clusters (%)", fontsize=8.0)
    ax_c1.text(
        -0.55, 1.06,
        "C  Within-cluster span differences vs. technical baseline (S30c)",
        transform=ax_c1.transAxes, ha="left", va="bottom", fontweight="bold", fontsize=9.8
    )
    ax_c1.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.0)
    ax_c1.spines[["top", "right"]].set_visible(False)

    # =========================================================================
    # PANEL D: WHOLE-ASSEMBLY CONTIG ACCOUNTING (834 rows; S30)
    # =========================================================================
    ax_c2 = fig.add_axes([0.695, 0.055, 0.285, 0.14])
    status_counts = Counter(r["status"] for r in s30)
    low_depth_total = (
        status_counts["LOW_DEPTH_ASSEMBLY_DROPOUT"]
        + status_counts["LOW_DEPTH_ASSEMBLY_FRAGMENTATION"]
        + status_counts["PARTIAL_ASSEMBLY_FRAGMENTATION"]
    )
    status_rows = [
        ("Retained in target MAG bin", status_counts["BINNED_PRESENT"], "#0f766e"),
        ("In target whole assembly\n(unbinned / sibling bin)", status_counts["BINNING_DROPOUT"], "#d97706"),
        ("Low-depth / fragmented in\ntarget whole assembly", low_depth_total, "#6366f1"),
        ("Unaligned to target bin or\nwhole assembly (2 clusters)", status_counts["ASSEMBLY_ABSENT_CANDIDATE"], "#be123c"),
    ]
    y_c2 = np.arange(len(status_rows))[::-1]
    vals_c2 = [v for _, v, _ in status_rows]
    pcts_c2 = [100.0 * v / len(s30) for v in vals_c2]
    cols_c2 = [c for _, _, c in status_rows]

    ax_c2.barh(y_c2, pcts_c2, height=0.58, color=cols_c2)
    for yi, v, p, col in zip(y_c2, vals_c2, pcts_c2, cols_c2):
        ax_c2.text(p + 1.2, yi, f"{v}/834 ({p:.1f}%)", va="center", fontsize=7.3, fontweight="bold", color=col)

    ax_c2.set_yticks(y_c2)
    ax_c2.set_yticklabels([lab for lab, _, _ in status_rows], fontsize=7.2)
    ax_c2.set_xlim(0, 108)
    ax_c2.set_xlabel("Share of 834 contig-comparison rows (≥20 kb across 340 pairs; %)", fontsize=8.0)
    ax_c2.text(
        -0.55, 1.07,
        "D  Whole-assembly contig accounting for within-strain span differences (S30)",
        transform=ax_c2.transAxes, ha="left", va="bottom", fontweight="bold", fontsize=9.8
    )
    ax_c2.spines[["top", "right"]].set_visible(False)

    pdf_path = OUT / "id-provenance-tree.pdf"
    png_path = OUT / "id-provenance-tree.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=240)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


if __name__ == "__main__":
    build_figure_1()
