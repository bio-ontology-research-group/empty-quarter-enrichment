#!/usr/bin/env python3
"""Generate Figure 4 (via plot_fig4_recovery_and_strata) and Supplementary Figures S1 and S2."""
import os
import csv
import sys
from pathlib import Path
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Patch

BASE = Path(os.environ.get("EQ_REPO_ROOT", str(Path(__file__).resolve().parents[2])))
sys.path.insert(0, str(BASE / "analysis-phase2/scripts"))
from plot_fig4_recovery_and_strata import build_figure_4

R = Path(sys.argv[1]) if len(sys.argv) > 1 else (BASE / "analysis-20261013")
P = Path(sys.argv[2]) if len(sys.argv) > 2 else BASE
O = P / "publication-figures"
O.mkdir(exist_ok=True)
rd = lambda p: list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def build_supplementary_figures():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    # =========================================================================
    # Supplementary Figure S1: Local Bakta gene neighborhoods (current-gene-maps-print)
    # =========================================================================
    rr = rd(R / "catalog-audit-v2/current-case-neighborhoods.tsv")
    fig, axs = plt.subplots(3, 1, figsize=(10.6, 7.2), dpi=240, constrained_layout=True)

    panel_specs = [
        ("CAMFNPGI_12077", "D26_ont.1", "A  Bacillus_A paranthracis (D26_ont.1): kdpFABC and adjacent two-component kdpDE locus"),
        ("DMGMFDBL_06656", "D23_ont.3", "B  Prescottella sp. (D23_ont.3 / MO-5.3): betaine/choline transport and betAB locus"),
        ("EALMDBLB_01913", "D13_ont.29", "C  Chromohalobacter israelensis (D13_ont.29): trehalose biosynthesis (otsAB) neighborhood"),
    ]

    for ax, (candidate, g, title) in zip(axs, panel_specs):
        rows = [r for r in rr if r["candidate"] == candidate and r["mag_id"] == g and abs(int(r["cds_offset"])) <= 5]
        lo = min(int(r["start"]) for r in rows)
        hi = max(int(r["end"]) for r in rows)
        span = hi - lo
        ax.axhline(0, color="#cbd5e1", lw=1.2, zorder=1)
        for idx_r, r in enumerate(rows):
            focal = int(r["cds_offset"]) == 0
            isf = "subunit" in r["product"].lower() and ("f subunit" in r["product"].lower() or "subunit f" in r["product"].lower())
            core = any(k in r["ko"] for k in ["K01546", "K01547", "K01548", "K00108", "K00130", "K00697", "K01087", "K02168"])
            color = "#dc2626" if focal else ("#15803d" if isf else ("#0284c7" if core else "#94a3b8"))
            start, end = int(r["start"]), int(r["end"])
            dx = (end - start + 1) * (1 if r["strand"] == "+" else -1)
            ax.add_patch(
                FancyArrow(
                    start if dx > 0 else end, 0, dx, 0,
                    width=0.14, head_width=0.25,
                    head_length=min(abs(dx) * 0.35, span * 0.025),
                    length_includes_head=True, facecolor=color, edgecolor="#0f172a", linewidth=0.45, zorder=3
                )
            )
            tag_txt = "kdpF" if isf else f"{int(r['cds_offset']):+d}" if int(r["cds_offset"]) != 0 else "0 (focal)"
            y_lbl = 0.21 if idx_r % 2 == 0 else -0.24
            va_lbl = "bottom" if y_lbl > 0 else "top"
            ax.text((start + end) / 2, y_lbl, tag_txt, ha="center", va=va_lbl, fontsize=7.8, fontweight="bold" if (focal or isf) else "normal", color="#0f172a")
        ax.set_xlim(lo - span * 0.03, hi + span * 0.03)
        ax.set_ylim(-0.42, 0.46)
        ax.set_yticks([])
        ax.set_title(title, loc="left", fontsize=10.0, weight="bold", color="#0f172a")
        ax.ticklabel_format(style="plain", axis="x", useOffset=False)
        ax.set_xlabel("Contig coordinate (bp)", fontsize=8.5)
        ax.spines[["left", "right", "top"]].set_visible(False)

    fig.legend(
        handles=[
            Patch(facecolor="#dc2626", edgecolor="#0f172a", linewidth=0.5, label="Focal candidate CDS (offset 0)"),
            Patch(facecolor="#15803d", edgecolor="#0f172a", linewidth=0.5, label="Bakta-called kdpF subunit"),
            Patch(facecolor="#0284c7", edgecolor="#0f172a", linewidth=0.5, label="Osmotic core / choline transport CDS"),
            Patch(facecolor="#94a3b8", edgecolor="#0f172a", linewidth=0.5, label="Flanking neighboring CDS"),
        ],
        loc="outside lower center", ncol=4, frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.2
    )
    fig.savefig(O / "current-gene-maps-print.pdf")
    fig.savefig(O / "current-gene-maps-print.png", dpi=240)
    plt.close(fig)

    # =========================================================================
    # Supplementary Figure S2: Paired ONT vs. PacBio HiFi concordance (platform-concordance-print)
    # =========================================================================
    pp = rd(R / "sequence-crosschecks-v1/paired-platform-protein-agreement.tsv")
    tot = defaultdict(lambda: [0, 0])
    pair_vals = defaultdict(list)
    for r in pp:
        platform = "ONT" if r["source"] == r["ont"] else "PacBio HiFi"
        lo = int(r["length_min"])
        n_prot = int(r["proteins"])
        n_match = int(r["exact_sequence_in_other"])
        tot[(platform, lo)][0] += n_prot
        tot[(platform, lo)][1] += n_match
        if n_prot > 0:
            pair_vals[(platform, lo)].append(100.0 * n_match / n_prot)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.5), dpi=240, constrained_layout=True)
    bins_lo = [0, 50, 100, 300]
    bin_labels = ["<50 aa", "50–99 aa", "100–299 aa", "≥300 aa"]

    for platform, offset, color in [("ONT", -0.19, "#0284c7"), ("PacBio HiFi", 0.19, "#0f766e")]:
        vals = [100.0 * tot[(platform, n)][1] / tot[(platform, n)][0] for n in bins_lo]
        ax1.bar([i + offset for i in range(4)], vals, width=0.35, color=color, alpha=0.92, label=platform)
        for i, n in enumerate(bins_lo):
            k_cnt, n_cnt = tot[(platform, n)][1], tot[(platform, n)][0]
            ax1.text(
                i + offset, vals[i] - 3.0, f"{vals[i]:.1f}% ({k_cnt:,}/{n_cnt:,})",
                ha="center", va="top", fontsize=7.6, color="white", fontweight="bold", rotation=90
            )

    ax1.set_xticks(range(4), bin_labels)
    ax1.set_ylim(0, 106)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Exact protein sequence match in paired bin (%)")
    ax1.set_title("A  Pooled amino-acid sequence concordance (0–100% scale; S14)", loc="left", weight="bold", fontsize=9.6)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.0)
    ax1.spines[["top", "right"]].set_visible(False)

    rng = np.random.default_rng(42)
    for platform, offset, color in [("ONT", -0.18, "#0284c7"), ("PacBio HiFi", 0.18, "#0f766e")]:
        for i, n in enumerate(bins_lo):
            pts = np.array(pair_vals[(platform, n)])
            jitter = rng.uniform(-0.08, 0.08, size=len(pts))
            ax2.scatter(
                np.full(len(pts), i + offset) + jitter, pts,
                s=20, color=color, alpha=0.58, edgecolors="none", label=platform if i == 0 else None
            )
            med = float(np.median(pts))
            q25, q75 = float(np.percentile(pts, 25)), float(np.percentile(pts, 75))
            ax2.plot([i + offset - 0.11, i + offset + 0.11], [med, med], color="#0f172a", lw=1.8, zorder=4)
            ax2.plot([i + offset, i + offset], [q25, q75], color="#0f172a", lw=1.2, zorder=4)

    ax2.set_xticks(range(4), bin_labels)
    ax2.set_ylim(78, 101)
    ax2.set_ylabel("Pair-level exact match (% across n = 32 pairs)")
    ax2.set_title("B  Pair-level distribution across 32 ONT–HiFi pairs (median & IQR)", loc="left", weight="bold", fontsize=9.1)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.0)
    ax2.spines[["top", "right"]].set_visible(False)

    fig.savefig(O / "platform-concordance-print.pdf")
    fig.savefig(O / "platform-concordance-print.png", dpi=240)
    plt.close(fig)
    print(f"Saved {O / 'current-gene-maps-print.pdf'} and {O / 'platform-concordance-print.pdf'}")


if __name__ == "__main__":
    build_figure_4()
    build_supplementary_figures()
