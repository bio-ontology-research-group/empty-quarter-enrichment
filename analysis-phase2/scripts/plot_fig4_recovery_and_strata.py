#!/usr/bin/env python3
"""
Generate Figure 4 (cohort-recovery-print.pdf / .png):
  Panel A: Representative genome size (Mb) vs. Site-60 recorded-culture breadth across the 59 multi-genus
           99.9% ANI strain units (primary99.9; S8), colored by complete osmotic core count (0-4) and
           sized by non-basal substrate regime breadth (0-8).
  Panel B: Within-genus centered Spearman rank correlations (rho) across primary (primary99.9), strict-ANI
           (direct99.99_AF90), omit-D (omitD99.9), and exploratory amendment-coding sensitivity designs (S9, S15).
  Panel C: Fixed-stratum 60A (LB=True) aromatic/hydrocarbon catabolic module prevalence across cultures vs.
           dereplicated 99.9% ANI strains under primary (D-excluded) and older-metadata (D-included) coding,
           highlighting how the 5-culture Prescottella sp. (MO-5.3) clone drives the un-deduplicated M00569 signal (S36).
  Panel D: Fixed-stratum 60B (LB=False) organic acid vs. saccharide cognate pathway prevalence across
           un-deduplicated cultures (n=12 vs. 20) and dereplicated 99.9% ANI strains (n=30 vs. 40) (S36).
"""
import os
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

BASE = Path(os.environ.get("EQ_REPO_ROOT", str(Path(__file__).resolve().parents[2])))
OUT = BASE / "publication-figures"
OUT.mkdir(exist_ok=True)


def read_tsv(rel_path: str):
    with open(BASE / rel_path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def parse_frac(frac_str: str):
    k, n = [int(x) for x in frac_str.split("/")]
    return k, n, (100.0 * k / n if n > 0 else 0.0)


def build_figure_4():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    s8 = [r for r in read_tsv("analysis-20261013/recovery-breadth-v1/recovery-units.tsv") if r["design"] == "primary99.9"]
    s9 = read_tsv("analysis-20261013/recovery-breadth-v1/rank-tests.tsv")
    s15 = read_tsv("analysis-20261013/recovery-metadata-sensitivity-v1/endpoint-tests.tsv")
    s36 = read_tsv("analysis-phase2/argon-tests-v1/h7-substrate-filtering-tests.tsv")

    fig = plt.figure(figsize=(14.4, 9.8), dpi=240)

    ax_a = fig.add_axes([0.055, 0.545, 0.415, 0.390])
    ax_b = fig.add_axes([0.625, 0.545, 0.350, 0.390])
    ax_c = fig.add_axes([0.055, 0.075, 0.425, 0.375])
    ax_d = fig.add_axes([0.555, 0.075, 0.420, 0.375])

    # =========================================================================
    # PANEL A: GENOME SIZE VS. SITE-60 RECORDED-CULTURE BREADTH (S8)
    # =========================================================================
    ax_a.set_title(
        "A  Site-60 recovery breadth across 59 multi-genus 99.9% ANI strain units (S8)",
        loc="left", fontweight="bold", fontsize=9.3, color="#0f172a", pad=8
    )

    x_mb = np.array([int(r["genome_bp"]) / 1e6 for r in s8])
    y_br = np.array([int(r["name_breadth"]) for r in s8])
    cores = np.array([int(r["core_count"]) for r in s8])
    sub_br = np.array([int(r["substrate_breadth"]) for r in s8])

    core_palette = {
        0: "#94a3b8",
        1: "#38bdf8",
        2: "#0284c7",
        3: "#0f766e",
        4: "#4c1d95",
    }
    pt_cols = [core_palette.get(c, "#0f766e") for c in cores]
    pt_sizes = 34 + 14 * sub_br

    ax_a.scatter(x_mb, y_br, c=pt_cols, s=pt_sizes, alpha=0.88, edgecolors="#0f172a", linewidths=0.6, zorder=3)

    # Callout annotations for notable high-breadth and focal strain units (explicit xytext coordinates)
    callouts_a = {
        "D23_ont.2": ("Pseudomonas_E khazarica (D23_ont.2)\n13 cultures | 8 substrates", (4.35, 13.6)),
        "C-10.2":    ("Providencia hangzhouensis (C-10.2)\n10 cultures | 5 substrates", (4.25, 11.5)),
        "Ht-26.1":   ("Bacillus_A paranthracis (Ht-26.1)\n9 cultures | 4 substrates", (5.35, 10.6)),
        "MO-1.4":    ("Lysinibacillus capsici (MO-1.4)\n10 cultures | 4 substrates", (2.40, 10.5)),
        "C-29.7":    ("Microbacterium sp001866135 (C-29.7)\n9 cultures | 4 substrates", (2.28, 7.1)),
        "Ht-14.1":   ("Virgibacillus salarius (Ht-14.1)\n9 cultures | 1 substrate", (3.75, 8.1)),
        "D23_pb.2":  ("Metapseudomonas otitidis (D23_pb.2)\n9 cultures | 5 substrates", (5.42, 6.9)),
        "MO-5.3":    ("Prescottella sp. (MO-5.3; M00569)\n6 cultures | 3 substrates", (5.42, 4.7)),
    }
    for r in s8:
        rep = r["representative"]
        if rep in callouts_a:
            txt, (tx, ty) = callouts_a[rep]
            rx = int(r["genome_bp"]) / 1e6
            ry = int(r["name_breadth"])
            is_presc = rep == "MO-5.3"
            ax_a.annotate(
                txt, xy=(rx, ry), xytext=(tx, ty),
                fontsize=6.2, fontweight="bold" if is_presc else "semibold",
                color="#991b1b" if is_presc else "#1e293b",
                arrowprops=dict(arrowstyle="->", color="#991b1b" if is_presc else "#64748b", lw=0.7, shrinkA=0, shrinkB=4),
                linespacing=1.08, zorder=5
            )

    core_handles = [
        Patch(facecolor=core_palette[k], edgecolor="#0f172a", linewidth=0.5, label=f"{k} complete osmotic core{'s' if k != 1 else ''}")
        for k in sorted(core_palette)
    ]
    ax_a.legend(
        handles=core_handles, title="Nominated complete osmotic cores (area ∝ substrates 0–8)",
        loc="upper left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.2, title_fontsize=6.4
    )
    ax_a.set_xlim(2.2, 6.75)
    ax_a.set_ylim(0.2, 15.4)
    ax_a.set_yticks([1, 3, 5, 7, 9, 11, 13, 15])
    ax_a.set_xlabel("Representative genome size (Mb)", fontsize=8.0)
    ax_a.set_ylabel("Distinct Site-60 recorded enrichment names", fontsize=8.0)
    ax_a.grid(True, alpha=0.22, linestyle=":")
    ax_a.spines[["top", "right"]].set_visible(False)

    # =========================================================================
    # PANEL B: WITHIN-GENUS SPEARMAN RANK CORRELATIONS (S9, S15)
    # =========================================================================
    ax_b.set_title(
        "B  Within-genus rank correlations across designs (S9, S15)",
        loc="left", fontweight="bold", fontsize=9.1, color="#0f172a", pad=8
    )

    s9_map = {(r["design"], r["endpoint"], r["predictor"]): r for r in s9}
    s15_map = {(r["design"], r["endpoint_definition"], r["predictor"]): r for r in s15}

    b_items = [
        ("Primary 99.9% ANI: size → names (n=59)",      float(s9_map[("primary99.9", "name_breadth", "log_genome_size")]["within_genus_rank_correlation"]),      float(s9_map[("primary99.9", "name_breadth", "log_genome_size")]["p"]),      "q=0.30", "#0284c7"),
        ("Primary 99.9% ANI: cores → names (n=59)",     float(s9_map[("primary99.9", "name_breadth", "core_count")]["within_genus_rank_correlation"]),           float(s9_map[("primary99.9", "name_breadth", "core_count")]["p"]),           "q=0.82", "#0f766e"),
        ("Primary 99.9% ANI: size-adj. cores → names",  float(s9_map[("primary99.9", "name_breadth", "core_count_size_adjusted")]["within_genus_rank_correlation"]), float(s9_map[("primary99.9", "name_breadth", "core_count_size_adjusted")]["p"]), "p=0.83", "#14b8a6"),
        ("Primary 99.9% ANI: size → substrates (n=55)", float(s9_map[("primary99.9", "substrate_breadth", "log_genome_size")]["within_genus_rank_correlation"]), float(s9_map[("primary99.9", "substrate_breadth", "log_genome_size")]["p"]), "q=0.30", "#0284c7"),
        ("Primary 99.9% ANI: cores → substrates (n=55)",float(s9_map[("primary99.9", "substrate_breadth", "core_count")]["within_genus_rank_correlation"]),      float(s9_map[("primary99.9", "substrate_breadth", "core_count")]["p"]),      "q=0.50", "#0f766e"),
        ("Primary 99.9% ANI: size-adj. cores → subst.", float(s9_map[("primary99.9", "substrate_breadth", "core_count_size_adjusted")]["within_genus_rank_correlation"]), float(s9_map[("primary99.9", "substrate_breadth", "core_count_size_adjusted")]["p"]), "p=0.37", "#14b8a6"),
        ("Strict 99.99% ANI: size → names (n=84)",      float(s9_map[("direct99.99_AF90", "name_breadth", "log_genome_size")]["within_genus_rank_correlation"]), float(s9_map[("direct99.99_AF90", "name_breadth", "log_genome_size")]["p"]), "p=0.19", "#64748b"),
        ("Strict 99.99% ANI: cores → names (n=84)",     float(s9_map[("direct99.99_AF90", "name_breadth", "core_count")]["within_genus_rank_correlation"]),      float(s9_map[("direct99.99_AF90", "name_breadth", "core_count")]["p"]),      "p=0.67", "#94a3b8"),
        ("Omit-D 99.9% ANI: size → names (n=50)",       float(s9_map[("omitD99.9", "name_breadth", "log_genome_size")]["within_genus_rank_correlation"]),        float(s9_map[("omitD99.9", "name_breadth", "log_genome_size")]["p"]),        "p=0.70", "#64748b"),
        ("Omit-D 99.9% ANI: cores → substrates (n=46)", float(s9_map[("omitD99.9", "substrate_breadth", "core_count")]["within_genus_rank_correlation"]),        float(s9_map[("omitD99.9", "substrate_breadth", "core_count")]["p"]),        "p=0.30", "#94a3b8"),
        ("Sensitivity (no 0-amend.): size → subst. (n=40)", float(s15_map[("primary99.9", "exclude_zero_named_amendments", "genome_size")]["rho"]),              float(s15_map[("primary99.9", "exclude_zero_named_amendments", "genome_size")]["p"]), "q=0.055", "#d97706"),
        ("Sensitivity (+broth cat.): size → subst. (n=55)", float(s15_map[("primary99.9", "include_broth_recipe_category", "genome_size")]["rho"]),              float(s15_map[("primary99.9", "include_broth_recipe_category", "genome_size")]["p"]), "q=0.055", "#d97706"),
    ][::-1]

    y_pos = np.arange(len(b_items))
    vals_b = [it[1] for it in b_items]
    cols_b = [it[4] for it in b_items]
    ax_b.axvline(0.0, color="#334155", lw=1.0, ls="--", zorder=1)
    ax_b.axhline(1.5, color="#cbd5e1", lw=0.9, ls=":", zorder=1)
    ax_b.axhline(5.5, color="#cbd5e1", lw=0.9, ls=":", zorder=1)
    ax_b.barh(y_pos, vals_b, height=0.62, color=cols_b, alpha=0.9, edgecolor="none", zorder=2)

    for i, (lab, rho_v, p_v, q_txt, _) in enumerate(b_items):
        tx = max(rho_v, 0.0) + 0.012
        ax_b.text(tx, i, f"ρ={rho_v:+.2f} (p={p_v:.3f}, {q_txt})", va="center", ha="left", fontsize=6.4, color="#1e293b")

    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([it[0] for it in b_items], fontsize=6.9)
    ax_b.set_xlim(-0.14, 0.68)
    ax_b.set_xticks([-0.1, 0.0, 0.2, 0.4])
    ax_b.set_xlabel("Within-genus centered Spearman rank correlation (ρ)", fontsize=8.0)
    ax_b.spines[["top", "right"]].set_visible(False)

    # =========================================================================
    # PANEL C: FIXED-STRATUM 60A (LB=True) AROMATIC/HYDROCARBON FILTERING & CLONAL EFFECT (S36)
    # =========================================================================
    ax_c.set_title(
        "C  Stratum 60A (LB=True): culture vs. 99.9% strain prevalence (S36)",
        loc="left", fontweight="bold", fontsize=9.0, color="#0f172a", pad=8
    )

    c_groups = [
        ("Primary 60A\nAromatic\nM00569",      "1/16", "1/15", "q=0.77", "q=1.00"),
        ("Primary 60A\nHydrocarbon\nM00569",   "2/8",  "1/9",  "q=0.56", "q=1.00"),
        ("Primary 60A\nBasal\nM00569",         "0/35", "0/35", "ref.",   "ref."),
        ("Primary 60A\nAromatic\nM00551",      "0/16", "0/15", "q=0.81", "q=1.00"),
        ("Primary 60A\nBasal\nM00551",         "3/35", "3/35", "ref.",   "ref."),
        ("Sensitivity (+D)\nHydrocarbon\nM00569★", "5/11", "1/27", "q=0.0074*", "q=1.00"),
    ]

    x_c = np.arange(len(c_groups))
    w_c = 0.34
    cult_pcts = [parse_frac(g[1])[2] for g in c_groups]
    strn_pcts = [parse_frac(g[2])[2] for g in c_groups]

    ax_c.bar(x_c - w_c / 2, cult_pcts, width=w_c, color="#d97706", alpha=0.92, label="Un-deduplicated culture unit (k/n cultures)")
    ax_c.bar(x_c + w_c / 2, strn_pcts, width=w_c, color="#0f766e", alpha=0.92, label="Dereplicated 99.9% ANI strain unit (k/n strains)")

    for i, (_, f_c, f_s, qc, qs) in enumerate(c_groups):
        ax_c.text(i - w_c / 2, cult_pcts[i] + 1.2, f"{f_c}\n({qc})", ha="center", va="bottom", fontsize=6.1, fontweight="bold" if i == 5 else "normal", color="#991b1b" if i == 5 else "#1e293b")
        ax_c.text(i + w_c / 2, strn_pcts[i] + 1.2, f"{f_s}\n({qs})", ha="center", va="bottom", fontsize=6.1, fontweight="bold" if i == 5 else "normal", color="#0f766e" if i == 5 else "#1e293b")

    ax_c.annotate(
        "5 hydrocarbon cultures share\n1 clonal Prescottella sp. (MO-5.3)\nstrain (5/11 → 1/27; q = 1.00)",
        xy=(5 + w_c / 2, strn_pcts[5] + 7.5), xytext=(3.55, 39.5),
        ha="center", va="center", fontsize=6.5, fontweight="bold", color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fef2f2", edgecolor="#fca5a5", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.9)
    )

    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels([g[0] for g in c_groups], fontsize=6.6)
    ax_c.set_ylim(0, 58)
    ax_c.set_ylabel("Carrier prevalence (% of cultures or strains)", fontsize=8.0)
    ax_c.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.5)
    ax_c.grid(axis="y", alpha=0.22, linestyle=":")
    ax_c.spines[["top", "right"]].set_visible(False)

    # =========================================================================
    # PANEL D: FIXED-STRATUM 60B (LB=False) ORGANIC ACID VS. SACCHARIDE (S36)
    # =========================================================================
    ax_d.set_title(
        "D  Stratum 60B (LB=False): organic acid vs. saccharide pathways (all q ≥ 0.77; S36)",
        loc="left", fontweight="bold", fontsize=9.0, color="#0f172a", pad=8
    )

    s36_60b = {
        r["module_id"]: r for r in s36
        if r["coding_scheme"] == "PRIMARY_EXCLUSION" and r["sub_experiment"] == "60B"
    }
    d_mods = [
        ("M00012", "M00012\nGlyoxylate\ncycle"),
        ("M00001", "M00001\nGlycolysis\n(EMP)"),
        ("M00004", "M00004\nPentose\nphosphate"),
        ("M00008", "M00008\nEntner–\nDoudoroff"),
        ("M00854", "M00854\nGlycogen\nsynthesis"),
        ("M00855", "M00855\nGlycogen\ndegradation"),
    ]

    x_d = np.arange(len(d_mods))
    w_d = 0.19

    oa_cult = [parse_frac(s36_60b[m]["culture_grp1_carriers"])[2] for m, _ in d_mods]
    sa_cult = [parse_frac(s36_60b[m]["culture_grp2_carriers"])[2] for m, _ in d_mods]
    oa_strn = [parse_frac(s36_60b[m]["strain_grp1_carriers"])[2] for m, _ in d_mods]
    sa_strn = [parse_frac(s36_60b[m]["strain_grp2_carriers"])[2] for m, _ in d_mods]

    ax_d.bar(x_d - 1.5 * w_d, oa_cult, width=w_d, color="#0284c7", alpha=0.92, label="Organic Acid cultures (n=12)")
    ax_d.bar(x_d - 0.5 * w_d, sa_cult, width=w_d, color="#38bdf8", alpha=0.92, label="Saccharide cultures (n=20)")
    ax_d.bar(x_d + 0.5 * w_d, oa_strn, width=w_d, color="#0f766e", alpha=0.92, label="Organic Acid 99.9% strains (n=30)")
    ax_d.bar(x_d + 1.5 * w_d, sa_strn, width=w_d, color="#5eead4", edgecolor="#0f766e", linewidth=0.5, alpha=0.92, label="Saccharide 99.9% strains (n=40)")

    for i, (m, _) in enumerate(d_mods):
        r = s36_60b[m]
        top_y = max(oa_cult[i], sa_cult[i], oa_strn[i], sa_strn[i])
        ax_d.text(
            i, top_y + 2.0,
            f"C: {r['culture_grp1_carriers']} vs {r['culture_grp2_carriers']}\nS: {r['strain_grp1_carriers']} vs {r['strain_grp2_carriers']}",
            ha="center", va="bottom", fontsize=5.8, color="#334155", linespacing=1.05
        )

    ax_d.set_xticks(x_d)
    ax_d.set_xticklabels([lab for _, lab in d_mods], fontsize=6.7)
    ax_d.set_ylim(0, 106)
    ax_d.set_ylabel("Carrier prevalence (%)", fontsize=8.0)
    ax_d.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.3)
    ax_d.grid(axis="y", alpha=0.22, linestyle=":")
    ax_d.spines[["top", "right"]].set_visible(False)

    pdf_path = OUT / "cohort-recovery-print.pdf"
    png_path = OUT / "cohort-recovery-print.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=240)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


if __name__ == "__main__":
    build_figure_4()
