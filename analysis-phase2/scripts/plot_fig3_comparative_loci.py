#!/usr/bin/env python3
"""
Generate Figure 3 (comparative-loci.pdf / .png):
  Panel A: Circular map of the 193,401-bp Sphingomonas sp. (C-27.9) secondary replicon (contig_261),
           showing all 139 Prodigal/Bakta CDSs (+ and - strands), highlighted functional operons
           (kdpFABC, proP, ask-ectD-ectCBA, marR, parAB-repA), and 6 inner concentric whole-assembly
           BLASTN alignment rings across C-27 ONT, C-13 ONT, D13 ONT, C-23 ONT, C-29 ONT, and D13 PacBio HiFi (S21-S24).
  Panel B: Comparative operon synteny and gene neighborhoods across the 4 focal unassigned lineages (S19, S21, S28):
           1. Sphingomonas sp. C-27.9 (contig_261: proP and ask-ectD-ectCBA-marR)
           2. Aminipila sp. P-G.22 (contig_1219: ProU/OpuA proX-proW-proV ABC transporter)
           3. Tissierellales gen. nov. NaB-G.1 (contig_5278: intact kdpABC + kdpD sensor)
           4. Oceanipulchritudinaceae gen. nov. D16_ont.3 / D16_pb.15 (contig_401: kdpB + split kdpA + kdpC + kdpDE)
  Panel C: Split vs. intact coding-sequence architecture across 3 focal KOs (S19, S33, S34):
           1. True frameshifted pseudogene kdpA (K01546; 334 aa + 209 aa, 82-nt overlap / 32-bp spacer)
           2. True frameshifted pseudogene ppgK (K00886; 288 aa + 203 aa, 26-bp spacer) in Demequina sediminis D16_pb.20
           3. Technical ONT homopolymer split malQ (K00705; 287 aa + 235 aa at 8-G run in D16_ont.3) vs. intact 528-aa malQ in HiFi D16_pb.15
  Panel D (D1-D3): Paired PacBio HiFi and ONT per-base read depth and Phred base-quality (Q) profiles across the
           kdpA, ppgK, and malQ junction windows (S29, S34, S34b).
"""
import os
import csv
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Wedge, Patch

BASE = Path(os.environ.get("EQ_REPO_ROOT", str(Path(__file__).resolve().parents[2])))
OUT = BASE / "publication-figures"
OUT.mkdir(exist_ok=True)


def read_tsv(rel_path: str):
    with open(BASE / rel_path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def parse_contig261_cds():
    faa = BASE / "analysis-phase2/replicon-followup-v1/C-27.9.prodigal.faa"
    cds_list = []
    with open(faa, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">contig_261_"):
                parts = [p.strip() for p in line[1:].split("#")]
                start = int(parts[1])
                end = int(parts[2])
                strand = int(parts[3])
                cds_list.append((start, end, strand))
    return cds_list


def add_circular_arc(ax, r_in: float, r_out: float, start_bp: float, end_bp: float, color: str, alpha: float = 1.0, zorder: int = 3, lw: float = 0.0, edgecolor: str = "none"):
    total_bp = 193401.0
    th2 = 90.0 - 360.0 * (start_bp / total_bp)
    th1 = 90.0 - 360.0 * (end_bp / total_bp)
    w = Wedge(
        (0, 0), r_out, th1, th2, width=r_out - r_in,
        facecolor=color, edgecolor=edgecolor, linewidth=lw, alpha=alpha, zorder=zorder
    )
    ax.add_patch(w)


def draw_gene_arrow(ax, x_start: float, x_end: float, y: float, strand: int, color: str, height: float = 0.28, label: str = None, label_y_off: float = 0.24, fontsize: float = 7.0, bold: bool = False, label_x: float = None):
    length = abs(x_end - x_start)
    dx = length if strand >= 0 else -length
    origin = x_start if strand >= 0 else x_end
    head_len = min(length * 0.32, 260.0)
    arr = FancyArrow(
        origin, y, dx, 0,
        width=height, head_width=height * 1.48, head_length=head_len,
        length_includes_head=True, facecolor=color, edgecolor="#0f172a", linewidth=0.45, zorder=3
    )
    ax.add_patch(arr)
    if label:
        va = "bottom" if label_y_off > 0 else "top"
        lx = (x_start + x_end) / 2.0 if label_x is None else label_x
        ax.text(
            lx, y + label_y_off, label,
            ha="center", va=va, fontsize=fontsize,
            fontweight="bold" if bold else "normal", color="#0f172a", zorder=5
        )


def build_figure_3():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    s23 = read_tsv("analysis-phase2/replicon-followup-v1/bin-membership.tsv")
    s34b = read_tsv("analysis-phase2/argon-tests-v1/h6-locus-pileup-summary.tsv")
    cds261 = parse_contig261_cds()

    fig = plt.figure(figsize=(14.6, 11.8), dpi=240)

    # Top row: Panel A (Circular map of contig_261, left) + Panel B (Operon synteny tracks, right)
    ax_a = fig.add_axes([0.010, 0.525, 0.455, 0.425])
    ax_b = fig.add_axes([0.500, 0.545, 0.480, 0.390])

    # Middle row: Panel C (3 side-by-side split vs intact locus architectures)
    ax_c1 = fig.add_axes([0.045, 0.285, 0.280, 0.140])
    ax_c2 = fig.add_axes([0.370, 0.285, 0.280, 0.140])
    ax_c3 = fig.add_axes([0.695, 0.285, 0.280, 0.140])

    # Bottom row: Panel D (3 side-by-side per-base read depth & base-quality profiles)
    ax_d1 = fig.add_axes([0.055, 0.045, 0.265, 0.155])
    ax_d2 = fig.add_axes([0.380, 0.045, 0.265, 0.155])
    ax_d3 = fig.add_axes([0.705, 0.045, 0.265, 0.155])

    # =========================================================================
    # PANEL A: CIRCULAR MAP OF C-27.9 SECONDARY REPLICON (contig_261, 193,401 bp)
    # =========================================================================
    TOTAL_BP = 193401.0
    fig.text(
        0.015, 0.965,
        "A  Circular map of the 193.4-kb Sphingomonas sp. (C-27.9) replicon (S21–S24)",
        ha="left", va="bottom", fontweight="bold", fontsize=9.5, color="#0f172a"
    )
    fig.text(
        0.495, 0.965,
        "B  Focal osmotic and potassium-transport operon neighborhoods (S19, S21, S28)",
        ha="left", va="bottom", fontweight="bold", fontsize=9.5, color="#0f172a"
    )

    R_SCALE = 1.035
    theta_grid = np.linspace(0, 2 * math.pi, 360)
    ax_a.plot(R_SCALE * np.cos(theta_grid), R_SCALE * np.sin(theta_grid), color="#64748b", lw=0.8, zorder=2)
    for kb in range(0, 190, 25):
        bp = kb * 1000.0
        ang_rad = math.radians(90.0 - 360.0 * (bp / TOTAL_BP))
        x_in, y_in = R_SCALE * math.cos(ang_rad), R_SCALE * math.sin(ang_rad)
        x_out, y_out = (R_SCALE + 0.025) * math.cos(ang_rad), (R_SCALE + 0.025) * math.sin(ang_rad)
        ax_a.plot([x_in, x_out], [y_in, y_out], color="#475569", lw=0.8, zorder=3)
        xt, yt = (R_SCALE + 0.072) * math.cos(ang_rad), (R_SCALE + 0.072) * math.sin(ang_rad)
        ax_a.text(xt, yt, f"{kb} kb", ha="center", va="center", fontsize=6.2, color="#475569")

    R_FWD_IN, R_FWD_OUT = 0.965, 1.010
    R_REV_IN, R_REV_OUT = 0.915, 0.960

    def cds_highlight_color(s, e):
        if 85100 <= s and e <= 89700:
            return "#0f766e"
        if 128300 <= s and e <= 129800:
            return "#0284c7"
        if 131000 <= s and e <= 135700:
            return "#d97706"
        if 135800 <= s and e <= 136400:
            return "#334155"
        if 150800 <= s and e <= 154600:
            return "#6d28d9"
        return None

    for s, e, st in cds261:
        hcol = cds_highlight_color(s, e)
        if st == 1:
            col = hcol if hcol else "#94a3b8"
            add_circular_arc(ax_a, R_FWD_IN, R_FWD_OUT, s, e, col, alpha=0.95 if hcol else 0.55, zorder=4 if hcol else 2)
        else:
            col = hcol if hcol else "#cbd5e1"
            add_circular_arc(ax_a, R_REV_IN, R_REV_OUT, s, e, col, alpha=0.95 if hcol else 0.65, zorder=4 if hcol else 2)

    # Explicit non-overlapping leader targets (x_elbow, y_target, is_left)
    focal_blocks = [
        (85165, 89614, "#0f766e", "kdpFABC operon\n(85.2–89.6 kb, +)", 0.34, -1.16, False),
        (128386, 129726, "#0284c7", "proP symporter\n(128.4–129.7 kb, −)", -1.12, -0.82, True),
        (131011, 135652, "#d97706", "ask–ectD–ectCBA\n(131.0–135.7 kb, −)", -1.18, -0.48, True),
        (135869, 136357, "#334155", "marR regulator\n(135.9–136.4 kb, +)", -1.18, -0.14, True),
        (150843, 154555, "#6d28d9", "parA–parB–repA\n(150.8–154.6 kb, +)", -1.14, 0.34, True),
    ]
    for s, e, col, label, x1, y1, is_left in focal_blocks:
        add_circular_arc(ax_a, R_REV_IN - 0.005, R_FWD_OUT + 0.006, s, e, col, alpha=0.98, zorder=5)
        mid_bp = 0.5 * (s + e)
        ang_rad = math.radians(90.0 - 360.0 * (mid_bp / TOTAL_BP))
        x0, y0 = (R_FWD_OUT + 0.012) * math.cos(ang_rad), (R_FWD_OUT + 0.012) * math.sin(ang_rad)
        x2 = x1 - 0.07 if is_left else x1 + 0.07
        ha = "right" if is_left else "left"
        tx = x2 - 0.02 if is_left else x2 + 0.02
        ax_a.plot([x0, x1, x2], [y0, y1, y1], color=col, lw=0.9, zorder=6)
        ax_a.text(tx, y1, label, ha=ha, va="center", fontsize=6.7, fontweight="bold", color=col, linespacing=1.08, zorder=7)

    ring_specs = [
        ("C-27", "ont", "1: C-27.9 ONT (100%, circular)", 0.845, 0.880, "#0f766e"),
        ("C-13", "ont", "2: C-13.2 ONT (100%, circular)", 0.795, 0.830, "#0d9488"),
        ("D13",  "ont", "3: D13_ont.30 ONT (100%, circular)", 0.745, 0.780, "#14b8a6"),
        ("C-23", "ont", "4: C-23.8 ONT (100%, linear)", 0.695, 0.730, "#0284c7"),
        ("C-29", "ont", "5: C-29.8 ONT (99.0%, 3 contigs)", 0.645, 0.680, "#3b82f6"),
        ("D13",  "pb",  "6: D13_pb.9 HiFi (48.8%, 1 contig)", 0.595, 0.630, "#d97706"),
    ]
    c29_contig_colors = {"contig_333": "#2563eb", "contig_41": "#7c3aed", "contig_215": "#db2777"}

    for idx_r, (samp, plat, r_label, r_in, r_out, default_col) in enumerate(ring_specs, start=1):
        ax_a.add_patch(Wedge((0, 0), r_out, 0, 360, width=r_out - r_in, facecolor="#f1f5f9", edgecolor="none", zorder=1))
        hits = [r for r in s23 if r["sample"] == samp and r["platform"] == plat]
        for h in hits:
            qs = min(int(h["qstart"]), int(h["qend"]))
            qe = max(int(h["qstart"]), int(h["qend"]))
            col = c29_contig_colors.get(h["sseqid"], default_col) if (samp == "C-29" and plat == "ont") else default_col
            add_circular_arc(ax_a, r_in, r_out, qs, qe, col, alpha=0.92, zorder=3)
        ax_a.text(0.0, 0.5 * (r_in + r_out), str(idx_r), ha="center", va="center", fontsize=5.8, fontweight="bold", color="white", zorder=6)

    ax_a.text(
        0, 0.04,
        "Sphingomonas sp.\nC-27.9 contig_261\n193,401 bp circular\nGC = 68.41% (chr. 68.26%)\n139 CDSs | 5 cultures",
        ha="center", va="center", fontsize=7.0, fontweight="semibold", color="#0f172a", linespacing=1.22
    )

    ring_leg_handles = [Patch(facecolor=col, label=lab) for _, _, lab, _, _, col in ring_specs]
    ax_a.legend(
        handles=ring_leg_handles, title="Inner BLASTN whole-assembly rings (≥99.93% nucleotide identity; S23)",
        loc="lower center", bbox_to_anchor=(0.5, -0.05), ncol=2, frameon=True,
        facecolor="white", edgecolor="#cbd5e1", fontsize=6.2, title_fontsize=6.6
    )

    ax_a.set_xlim(-2.05, 1.85)
    ax_a.set_ylim(-1.52, 1.34)
    ax_a.set_aspect("equal")
    ax_a.axis("off")

    # =========================================================================
    # PANEL B: COMPARATIVE OPERON SYNTENY ACROSS FOCAL LINEAGES (S19, S21, S28)
    # =========================================================================
    y1 = 3.25
    c27_base = 128386
    c27_genes = [
        (128386, 129726, -1, "proP\n(K03762)", "#0284c7", True, 0.21),
        (131011, 132444, -1, "ask\n(K00928)", "#f59e0b", True, 0.21),
        (132441, 133352, -1, "ectD\n(K10674)", "#d97706", True, 0.21),
        (133374, 133787, -1, "ectC\n(K06720)", "#b45309", True, -0.23),
        (133806, 135107, -1, "ectB\n(K00836)", "#d97706", True, 0.21),
        (135122, 135652, -1, "ectA\n(K06718)", "#f59e0b", True, -0.23),
        (135869, 136357, +1, "marR", "#475569", False, 0.21),
    ]
    ax_b.plot([0, 136357 - c27_base], [y1, y1], color="#94a3b8", lw=1.2, zorder=1)
    for s, e, st, lab, col, bld, y_off in c27_genes:
        draw_gene_arrow(ax_b, s - c27_base, e - c27_base, y1, st, col, height=0.22, label=lab, label_y_off=y_off, fontsize=6.4, bold=bld)
    ax_b.text(-180, y1 + 0.04, "Sphingomonas sp.\nC-27.9 (contig_261)", ha="right", va="center", fontsize=7.3, fontweight="bold", color="#0f172a")
    ax_b.text(8150, y1, "100% AA identity across\n6 assemblies; 0/5 refs (M00033)", ha="left", va="center", fontsize=6.5, color="#334155")

    y2 = 2.20
    pg_base = 1161414
    pg_genes = [
        (1161414, 1162412, +1, "proX / opuAC\n(K02002)", "#4f46e5", True, 0.21),
        (1162437, 1163303, +1, "proW / opuAB\n(K02001)", "#6366f1", True, -0.23),
        (1163303, 1164484, +1, "proV / opuAA\n(K02000)", "#818cf8", True, 0.21),
        (1164843, 1166537, +1, "HAMP sensor\n(K11525)", "#94a3b8", False, -0.23),
    ]
    ax_b.plot([0, 1166537 - pg_base], [y2, y2], color="#94a3b8", lw=1.2, zorder=1)
    for s, e, st, lab, col, bld, y_off in pg_genes:
        draw_gene_arrow(ax_b, s - pg_base, e - pg_base, y2, st, col, height=0.22, label=lab, label_y_off=y_off, fontsize=6.4, bold=bld)
    ax_b.text(-180, y2 + 0.04, "Aminipila sp.\nP-G.22 (contig_1219)", ha="right", va="center", fontsize=7.3, fontweight="bold", color="#0f172a")
    ax_b.text(8150, y2, "ProU/OpuA ABC operon;\npresent in 1/5 refs (S28)", ha="left", va="center", fontsize=6.5, color="#334155")

    y3 = 1.15
    nab_base = 3165590
    nab_genes = [
        (3165590, 3166228, -1, "kdpC\n(K01548)", "#0d9488", True, -0.23),
        (3166265, 3168322, -1, "kdpB\n(K01547, 685 aa)", "#0f766e", True, 0.21),
        (3168335, 3170035, -1, "Intact kdpA\n(K01546, 566 aa)", "#15803d", True, 0.21),
        (3170447, 3173104, -1, "kdpD sensor\n(K07646)", "#64748b", False, 0.21),
    ]
    ax_b.plot([0, 3173104 - nab_base], [y3, y3], color="#94a3b8", lw=1.2, zorder=1)
    for s, e, st, lab, col, bld, y_off in nab_genes:
        draw_gene_arrow(ax_b, s - nab_base, e - nab_base, y3, st, col, height=0.22, label=lab, label_y_off=y_off, fontsize=6.4, bold=bld)
    ax_b.text(-180, y3 + 0.04, "Tissierellales gen. nov.\nNaB-G.1★ (contig_5278)", ha="right", va="center", fontsize=7.3, fontweight="bold", color="#991b1b")
    ax_b.text(8150, y3, "Intact single-ORF kdpA;\n0/7 Clostridia refs (S20)", ha="left", va="center", fontsize=6.5, color="#334155")

    y4 = 0.10
    d16_base = 1189595
    # Alternating above/below for closely spaced kdpC / kdpA C-ORF / kdpA N-ORF
    d16_genes = [
        (1189595, 1190275, -1, "kdpE\n(K07667)", "#64748b", False, 0.21),
        (1190272, 1192941, -1, "kdpD\n(K07646)", "#64748b", False, 0.21),
        (1192961, 1193539, -1, "kdpC\n(K01548)", "#0d9488", True, 0.21),
        (1193552, 1194181, -1, "kdpA C-ORF\n(209 aa)", "#dc2626", True, -0.23),
        (1194214, 1195218, -1, "kdpA N-ORF\n(334 aa)", "#b91c1c", True, 0.21),
        (1195346, 1197295, -1, "kdpB\n(K01547)", "#0f766e", True, 0.21),
    ]
    ax_b.plot([0, 1197295 - d16_base], [y4, y4], color="#94a3b8", lw=1.2, zorder=1)
    for s, e, st, lab, col, bld, y_off in d16_genes:
        draw_gene_arrow(ax_b, s - d16_base, e - d16_base, y4, st, col, height=0.22, label=lab, label_y_off=y_off, fontsize=6.3, bold=bld)
    ax_b.text(-180, y4 + 0.04, "Oceanipulchritudinaceae\nD16_ont.3★ / pb.15", ha="right", va="center", fontsize=7.3, fontweight="bold", color="#991b1b")
    ax_b.text(8150, y4, "Split kdpA identical in\n3 ONT + 2 HiFi bins (S29)", ha="left", va="center", fontsize=6.5, color="#334155")

    ax_b.set_xlim(-2100, 11200)
    ax_b.set_ylim(-0.52, 3.82)
    ax_b.set_xticks([0, 2000, 4000, 6000, 8000])
    ax_b.set_xticklabels(["0 bp", "2,000 bp", "4,000 bp", "6,000 bp", "8,000 bp"], fontsize=7.2)
    ax_b.set_yticks([])
    ax_b.set_xlabel("Local neighborhood coordinate (bp from leftmost displayed CDS)", fontsize=8.0)
    ax_b.spines[["top", "right", "left"]].set_visible(False)

    # =========================================================================
    # PANEL C: SPLIT VS. INTACT CODING LOCI (S19, S33, S34)
    # =========================================================================
    fig.text(
        0.045, 0.468,
        "C  Split-gene audit: two true frameshifted pseudogenes (kdpA, ppgK) vs. one ONT homopolymer artifact (malQ) (S33, S34)",
        ha="left", va="bottom", fontweight="bold", fontsize=9.5, color="#0f172a"
    )

    # C1: Split kdpA (K01546)
    ax_c1.set_title("C1  True pseudogene: split kdpA (K01546)\nin D16_pb.15 (HiFi) & D16_ont.3 (ONT)", loc="left", fontsize=7.8, fontweight="bold", color="#0f172a", pad=5)
    ax_c1.plot([0, 1667], [0.52, 0.52], color="#94a3b8", lw=1.2)
    draw_gene_arrow(ax_c1, 0, 1005, 0.52, +1, "#b91c1c", height=0.22, label="N-ORF: 334 aa (HMM 122–437)", label_y_off=0.18, fontsize=6.4, bold=True, label_x=430)
    draw_gene_arrow(ax_c1, 1037, 1667, 0.16, +1, "#dc2626", height=0.22, label="C-ORF: 209 aa (HMM 470–677)", label_y_off=-0.19, fontsize=6.4, bold=True, label_x=1350)
    ax_c1.axvspan(955, 1037, color="#fca5a5", alpha=0.50, zorder=1)
    ax_c1.annotate(
        "82-nt overlap / 32-bp spacer\n(100% identical in 2 HiFi + 3 ONT)",
        xy=(1020, 0.55), xytext=(1320, 0.88),
        ha="center", va="center", fontsize=6.2, fontweight="semibold", color="#7f1d1d",
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.75)
    )
    ax_c1.set_xlim(-60, 1730)
    ax_c1.set_ylim(-0.30, 1.05)
    ax_c1.set_yticks([])
    ax_c1.set_xlabel("Nucleotide position across kdpA locus (bp)", fontsize=7.3)
    ax_c1.spines[["top", "right", "left"]].set_visible(False)

    # C2: Split ppgK (K00886)
    ax_c2.set_title("C2  True pseudogene: split ppgK (K00886)\nin Demequina sediminis D16_pb.20 (HiFi) & ont.1", loc="left", fontsize=7.8, fontweight="bold", color="#0f172a", pad=5)
    ax_c2.plot([0, 1505], [0.52, 0.52], color="#94a3b8", lw=1.2)
    draw_gene_arrow(ax_c2, 0, 867, 0.52, +1, "#b91c1c", height=0.22, label="N-ORF: 288 aa (HMM 93–370)", label_y_off=0.18, fontsize=6.4, bold=True, label_x=390)
    draw_gene_arrow(ax_c2, 893, 1505, 0.16, +1, "#dc2626", height=0.22, label="C-ORF: 203 aa (HMM 384–584)", label_y_off=-0.19, fontsize=6.4, bold=True, label_x=1200)
    ax_c2.axvspan(867, 893, color="#fca5a5", alpha=0.55, zorder=1)
    ax_c2.annotate(
        "26-bp frameshift gap\n(HiFi & ONT concordant; 0/25 refs)",
        xy=(880, 0.55), xytext=(1195, 0.88),
        ha="center", va="center", fontsize=6.2, fontweight="semibold", color="#7f1d1d",
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.75)
    )
    ax_c2.set_xlim(-60, 1570)
    ax_c2.set_ylim(-0.30, 1.05)
    ax_c2.set_yticks([])
    ax_c2.set_xlabel("Nucleotide position across ppgK locus (bp)", fontsize=7.3)
    ax_c2.spines[["top", "right", "left"]].set_visible(False)

    # C3: Technical homopolymer artifact in malQ (K00705)
    ax_c3.set_title("C3  ONT homopolymer artifact: malQ (K00705)\nin D16_ont.3 (8-G split) vs. D16_pb.15 (7-G intact)", loc="left", fontsize=7.8, fontweight="bold", color="#0f172a", pad=5)
    ax_c3.plot([0, 1588], [0.58, 0.58], color="#94a3b8", lw=1.2)
    draw_gene_arrow(ax_c3, 0, 864, 0.58, +1, "#d97706", height=0.20, label="ONT N-ORF: 287 aa", label_y_off=0.16, fontsize=6.3, bold=True, label_x=380)
    draw_gene_arrow(ax_c3, 880, 1588, 0.58, +1, "#f59e0b", height=0.20, label="ONT C-ORF: 235 aa", label_y_off=0.16, fontsize=6.3, bold=True, label_x=1250)
    ax_c3.plot([0, 1587], [0.10, 0.10], color="#94a3b8", lw=1.2)
    draw_gene_arrow(ax_c3, 0, 1587, 0.10, +1, "#0f766e", height=0.22, label="PacBio HiFi intact malQ: 528 aa (7-G run; 0/63 refs split)", label_y_off=-0.19, fontsize=6.3, bold=True)
    ax_c3.axvline(801, color="#dc2626", lw=1.2, ls="--")
    ax_c3.text(801, 0.99, "1-bp G insertion in ONT (8-G vs. 7-G)", ha="center", va="top", fontsize=6.3, color="#b91c1c", fontweight="bold")
    ax_c3.set_xlim(-60, 1650)
    ax_c3.set_ylim(-0.30, 1.05)
    ax_c3.set_yticks([0.10, 0.58])
    ax_c3.set_yticklabels(["HiFi", "ONT"], fontsize=7.0, fontweight="bold")
    ax_c3.set_xlabel("Nucleotide position across malQ locus (bp)", fontsize=7.3)
    ax_c3.spines[["top", "right"]].set_visible(False)

    # =========================================================================
    # PANEL D: PER-BASE READ DEPTH & PHRED BASE QUALITY (Q) PROFILES (S34, S34b)
    # =========================================================================
    fig.text(
        0.045, 0.228,
        "D  Per-base read depth and Phred base-quality (Q) profiles across split-gene junctions (S29, S34, S34b)",
        ha="left", va="bottom", fontweight="bold", fontsize=9.5, color="#0f172a"
    )

    def get_profile(lid):
        sub = [r for r in s34b if r["locus_id"] == lid]
        pos0 = int(sub[0]["position"])
        x = np.array([int(r["position"]) - pos0 for r in sub])
        depth = np.array([float(r["depth"]) for r in sub])
        qual = np.array([float(r["mean_base_qual"]) for r in sub])
        gap_idx = [i for i, r in enumerate(sub) if r["is_gap_feature"] == "True"]
        return x, depth, qual, gap_idx, pos0

    x_pb_k, d_pb_k, q_pb_k, g_pb_k, _ = get_profile("D16_pb15_kdpA_gap")
    x_on_k, d_on_k, q_on_k, g_on_k, _ = get_profile("D16_ont3_kdpA_gap")
    ax_d1.plot(x_pb_k, q_pb_k, color="#0f766e", lw=1.6, label="D16_pb.15 HiFi Q (69.5×, mean Q=38.4)")
    ax_d1.plot(x_on_k, q_on_k, color="#0284c7", lw=1.4, alpha=0.9, label="D16_ont.3 ONT Q (87.0×, mean Q=35.7)")
    if g_pb_k:
        ax_d1.axvspan(x_pb_k[g_pb_k[0]], x_pb_k[g_pb_k[-1]], color="#cbd5e1", alpha=0.45, label="32-bp kdpA noncoding spacer")
    ax_d1.set_ylim(10, 43)
    ax_d1.set_xlim(0, 65)
    ax_d1.set_ylabel("Mean base quality (Phred Q)", fontsize=7.5)
    ax_d1.set_xlabel("Window offset (bp; contig_156:1,819,850+)", fontsize=7.2)
    ax_d1.set_title("D1  kdpA junction: flat high Q in HiFi & ONT", loc="left", fontsize=7.8, fontweight="bold", pad=4)
    ax_d1.legend(loc="lower left", frameon=True, facecolor="white", fontsize=6.1)
    ax_d1.spines[["top", "right"]].set_visible(False)

    x_pb_p, d_pb_p, q_pb_p, g_pb_p, _ = get_profile("D16_pb20_ppgK_gap")
    ax_d2.plot(x_pb_p, q_pb_p, color="#0f766e", lw=1.6, label="D16_pb.20 HiFi Q (mean Q=38.3, MAPQ=60)")
    ax_d2.plot(x_pb_p, d_pb_p, color="#6d28d9", lw=1.3, ls="--", label="D16_pb.20 HiFi depth (17–19× spanning)")
    if g_pb_p:
        ax_d2.axvspan(x_pb_p[g_pb_p[0]], x_pb_p[g_pb_p[-1]], color="#cbd5e1", alpha=0.45, label="26-bp ppgK frameshift interval")
    ax_d2.set_ylim(10, 43)
    ax_d2.set_xlim(0, 70)
    ax_d2.set_ylabel("Phred Q / Read depth (×)", fontsize=7.5)
    ax_d2.set_xlabel("Window offset (bp; contig_49:964,530+)", fontsize=7.2)
    ax_d2.set_title("D2  ppgK junction: uniform HiFi Q & depth", loc="left", fontsize=7.8, fontweight="bold", pad=4)
    ax_d2.legend(loc="lower left", frameon=True, facecolor="white", fontsize=6.1)
    ax_d2.spines[["top", "right"]].set_visible(False)

    x_pb_m, d_pb_m, q_pb_m, g_pb_m, _ = get_profile("D16_pb15_malQ_site")
    x_on_m, d_on_m, q_on_m, g_on_m, _ = get_profile("D16_ont3_malQ_site")
    ax_d3.plot(x_pb_m[:51], q_pb_m[:51], color="#0f766e", lw=1.6, label="D16_pb.15 HiFi Q (64.0×, mean Q=38.0)")
    ax_d3.plot(x_on_m, q_on_m, color="#dc2626", lw=1.5, label="D16_ont.3 ONT Q (65.8×, dip to Q=12.1)")
    if g_on_m:
        bp_x = x_on_m[g_on_m[0]]
        ax_d3.axvline(bp_x, color="#dc2626", lw=1.1, ls=":")
        ax_d3.annotate(
            "ONT 8-G indel\n(Q = 12.06)",
            xy=(bp_x, 12.06), xytext=(bp_x + 7, 16.5),
            fontsize=6.3, fontweight="bold", color="#b91c1c",
            arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.8)
        )
    ax_d3.set_ylim(10, 43)
    ax_d3.set_xlim(0, 50)
    ax_d3.set_ylabel("Mean base quality (Phred Q)", fontsize=7.5)
    ax_d3.set_xlabel("Window offset (bp; contig_401:2,001,530+)", fontsize=7.2)
    ax_d3.set_title("D3  malQ site: ONT homopolymer Q collapse", loc="left", fontsize=7.8, fontweight="bold", pad=4)
    ax_d3.legend(loc="lower left", frameon=True, facecolor="white", fontsize=6.1)
    ax_d3.spines[["top", "right"]].set_visible(False)

    pdf_path = OUT / "comparative-loci.pdf"
    png_path = OUT / "comparative-loci.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=240)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


if __name__ == "__main__":
    build_figure_3()
