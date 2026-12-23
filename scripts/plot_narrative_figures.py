#!/usr/bin/env python3
"""Build the manuscript exhibits from indexed tables; no analysis inputs changed."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Patch, Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "publication-figures"
BLUE, ORANGE, GREEN, GREY = "#286a9b", "#cf7435", "#328578", "#aab3bb"
plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "axes.titlelocation": "left"})


def fmt_gtdb_taxon(name):
    """Italicize named bacterial genus/species epithets while keeping GTDB suffixes and placeholders upright."""
    parts = name.split()
    out = []
    for part in parts:
        if "_" in part:
            base, suffix = part.split("_", 1)
            if base.isalpha() and not base.isupper():
                out.append(rf"$\mathit{{{base}}}$_{suffix}")
            else:
                out.append(part)
        elif part.startswith("sp") and part[2:].isdigit():
            out.append(part)
        elif part.isalpha() and not part.isupper():
            out.append(rf"$\mathit{{{part}}}$")
        else:
            out.append(part)
    return " ".join(out)


def fmt_lineage_label(tax, mag_id):
    """Format concise genus-or-family taxonomy + bin identifier for Fig. 2A."""
    genus = tax.get("g", "")
    family = tax.get("f", "")
    if genus:
        base = genus.split("_", 1)[0]
        if base.isalpha() and not base.isupper():
            t = fmt_gtdb_taxon(genus)
        else:
            t = genus
    else:
        t = family or "Unclassified"
    return f"{t} ({mag_id})"


def read(path):
    with (ROOT / path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


INDEX = {r["table"]: r["path"] for r in read("table-index.tsv")}


def table(name):
    return read(INDEX[name])


def finish(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def title(ax, letter, text):
    ax.set_title(f"{letter}   {text}", fontweight="bold", fontsize=10, pad=13)


def study():
    fig = plt.figure(figsize=(8.5, 6.7), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25])
    ax = fig.add_subplot(gs[0, :])
    ax.axis("off")
    title(ax, "A", "From enrichment cultures to species representatives")
    boxes = [
        ("124 cultures", "2 sampling sites\n139 sequencing folders"),
        ("146 assemblies", "138 ONT + 8 HiFi\n1,036 exported genomes"),
        ("380 genomes", "CheckM2 >90% complete\nand <5% contamination"),
        ("93 species groups", "95% ANI, ≥65% AF\n26 species-unassigned"),
    ]
    for i, (head, body) in enumerate(boxes):
        x = .005 + i * .253
        ax.add_patch(Rectangle((x, .34), .235, .47, facecolor="#eef4f8",
                               edgecolor=BLUE, linewidth=1))
        ax.text(x + .117, .67, head, ha="center", weight="bold", fontsize=10.5)
        ax.text(x + .117, .48, body, ha="center", va="center", linespacing=1.7)
        if i < 3:
            ax.annotate("", (x + .252, .575), (x + .236, .575),
                        arrowprops={"arrowstyle": "->", "color": BLUE})
    ax.text(.005, .15, "Primary genomes also form 140 strain groups at 99.9% ANI.\n"
            "Repeated sequencing and repeated recovery are reconciled separately.",
            fontsize=10, color="#44515c", linespacing=1.7)
    ax = fig.add_subplot(gs[1, 0])
    rows = [r for r in table("S6") if r["cohort"] == "primary" and
            r["ani_threshold"] == "95" and r["genome"] == r["representative"]]
    assert len(rows) == 93
    counts = defaultdict(Counter)
    for r in rows:
        tax = dict(x.split("__", 1) for x in r["classification"].split(";"))
        counts[tax["p"]]["assigned" if tax["s"] else "unassigned"] += 1
    names = sorted(counts, key=lambda p: -sum(counts[p].values()))
    y = np.arange(len(names))
    assigned = [counts[p]["assigned"] for p in names]
    unassigned = [counts[p]["unassigned"] for p in names]
    ax.barh(y, assigned, color=GREY, label="Species-assigned")
    ax.barh(y, unassigned, left=assigned, color=BLUE, label="Species-unassigned")
    ax.set_yticks(y, names)
    ax.invert_yaxis()
    ax.set_xlabel("95% ANI species groups")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    title(ax, "B", "Taxonomic breadth")
    ax = fig.add_subplot(gs[1, 1])
    rows = sorted(table("S7"), key=lambda r: (-int(r["recorded_names"]), r["component"]))[:8]
    labels, a, b = [], [], []
    for r in rows:
        tax = json.loads(r["taxa"])[0].split(";")[-1][3:]
        labels.append(fmt_gtdb_taxon(tax))
        names = json.loads(r["names"])
        a.append(sum(n.startswith("41-") for n in names))
        b.append(sum(n.startswith("60-") for n in names))
        assert a[-1] + b[-1] == int(r["recorded_names"])
    y = np.arange(len(rows))
    ax.barh(y, a, color=BLUE, label="Site 41")
    ax.barh(y, b, left=a, color=ORANGE, label="Site 60")
    ax.set_yticks(y, labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Distinct recorded culture names")
    ax.set_xlim(0, 15)
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    title(ax, "C", "Repeated lineage recovery")
    finish(fig, "study-recovery")


MODULES = {
    "M00033": "Ectoine synthesis", "M00555": "Betaine synthesis",
    "OtsAB": "Trehalose (OtsAB)", "M00565": "Trehalose (TreYZ)",
    "TreS": "Trehalose (TreS)", "KdpABC": "KdpABC",
    "TrkKtr": "Trk/Ktr", "ProU": "ProU/OpuA",
    "OpuA": "OpuB/OpuC", "ProP": "ProP", "BCCT": "BCCT",
    "M00919": "Ectoine degradation", "M00975": "Betaine degradation",
}


def repertoire():
    fig = plt.figure(figsize=(9.5, 8.2), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1], height_ratios=[3.3, 1])
    ax = fig.add_subplot(gs[:, 0])
    focal = sorted(table("S10"), key=lambda r: (r["classification"], r["mag_id"]))
    calls = {(r["genome"], r["module"]): r["complete_lower"] == "True"
             for r in table("S18") if r["threshold_ratio"] == "1.0"}
    mids = list(MODULES)
    matrix = [[calls[r["mag_id"], m] for m in mids] for r in focal]
    from matplotlib.colors import ListedColormap
    ax.imshow(matrix, cmap=ListedColormap(["#edf0f2", BLUE]), aspect="auto",
              interpolation="none", vmin=0, vmax=1)
    labels = []
    for i, r in enumerate(focal):
        tax = dict(x.split("__", 1) for x in r["classification"].split(";"))
        labels.append(fmt_lineage_label(tax, r["mag_id"]))
        if r["mag_id"] == "D16_ont.3":
            ax.add_patch(Rectangle((mids.index("KdpABC")-.5, i-.5), 1, 1,
                                   fill=False, edgecolor=ORANGE, linewidth=2.5))
        elif r["mag_id"] == "C-27.9":
            for mod_id in ("M00033", "KdpABC", "ProP"):
                ax.add_patch(Rectangle((mids.index(mod_id)-.5, i-.5), 1, 1,
                                       fill=False, edgecolor="#2ca25f", linewidth=2.5))
    ax.set_yticks(np.arange(len(focal)), labels, fontsize=8)
    short = ["EctABC", "BetAB", "OtsAB", "TreYZ", "TreS", "KdpABC",
             "Trk/Ktr", "ProU/OpuA", "OpuB/OpuC", "ProP", "BCCT",
             "Ectoine deg.", "Betaine deg."]
    ax.set_xticks(np.arange(len(mids)), short, rotation=90, fontsize=9)
    title(ax, "A", "26 unassigned lineages")
    ax = fig.add_subplot(gs[0, 1])
    summaries = read("revision-20261020/integrity-summary.tsv")
    for spec, color, offset in [("annotation", BLUE, -.11),
                                ("split_kdpA_excluded", ORANGE, .11)]:
        rows = {r["endpoint"]: r for r in summaries if r["specification"] == spec}
        for i, m in enumerate(mids):
            r = rows[m]
            mean, lo, hi = (float(r[k]) for k in
                            ["mean_difference", "ci95_lower", "ci95_upper"])
            ax.errorbar(mean, i+offset, xerr=[[mean-lo], [hi-mean]], fmt="o",
                        color=color, markersize=4, capsize=2,
                        label=spec if i == 0 else None)
    ax.set_yticks(np.arange(len(mids)), MODULES.values(), fontsize=9)
    ax.invert_yaxis()
    ax.axvline(0, color="#707880", ls=":", lw=1)
    ax.set_xlabel("Focal − reference-panel prevalence\nMean and 95% confidence interval")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color=BLUE, marker="o", label="Annotation"),
                       Line2D([], [], color=ORANGE, marker="o", label=r"Split-$\mathit{kdpA}$ sensitivity")],
              frameon=False, fontsize=9, loc="upper center",
              bbox_to_anchor=(.5, -.18), ncol=2)
    title(ax, "B", "Panel-matched contrasts")
    ax = fig.add_subplot(gs[1, 1])
    for i, r in enumerate(table("S32c")):
        mean, lo, hi = (float(r[k]) for k in
                        ["intercept_delta_pi", "ci95_lower", "ci95_upper"])
        ax.errorbar(mean, i, xerr=[[mean-lo], [hi-mean]], fmt="o",
                    color=BLUE, markersize=4, capsize=2)
    ax.set_yticks(range(5), ["Core KOs", "GC/length-adjusted",
                            "Strict single-copy", "HQ references",
                            "Whole proteome"], fontsize=9)
    ax.invert_yaxis()
    ax.axvline(0, color="#707880", ls=":", lw=1)
    ax.set_xlabel("Focal − reference pI (pH units); 95% CI")
    title(ax, "C", "Proteome pI contrasts")
    finish(fig, "osmotic-repertoires")


def replicon():
    fig = plt.figure(figsize=(8.5, 7.8), layout="constrained")
    gs = fig.add_gridspec(3, 1, height_ratios=[1, 1.2, 1.7])
    ax = fig.add_subplot(gs[0])
    features = read("revision-20261020/replicon-features.tsv")
    # Labels integrate the locus adjudication with the exact Bakta coordinates.
    # Empty Bakta gene-name fields are retained unchanged in S41.
    gene_labels = {85165: "kdpF", 85268: "kdpA", 86985: "kdpB", 89027: "kdpC",
                   128386: "proP", 131011: "ask", 132441: "ectD",
                   133374: "ectC", 133806: "ectB", 135122: "ectA"}
    assert set(gene_labels) <= {int(r["start"]) for r in features}
    for r in features:
        start, end = int(r["start"])/1000, int(r["end"])/1000
        gene = gene_labels.get(int(r["start"]), r["gene"])
        color = ORANGE if gene.startswith("kdp") else GREEN if gene.startswith("ect") or gene == "ask" else BLUE if gene == "proP" else GREY
        y = .2 if r["strand"] == "+" else -.2
        ax.plot([start, end], [y, y], color=color, lw=5, solid_capstyle="butt")
    for x, label, color in [(87.4, "kdpFABC", ORANGE), (129, "proP", BLUE),
                            (133, "ectABC–ectD–ask", GREEN),
                            (152, "Partition / replication", "#44515c")]:
        level = 1.3 if x == 133 else .8
        ax.annotate(label, (x, .3), (x, level), ha="center", color=color,
                    fontsize=9, arrowprops={"arrowstyle": "-", "color": color})
    ax.set(xlim=(0, 193.401), ylim=(-.65, 1.8), xlabel="Position on circular secondary replicon (kb)")
    ax.set_yticks([-.2, .2], ["−", "+"])
    title(ax, "A", "One 193,401-bp molecule links synthesis and transport")
    ax = fig.add_subplot(gs[1])
    selected = [r for r in features if 127000 < int(r["start"]) < 137000]
    for r in selected:
        a, b = int(r["start"])/1000, int(r["end"])/1000
        forward = r["strand"] == "+"
        gene = gene_labels.get(int(r["start"]), r["gene"])
        color = GREEN if gene.startswith("ect") or gene == "ask" else BLUE if gene == "proP" else GREY
        ax.add_patch(FancyArrow(a if forward else b, 0, (b-a)*(1 if forward else -1),
                               0, width=.23, head_width=.45,
                               head_length=min(.18, (b-a)/2), length_includes_head=True,
                               color=color))
        if gene:
            ax.text((a+b)/2, .4 if gene != "ectC" else -.65,
                    gene, ha="center", fontsize=9, fontstyle="italic")
    ax.set(xlim=(127.5, 137), ylim=(-1, 1), xlabel="Replicon position (kb)", yticks=[])
    title(ax, "B", "Linked compatible-solute transport and synthesis genes")
    ax = fig.add_subplot(gs[2])
    rows = table("S23")
    keys = [("C-13", "ont"), ("C-23", "ont"), ("C-27", "ont"),
            ("C-29", "ont"), ("D13", "ont"), ("D13", "pb")]
    labels = []
    for i, key in enumerate(keys):
        sub = [r for r in rows if (r["sample"], r["platform"]) == key and float(r["pident"]) >= 99]
        covered = np.zeros(193401, dtype=bool)
        for r in sub:
            start, end = sorted([int(r["qstart"]), int(r["qend"])])
            covered[start-1:end] = True
            ax.plot([start/1000, end/1000], [i, i], color=BLUE if key[1] == "ont" else ORANGE, lw=9, solid_capstyle="butt")
        circular = any(r["assembly_info"].split(";")[3] == "Y" for r in sub)
        labels.append(f'{key[0]} {"ONT" if key[1]=="ont" else "HiFi"}' +
                      ("  ○" if circular else ""))
        ax.text(198, i, f"{covered.mean()*100:.2f}%", va="center", fontsize=9)
    for start, end, color in [(85.165, 89.614, ORANGE), (128.386, 129.726, BLUE),
                               (131.011, 135.652, GREEN)]:
        ax.axvspan(start, end, color=color, alpha=.15)
    ax.set_yticks(range(6), labels)
    ax.invert_yaxis()
    ax.set(xlim=(0, 222), xlabel="Position on C-27.9 replicon (kb)")
    ax.set_xticks([0, 50, 100, 150, 193.4])
    title(ax, "C", "Sequence recovered in six assemblies from five cultures")
    ax.text(.0, -.3, "○ Flye circularity flag; bars show aligned query intervals (≥99% identity).",
            transform=ax.transAxes, fontsize=9)
    finish(fig, "replicon-organization")


def coding():
    fig, axes = plt.subplots(2, 2, figsize=(8.5, 7.5), layout="constrained",
                             gridspec_kw={"height_ratios": [1, 1.5]})
    ax = axes[0, 0]
    title(ax, "A", r"Read-supported split $\mathit{kdpA}$")
    for a, width, label in [(0, 1005, "334 aa"), (1037, 630, "209 aa")]:
        ax.add_patch(FancyArrow(a, .8, width, 0, width=.25,
                               head_width=.45, head_length=65,
                               length_includes_head=True, color=BLUE))
        ax.text(a+width/2, 1.2, label, ha="center", fontsize=11)
    ax.annotate("32-bp gap", (1021, .65), (1021, -.1), ha="center",
                arrowprops={"arrowstyle": "-", "color": GREY})
    ax.text(0, -.7, "Identical 5,335-bp region in five genomes\n"
            "69 HiFi reads span the junction window", linespacing=1.7)
    ax.set(xlim=(-40, 1750), ylim=(-1.1, 1.7), yticks=[], xticks=[])
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax = axes[0, 1]
    title(ax, "B", r"Supporting split: $\mathit{ppgK}$")
    for a, width, label in [(0, 867, "288 aa"), (893, 612, "203 aa")]:
        ax.add_patch(FancyArrow(a, .8, width, 0, width=.25,
                               head_width=.45, head_length=60,
                               length_includes_head=True, color=GREEN))
        ax.text(a+width/2, 1.2, label, ha="center", fontsize=11)
    ax.annotate("26-bp gap", (880, .65), (880, -.1), ha="center",
                arrowprops={"arrowstyle": "-", "color": GREY})
    ax.text(0, -.7, "$\\mathit{Demequina\\ sediminis}$\n17 HiFi reads span the junction window", linespacing=1.7)
    ax.set(xlim=(-40, 1610), ylim=(-1.1, 1.7), yticks=[], xticks=[])
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)
    pileup = table("S34b")
    ax = axes[1, 0]
    title(ax, "C", r"Base qualities across the $\mathit{kdpA}$ gap")
    for locus, origin, color, label in [
            ("D16_pb15_kdpA_gap", 1819866, BLUE, "HiFi: 69 spanning reads"),
            ("D16_ont3_kdpA_gap", 1194182, ORANGE, "ONT: 87 spanning reads")]:
        sub = [r for r in pileup if r["locus_id"] == locus]
        assert sub, locus
        ax.plot([int(r["position"])-origin for r in sub],
                [float(r["mean_base_qual"]) for r in sub], color=color, label=label)
    ax.axvspan(0, 31, color=GREY, alpha=.2)
    ax.set(xlabel="Position relative to gap start (bp)",
           ylabel="Mean Phred base quality", ylim=(0, 45))
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax = axes[1, 1]
    title(ax, "D", r"Platform-associated $\mathit{malQ}$ insertion")
    for locus, origin, color, label in [
            ("D16_pb15_malQ_site", 2627235, BLUE, "HiFi: intact 528-aa CDS"),
            ("D16_ont3_malQ_site", 2001554, ORANGE, "ONT: split coding prediction")]:
        sub = [r for r in pileup if r["locus_id"] == locus]
        assert sub, locus
        ax.plot([int(r["position"])-origin for r in sub],
                [float(r["mean_base_qual"]) for r in sub], color=color, label=label)
    ax.axvline(0, color=GREY, ls=":", lw=1)
    ax.set(xlabel="Position relative to corresponding site (bp)",
           ylabel="Mean Phred base quality", ylim=(0, 55))
    ax.text(.04, .95, "ONT   CCCCAGGTACT\nHiFi  CCCCA-GTACT",
            transform=ax.transAxes, va="top", fontfamily="DejaVu Sans Mono", fontsize=9)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    finish(fig, "coding-integrity")


def supplementary():
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), layout="constrained")
    ax = axes[0]
    title(ax, "A", "Span differences ≥100 kb")
    rows = table("S30c")
    # Canonical-culture contrasts retain dependence among pairs sharing genomes.
    select = [rows[0], next(r for r in rows if r["category"] == "L2_between_folder_same_culture_reseq_canonical_alias"),
              next(r for r in rows if r["category"] == "L3_L4_cross_culture_combined_canonical_alias")]
    for i, r in enumerate(select):
        n, k = int(r["pair_count"]), int(r["pairs_gt_100kb"])
        ax.bar(i, 100*k/n, color=[BLUE, GREEN, ORANGE][i])
        ax.text(i, 100*k/n+.6, f"{k}/{n}", ha="center")
    ax.set_xticks(range(3), ["Same-folder\nplatform", "Same-culture\nresequencing", "Cross-culture"])
    ax.set(ylabel="Pairs with span difference ≥100 kb (%)", ylim=(0, 26))
    ax = axes[1]
    title(ax, "B", "Contig-to-assembly accounting")
    c = Counter(r["status"] for r in table("S30"))
    values = [c["BINNED_PRESENT"], c["BINNING_DROPOUT"],
              sum(v for k, v in c.items() if k not in ["BINNED_PRESENT", "BINNING_DROPOUT", "ASSEMBLY_ABSENT_CANDIDATE"]),
              c["ASSEMBLY_ABSENT_CANDIDATE"]]
    ax.barh(range(4), values, color=[GREY, BLUE, GREEN, ORANGE])
    ax.set_yticks(range(4), ["In target bin", "Elsewhere in assembly",
                            "Low-depth / fragmented", "Unaligned candidate"])
    ax.invert_yaxis()
    for i, value in enumerate(values):
        ax.text(value+8, i, str(value), va="center")
    ax.set(xlim=(0, 780), xlabel="Contig-comparison rows (total 834)")
    finish(fig, "supplement-span-accounting")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), layout="constrained")
    rows = [r for r in table("S8") if r["design"] == "primary99.9"]
    for ax, endpoint, letter, label in zip(axes, ["name_breadth", "substrate_breadth"],
                                         ["A", "B"], ["Recorded culture breadth", "Listed-substrate breadth"]):
        by_genus = defaultdict(list)
        for row in rows:
            if row["genus"]:
                by_genus[row["genus"]].append(row)
        eligible = [r for group in by_genus.values()
                    if len(group) >= 2 and len({r[endpoint] for r in group}) > 1
                    for r in group]
        target = next(r for r in table("S9") if r["design"] == "primary99.9"
                      and r["endpoint"] == endpoint and r["predictor"] == "log_genome_size")
        assert len(eligible) == int(target["units"])
        scatter = ax.scatter([float(r["genome_bp"])/1e6 for r in eligible],
                             [int(r[endpoint]) for r in eligible],
                             c=[int(r["core_count"]) for r in eligible], cmap="viridis",
                             s=35, alpha=.7, vmin=0, vmax=4)
        ax.set(xlabel="Representative genome size (Mb)", ylabel=label)
        title(ax, letter, f'{label} (n = {len(eligible)})')
    fig.colorbar(scatter, ax=axes, label="Local osmotic core count", shrink=.7)
    finish(fig, "supplement-recovery")

    # Figure S3: Current contexts of historical protein sequences (from Table S4)
    rr = table("S4")
    fig, axs = plt.subplots(3, 1, figsize=(8.8, 6.4), layout="constrained")
    panel_specs = [
        ("CAMFNPGI_12077", "D26_ont.1",
         r"A   $\mathit{Bacillus\ paranthracis}$ (D26_ont.1): $\mathit{kdpFABC}$ and adjacent two-component $\mathit{kdpDE}$ locus"),
        ("DMGMFDBL_06656", "D23_ont.3",
         r"B   $\mathit{Prescottella}$ sp. (D23_ont.3 / MO-5.3): betaine/choline transport and $\mathit{betAB}$ locus"),
        ("EALMDBLB_01913", "D13_ont.29",
         r"C   $\mathit{Chromohalobacter\ israelensis}$ (D13_ont.29): trehalose biosynthesis ($\mathit{otsAB}$) neighborhood"),
    ]
    for ax, (candidate, g, ptitle) in zip(axs, panel_specs):
        rows_p = [
            r for r in rr
            if r["candidate"] == candidate and r["mag_id"] == g and abs(int(r["cds_offset"])) <= 5
        ]
        assert rows_p, (candidate, g)
        lo = min(int(r["start"]) for r in rows_p)
        hi = max(int(r["end"]) for r in rows_p)
        span = hi - lo
        ax.axhline(0, color="#cbd5e1", lw=1.2, zorder=1)
        for idx_r, r in enumerate(rows_p):
            focal = int(r["cds_offset"]) == 0
            prod_l = r["product"].lower()
            isf = "subunit" in prod_l and ("f subunit" in prod_l or "subunit f" in prod_l)
            core = any(
                k in r["ko"]
                for k in ["K01546", "K01547", "K01548", "K00108", "K00130", "K00697", "K01087", "K02168"]
            )
            color = "#dc2626" if focal else ("#15803d" if isf else ("#0284c7" if core else "#94a3b8"))
            start, end = int(r["start"]), int(r["end"])
            dx = (end - start + 1) * (1 if r["strand"] == "+" else -1)
            ax.add_patch(
                FancyArrow(
                    start if dx > 0 else end, 0, dx, 0,
                    width=0.14, head_width=0.25,
                    head_length=min(abs(dx) * 0.35, span * 0.025),
                    length_includes_head=True, facecolor=color,
                    edgecolor="#0f172a", linewidth=0.45, zorder=3,
                )
            )
            tag_txt = "kdpF" if isf else (f"{int(r['cds_offset']):+d}" if not focal else "0 (focal)")
            y_lbl = 0.21 if idx_r % 2 == 0 else -0.24
            va_lbl = "bottom" if y_lbl > 0 else "top"
            ax.text(
                (start + end) / 2, y_lbl, tag_txt,
                ha="center", va=va_lbl, fontsize=8.5,
                fontweight="bold" if (focal or isf) else "normal", color="#0f172a",
            )
        ax.set_xlim(lo - span * 0.03, hi + span * 0.03)
        ax.set_ylim(-0.44, 0.48)
        ax.set_yticks([])
        ax.set_title(ptitle, loc="left", fontsize=9.5, weight="bold", color="#0f172a")
        ax.ticklabel_format(style="plain", axis="x", useOffset=False)
        ax.set_xlabel("Contig coordinate (bp)", fontsize=8.8)
        ax.spines["left"].set_visible(False)
    fig.legend(
        handles=[
            Patch(facecolor="#dc2626", edgecolor="#0f172a", linewidth=0.5, label="Focal candidate CDS (offset 0)"),
            Patch(facecolor="#15803d", edgecolor="#0f172a", linewidth=0.5, label="Bakta-called kdpF subunit"),
            Patch(facecolor="#0284c7", edgecolor="#0f172a", linewidth=0.5, label="Osmotic core / choline transport CDS"),
            Patch(facecolor="#94a3b8", edgecolor="#0f172a", linewidth=0.5, label="Flanking neighboring CDS"),
        ],
        loc="outside lower center", ncol=2, frameon=True,
        facecolor="white", edgecolor="#cbd5e1", fontsize=8.5,
    )
    finish(fig, "current-gene-maps-print")

    # Figure S4: Directional exact-protein concordance in 32 ONT/HiFi pairs (from Table S14)
    pp = table("S14")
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

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.5, 4.1), layout="constrained")
    bins_lo = [0, 50, 100, 300]
    bin_labels = ["<50 aa", "50–99 aa", "100–299 aa", "≥300 aa"]

    for platform, offset, color in [("ONT", -0.20, BLUE), ("PacBio HiFi", 0.20, GREEN)]:
        vals = [100.0 * tot[(platform, n)][1] / tot[(platform, n)][0] for n in bins_lo]
        ax1.bar([i + offset for i in range(4)], vals, width=0.36, color=color, alpha=0.92, label=platform)
        for i, n in enumerate(bins_lo):
            k_cnt, n_cnt = tot[(platform, n)][1], tot[(platform, n)][0]
            ax1.text(
                i + offset, vals[i] - 3.5, f"{vals[i]:.1f}% ({k_cnt:,}/{n_cnt:,})",
                ha="center", va="top", fontsize=8.0, color="white", fontweight="bold", rotation=90,
            )

    ax1.set_xticks(range(4), bin_labels, fontsize=8.8)
    ax1.set_ylim(0, 106)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Exact protein sequence match in paired bin (%)")
    title(ax1, "A", "Pooled amino-acid concordance")
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.2)

    rng = np.random.default_rng(42)
    for platform, offset, color in [("ONT", -0.18, BLUE), ("PacBio HiFi", 0.18, GREEN)]:
        for i, n in enumerate(bins_lo):
            pts = np.array(pair_vals[(platform, n)])
            jitter = rng.uniform(-0.08, 0.08, size=len(pts))
            ax2.scatter(
                np.full(len(pts), i + offset) + jitter, pts,
                s=22, color=color, alpha=0.60, edgecolors="none", label=platform if i == 0 else None,
            )
            med = float(np.median(pts))
            q25, q75 = float(np.percentile(pts, 25)), float(np.percentile(pts, 75))
            ax2.plot([i + offset - 0.11, i + offset + 0.11], [med, med], color="#0f172a", lw=1.8, zorder=4)
            ax2.plot([i + offset, i + offset], [q25, q75], color="#0f172a", lw=1.2, zorder=4)

    ax2.set_xticks(range(4), bin_labels, fontsize=8.8)
    ax2.set_ylim(68, 101)
    ax2.set_ylabel("Pair-level exact match (% across n = 32 pairs)")
    title(ax2, "B", "Pair-level distribution (median & IQR)")
    ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.2)
    finish(fig, "platform-concordance-print")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    study()
    repertoire()
    replicon()
    coding()
    supplementary()
