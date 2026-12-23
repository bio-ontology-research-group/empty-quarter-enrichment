#!/usr/bin/env python3
"""Per-locus summary of the per-position read counts written by the cluster jobs.
Reads competitive_pileup.tsv and competitive_spanning.tsv in this
folder; writes competitive_summary.tsv."""
import csv
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = defaultdict(list)
for line in list((HERE / "competitive_pileup.tsv").open())[1:]:
    p = line.rstrip("\n").split("\t")
    rows[p[0]].append((p[1], int(p[2]), int(p[4]), int(p[5]), int(p[10])))
span = {p[0]: p[3] for p in (l.rstrip("\n").split("\t") for l in (HERE / "competitive_spanning.tsv").open())}
out = []
for label, v in rows.items():
    worst = min(v, key=lambda r: r[3] / r[2] if r[2] else 1)
    out.append({"locus": label, "contig": v[0][0], "window_start": v[0][1], "window_end": v[-1][1], "positions": len(v),
                "depth_min": min(r[2] for r in v), "depth_max": max(r[2] for r in v),
                "spanning_reads": span.get(label, ""),
                "positions_all_reads_agree": sum(r[2] > 0 and r[3] == r[2] for r in v),
                "positions_no_read_agrees": sum(r[2] > 0 and r[3] == 0 for r in v),
                "lowest_agreement_reads": f"{worst[3]}/{worst[2]}", "lowest_agreement_position": worst[1]})
with (HERE / "competitive_summary.tsv").open("w", newline="") as h:
    w = csv.DictWriter(h, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
print("competitive_summary.tsv", len(out))
