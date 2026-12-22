#!/usr/bin/env python3
"""KO categories with a split prediction only in public reference genomes.

Applies the rule of the split-prediction screen (two adjacent same-strand genes that match
one KO profile at score ratio >= 0.8 with profile matches overlapping by less than 30% of
the shorter match) to the profile-hit table and lists the categories that the screen of
enrichment representatives (Table S33) does not contain. Writes revision-20261221/.
"""
import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
with (ROOT / "analysis-phase2/metabolism-summary-v1/gene-profile-evidence.tsv").open(newline="") as h:
    ev = list(csv.DictReader(h, delimiter="\t"))
by = defaultdict(list)
for r in ev:
    if float(r["ratio"]) >= 0.8:
        by[r["genome"], r["contig"], r["ko"]].append((int(r["protein"].rsplit("_", 1)[1]), r))
enr, ref = defaultdict(set), defaultdict(set)
for (g, c, k), lst in by.items():
    lst.sort(key=lambda x: x[0])
    for (i, a), (j, b) in zip(lst, lst[1:]):
        if j - i == 1 and a["strand"] == b["strand"]:
            s1, e1, s2, e2 = (int(x) for x in (a["hmm_start"], a["hmm_end"], b["hmm_start"], b["hmm_end"]))
            if max(0, min(e1, e2) - max(s1, s2)) / max(1, min(e1 - s1, e2 - s2)) < 0.3:
                (ref if g.startswith(("GCA_", "GCF_")) else enr)[k].add(g)
with (ROOT / "analysis-phase2/argon-tests-v1/h6-candidate-split-ko-audit.tsv").open(newline="") as h:
    screen = {r["ko"]: r for r in csv.DictReader(h, delimiter="\t")}
assert set(enr) == set(screen) and all(len(enr[k]) == int(screen[k]["enr_genomes_with_split"]) for k in enr)
out = ROOT / "revision-20261221/split-screen-reference-only.tsv"
with out.open("w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n"); w.writerow(["ko", "reference_genomes_with_split", "reference_genomes"])
    for k in sorted(set(ref) - set(enr)): w.writerow([k, len(ref[k]), ";".join(sorted(ref[k]))])
print(out.name, len(set(ref) - set(enr)))
