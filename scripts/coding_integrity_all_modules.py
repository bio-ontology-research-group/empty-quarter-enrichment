#!/usr/bin/env python3
"""Coding-integrity rules applied to every focal and reference genome and all 13 osmotic modules.

Each profile hit (score ratio >= 1.0) of a KO is classed from its gene prediction:
  edge      the gene runs off a contig end (Prodigal partial != 00): an assembly limit;
  split     the gene is complete at both ends and is one of two adjacent genes on the same
            strand whose hits to the same KO profile (score ratio >= 0.8) overlap by less than
            30% of the shorter hit, the rule of the split-prediction screen: an internal split;
  intact    otherwise.
Specifications:
  annotation        a KO is present with any hit (the calls of the module matrix);
  internal          a KO is present with an intact or an edge hit;
  internal_and_edge a KO is present only with an intact hit.
Modules are re-evaluated from their definitions; the annotation specification must
reproduce the module matrix exactly. Reads indexed tables, writes revision-20261221/*.tsv.
"""
import csv, json, re
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "revision-20261221"

def read(p):
    with (ROOT / p).open(newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))

def parse(text):
    """KEGG module definition -> nested ('and'|'or', items); '-' marks an optional subunit."""
    t = re.findall(r"K\d{5}|[(),+\- ]", text); pos = 0
    def level(seps):
        nonlocal pos
        sep, rest = seps[0], seps[1:]
        def item():
            nonlocal pos
            if rest: return level(rest)
            if t[pos] == "(":
                pos += 1; r = level(" ,+"); pos += 1; return r
            k = t[pos]; pos += 1; return k
        items = [item()]
        while pos < len(t) and (t[pos] == sep or (sep == "+" and t[pos] == "-")):
            optional = t[pos] == "-"; pos += 1; x = item()
            if not optional: items.append(x)
        return (("or" if sep == "," else "and"), items) if len(items) > 1 else items[0]
    return level(" ,+")

def holds(node, kos):
    if isinstance(node, str): return node in kos
    return (all if node[0] == "and" else any)(holds(x, kos) for x in node[1])

defs = json.loads((ROOT / "analysis-phase2/module-definitions-v1/modules.json").read_text())
defs.update(json.loads((ROOT / "analysis-phase2/module-definitions-v1/component-rules.json").read_text()))
modules = [r["module"] for r in read("analysis-phase2/argon-tests-v1/h5-osmotic-module-contrasts.tsv")]
tree = {m: parse(defs[m]["definition"]) for m in modules}
module_kos = {k for m in modules for k in re.findall(r"K\d{5}", defs[m]["definition"])}

refs = defaultdict(set)
for r in read("analysis-phase2/metabolism-summary-v1/reference-panels.tsv"):
    if r["available"] == "True": refs[r["focal"]].add(r["reference"])
assert len(refs) == 26
genomes = set(refs) | {g for s in refs.values() for g in s}

evidence = [r for r in read("analysis-phase2/metabolism-summary-v1/gene-profile-evidence.tsv")
            if r["genome"] in genomes and r["ko"] in module_kos]
by_locus = defaultdict(list)
for r in evidence:
    if float(r["ratio"]) >= 0.8:
        by_locus[r["genome"], r["contig"], r["ko"]].append((int(r["protein"].rsplit("_", 1)[1]), r))
split = set()
for (g, c, k), lst in by_locus.items():
    lst.sort(key=lambda x: x[0])
    for (i, a), (j, b) in zip(lst, lst[1:]):
        if j - i == 1 and a["strand"] == b["strand"]:
            s1, e1, s2, e2 = (int(x) for x in (a["hmm_start"], a["hmm_end"], b["hmm_start"], b["hmm_end"]))
            if max(0, min(e1, e2) - max(s1, s2)) < 0.3 * min(e1 - s1, e2 - s2):
                split |= {(g, a["protein"], k), (g, b["protein"], k)}
hits = [r for r in evidence if float(r["ratio"]) >= 1.0]

def klass(r):
    if "partial=00" not in r["prodigal_attributes"]: return "edge"
    return "split" if (r["genome"], r["protein"], r["ko"]) in split else "intact"

SPECS = {"annotation": {"intact", "edge", "split"}, "internal": {"intact", "edge"}, "internal_and_edge": {"intact"}}
present = {s: defaultdict(set) for s in SPECS}
counts = defaultdict(lambda: defaultdict(int))
for r in hits:
    c = klass(r); counts["focal" if r["genome"] in refs else "reference"][c] += 1
    for s, ok in SPECS.items():
        if c in ok: present[s][r["genome"]].add(r["ko"])
calls = {s: {(g, m): int(holds(tree[m], present[s][g])) for g in genomes for m in modules} for s in SPECS}

matrix = {(r["genome"], r["module"]): int(r["complete_lower"] == "True")
          for r in read("analysis-phase2/metabolism-summary-v1/module-matrix.tsv")
          if r["threshold_ratio"] == "1.0" and r["module"] in modules and r["genome"] in genomes}
assert matrix == calls["annotation"], "definitions do not reproduce the module matrix"

rows, changed = [], []
for s in SPECS:
    for m in modules:
        c = calls[s]
        d = np.array([c[f, m] - np.mean([c[g, m] for g in sorted(refs[f])]) for f in sorted(refs)])
        se = stats.sem(d); k = stats.t.ppf(0.975, len(d) - 1) * se
        pos, neg = int((d > 0).sum()), int((d < 0).sum())
        lost = [g for g in sorted(genomes) if calls["annotation"][g, m] and not c[g, m]]
        rows.append({"specification": s, "module": m, "n_lineages": len(d), "mean_difference": f"{d.mean():.5f}",
                     "ci95_lower": f"{d.mean() - k:.5f}", "ci95_upper": f"{d.mean() + k:.5f}",
                     "positive": pos, "negative": neg, "zero": len(d) - pos - neg,
                     "p_sign": f"{stats.binomtest(pos, pos + neg, 0.5).pvalue:.4f}" if pos + neg else "1.0000",
                     "focal_calls_lost": sum(g in refs for g in lost), "reference_calls_lost": sum(g not in refs for g in lost)})
        if s != "annotation":
            changed += [{"specification": s, "module": m, "genome": g, "role": "focal" if g in refs else "reference"} for g in lost]
hit_rows = [{"role": role, **{c: counts[role][c] for c in ("intact", "edge", "split")}} for role in ("focal", "reference")]

for name, data in (("coding-integrity-all-modules.tsv", rows), ("coding-integrity-calls-lost.tsv", changed),
                   ("coding-integrity-hit-classes.tsv", hit_rows)):
    with (OUT / name).open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(data)
    print(name, len(data))
