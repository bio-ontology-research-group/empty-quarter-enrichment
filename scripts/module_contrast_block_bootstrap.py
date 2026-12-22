#!/usr/bin/env python3
"""Block bootstrap of the 26 focal-versus-reference contrasts of the 13 osmotic modules.

Focal lineages that share a reference genome or a GTDB family form one block; blocks are
resampled with replacement. Also tabulates the structure of the reference panels.

Reads the indexed tables, writes revision-20261221/*.tsv. No arguments.
"""
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "revision-20261221"
SEED, NBOOT = 20261221, 10000

def read(p):
    with (ROOT / p).open(newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))

def describe(v):
    v = np.asarray(v, float); m = v.mean(); se = stats.sem(v)
    k = stats.t.ppf(0.975, len(v) - 1) * se
    p = float(stats.ttest_1samp(v, 0).pvalue) if se > 0 else float("nan")
    return m, m - k, m + k, p

panels = [r for r in read("analysis-phase2/metabolism-summary-v1/reference-panels.tsv") if r["available"] == "True"]
refs = defaultdict(set)
for r in panels: refs[r["focal"]].add(r["reference"])
assert len(refs) == 26
modules = [r["module"] for r in read("analysis-phase2/argon-tests-v1/h5-osmotic-module-contrasts.tsv")]
calls = {}
for r in read("analysis-phase2/metabolism-summary-v1/module-matrix.tsv"):
    if r["threshold_ratio"] == "1.0" and r["module"] in modules:
        calls[r["genome"], r["module"]] = int(r["complete_lower"] == "True")
genomes = set(refs) | {g for s in refs.values() for g in s}

def deltas(c, m):
    return [c[f, m] - np.mean([c[g, m] for g in sorted(refs[f])]) for f in sorted(refs)]

# blocks: shared reference or same GTDB family
fam = {}
for r in read("rakpr/genomes.tsv"):
    if r["genome_id"] in refs:
        fam[r["genome_id"]] = next((x for x in r["gtdb_taxonomy"].split(";") if x.startswith("f__") and len(x) > 3), None)
focals = sorted(refs); parent = {f: f for f in focals}
def find(x):
    while parent[x] != x: x = parent[x]
    return x
for i, a in enumerate(focals):
    for b in focals[i + 1:]:
        if refs[a] & refs[b] or (fam.get(a) and fam.get(a) == fam.get(b)):
            parent[find(a)] = find(b)
blocks = defaultdict(list)
for i, f in enumerate(focals): blocks[find(f)].append(i)
blocks = list(blocks.values()); rng = np.random.default_rng(SEED)
boot = []
for m in modules:
    d = np.array(deltas(calls, m)); means = []
    for _ in range(NBOOT):
        pick = rng.integers(0, len(blocks), len(blocks))
        idx = [i for b in pick for i in blocks[b]]
        means.append(d[idx].mean())
    lo, hi = np.percentile(means, [2.5, 97.5]); t = describe(d)
    boot.append({"module": m, "n_lineages": 26, "n_blocks": len(blocks), "zero_contrasts": int((d == 0).sum()),
                 "mean_difference": f"{d.mean():.5f}", "t_ci95_lower": f"{t[1]:.5f}", "t_ci95_upper": f"{t[2]:.5f}",
                 "block_bootstrap_ci95_lower": f"{lo:.5f}", "block_bootstrap_ci95_upper": f"{hi:.5f}"})

pairs = read("analysis-phase2/metabolism-summary-v1/reference-panels.tsv")
pairs = [r for r in pairs if r["available"] == "True"]
noani = defaultdict(list)
for r in pairs: noani[r["focal"]].append(r["focal_ANI"] == "")
shared = defaultdict(set)
for r in pairs: shared[r["reference"]].add(r["focal"])
panel = [{"quantity": "focal-reference pairs", "value": len(pairs)},
         {"quantity": "pairs without a skani alignment at the 15% aligned-fraction floor", "value": sum(sum(v) for v in noani.values())},
         {"quantity": "panels without any skani alignment", "value": sum(all(v) for v in noani.values())},
         {"quantity": "references shared by two panels", "value": sum(len(v) > 1 for v in shared.values())},
         {"quantity": "pairs whose reference fails the GTDB CheckM2 criterion", "value": sum(r["gtdb_checkm2_qc_pass"] != "True" for r in pairs)},
         {"quantity": "blocks of focal lineages (shared reference or GTDB family)", "value": len(blocks)}]

OUT.mkdir(exist_ok=True)
for name, data in (("module-contrast-block-bootstrap.tsv", boot), ("reference-panel-structure.tsv", panel)):
    with (OUT / name).open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(data)
    print(name, len(data))
