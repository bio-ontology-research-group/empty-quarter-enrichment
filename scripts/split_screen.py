#!/usr/bin/env python3
"""Split-prediction screen over the profile-hit table (Table S33).

Two genes are a split of one KO when they are adjacent on the same strand, both match the
KO profile at score ratio >= 0.8, and their profile matches overlap by less than 30% of the
shorter match. A match below ratio 1.0 on a protein whose match at ratio >= 1.0 belongs to
another KO is a cross-match between related subunits of one operon and is left out.

Writes Table S33 (KO categories with a split in an enrichment representative, with their
split rate in the references) and revision-20261221/split-screen-reference-only.tsv.
`split_pairs()` is imported by coding_integrity_all_modules.py.
"""
import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S19 = "analysis-phase2/metabolism-summary-v1/gene-profile-evidence.tsv"
S33 = ROOT / "analysis-phase2/argon-tests-v1/h6-candidate-split-ko-audit.tsv"

def read_hits():
    with (ROOT / S19).open(newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))

def screened(hits):
    """Hits at ratio >= 0.8, without cross-matches of proteins assigned to another KO."""
    primary = defaultdict(set)
    for r in hits:
        if float(r["ratio"]) >= 1.0: primary[r["genome"], r["protein"]].add(r["ko"])
    return [r for r in hits if float(r["ratio"]) >= 0.8 and
            not (float(r["ratio"]) < 1.0 and primary[r["genome"], r["protein"]] - {r["ko"]})]

def split_pairs(hits):
    """(genome, ko, protein_1, protein_2) for every split among the screened hits."""
    by = defaultdict(list)
    for r in screened(hits):
        by[r["genome"], r["contig"], r["ko"]].append((int(r["protein"].rsplit("_", 1)[1]), r))
    out = []
    for (g, c, k), lst in by.items():
        lst.sort(key=lambda x: x[0])
        for (i, a), (j, b) in zip(lst, lst[1:]):
            if j - i == 1 and a["strand"] == b["strand"]:
                s1, e1, s2, e2 = (int(x) for x in (a["hmm_start"], a["hmm_end"], b["hmm_start"], b["hmm_end"]))
                if max(0, min(e1, e2) - max(s1, s2)) / max(1, min(e1 - s1 + 1, e2 - s2 + 1)) < 0.3:
                    out.append((g, k, a["protein"], b["protein"]))
    return out

def main():
    hits = read_hits()
    is_ref = lambda g: g.startswith(("GCA_", "GCF_"))
    encoding = {True: defaultdict(set), False: defaultdict(set)}
    for r in screened(hits): encoding[is_ref(r["genome"])][r["ko"]].add(r["genome"])
    split = {True: defaultdict(set), False: defaultdict(set)}
    for g, k, _, _ in split_pairs(hits): split[is_ref(g)][k].add(g)
    rows = []
    for k in split[False]:
        ne, te, nr, tr = len(split[False][k]), len(encoding[False][k]), len(split[True][k]), len(encoding[True][k])
        rate = nr / max(1, tr)
        rows.append({"ko": k, "enr_genomes_with_split": ne, "enr_genomes_encoding_ko": te,
                     "enr_split_rate": round(ne / max(1, te), 4), "ref_genomes_with_split": nr,
                     "ref_genomes_encoding_ko": tr, "ref_split_rate": round(rate, 4),
                     "is_zero_ref_split": nr == 0, "is_lt_5pct_ref_split": rate < 0.05, "is_lt_10pct_ref_split": rate < 0.10,
                     "enrichment_split_genomes": ";".join(sorted(split[False][k]))})
    rows.sort(key=lambda r: (r["ref_split_rate"], -r["enr_genomes_with_split"], r["ko"]))
    with S33.open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    only = sorted(set(split[True]) - set(split[False]))
    with (ROOT / "revision-20261221/split-screen-reference-only.tsv").open("w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n"); w.writerow(["ko", "reference_genomes_with_split", "reference_genomes"])
        for k in only: w.writerow([k, len(split[True][k]), ";".join(sorted(split[True][k]))])
    print("S33:", len(rows), "KO categories,", sum(r["enr_genomes_with_split"] for r in rows), "genome-KO occurrences,",
          len({g for v in split[False].values() for g in v}), "representatives,",
          sum(r["is_zero_ref_split"] for r in rows), "without reference split; reference-only:", len(only))

if __name__ == "__main__":
    main()
