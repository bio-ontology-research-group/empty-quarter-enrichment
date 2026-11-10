#!/usr/bin/env python3
"""Recompute a targeted coding-integrity sensitivity from the frozen study tables.

Only the validated split kdpA call in D16_ont.3 changes. The original annotation
matrix is immutable. This is a targeted sensitivity, not a genome-wide ORF audit.
Run with --check to compare freshly calculated tables with the saved outputs.
"""

import argparse
import csv
import hashlib
import io
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "revision-20261020"
INPUTS = {
    "panels": "analysis-phase2/metabolism-summary-v1/reference-panels.tsv",
    "modules": "analysis-phase2/metabolism-summary-v1/module-matrix.tsv",
    "contrasts": "analysis-phase2/argon-tests-v1/h5-osmotic-module-contrasts.tsv",
    "composites": "analysis-phase2/argon-tests-v1/h5-osmotic-composite-contrasts.tsv",
    "reads": "analysis-phase2/argon-tests-v1/h6-locus-read-evidence.tsv",
    "frames": "analysis-phase2/round4-adjudication-v1/kdpa-frame.json",
    "replicon_annotation": "revision-20261020/sources/C-27.9.tsv",
    "malq_ont": "revision-20261020/sources/D16_ont.3.fna",
    "malq_hifi": "revision-20261020/sources/D16_pb.15.fna",
}


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def bh(values):
    order = np.argsort(values)
    result = np.ones(len(values))
    running = 1.0
    for i in range(len(values) - 1, -1, -1):
        running = min(running, values[order[i]] * len(values) / (i + 1))
        result[order[i]] = running
    return result


def describe(values):
    values = np.asarray(values, dtype=float)
    mean = float(values.mean())
    se = float(stats.sem(values))
    margin = float(stats.t.ppf(0.975, len(values) - 1)) * se
    return {
        "n_lineages": len(values),
        "mean_difference": mean,
        "ci95_lower": mean - margin,
        "ci95_upper": mean + margin,
        "p_t": float(stats.ttest_1samp(values, 0).pvalue),
        "p_wilcoxon": float(stats.wilcoxon(values).pvalue),
    }


def serialize(rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t",
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def calculate():
    panels = read_tsv(ROOT / INPUTS["panels"])
    original = read_tsv(ROOT / INPUTS["contrasts"])
    module_ids = [r["module"] for r in original]
    calls = {}
    for row in read_tsv(ROOT / INPUTS["modules"]):
        if row["threshold_ratio"] == "1.0" and row["module"] in module_ids:
            assert row["complete_lower"] == row["complete_upper"]
            calls[row["genome"], row["module"]] = int(row["complete_lower"] == "True")
    refs = defaultdict(set)
    for row in panels:
        if row["available"] == "True":
            # The archived panels happen to contain no redundant accessions.
            assert row["representative"] == row["reference"]
            refs[row["focal"]].add(row["reference"])
    assert len(refs) == 26

    evidence = {r["locus_id"]: r for r in read_tsv(ROOT / INPUTS["reads"])}
    assert evidence["D16_pb15_kdpA_gap"]["spanning_reads"] == "69"
    frame = json.loads((ROOT / INPUTS["frames"]).read_text())["D16_ont.3"]
    assert frame["intergenic_nt"] == 32 and frame["c_frame_relative_to_n"] == 2
    assert calls["D16_ont.3", "KdpABC"] == 1

    categories = {
        category: [r["module"] for r in original if r["category"] == category]
        for category in {r["category"] for r in original}
    }
    weights = {module: {module: 1} for module in module_ids}
    weights.update({
        "synthesis": {m: 1 for m in categories["Osmotic Synthesis"]},
        "transport": {m: 1 for m in categories["Osmotic Transport"]},
        "degradation": {m: 1 for m in categories["Osmotic Degradation"]},
        "transport_minus_synthesis": {
            **{m: 1 for m in categories["Osmotic Transport"]},
            **{m: -1 for m in categories["Osmotic Synthesis"]},
        },
    })
    long_rows, summaries = [], []
    for specification in ("annotation", "split_kdpA_excluded"):
        active_calls = dict(calls)
        if specification == "split_kdpA_excluded":
            active_calls["D16_ont.3", "KdpABC"] = 0
        deltas = defaultdict(list)
        for focal, references in sorted(refs.items()):
            for endpoint, coeff in weights.items():
                f = sum(active_calls[focal, m] * w for m, w in coeff.items())
                ref = np.mean([
                    sum(active_calls[g, m] * w for m, w in coeff.items())
                    for g in sorted(references)
                ])
                delta = float(f - ref)
                deltas[endpoint].append(delta)
                long_rows.append({
                    "specification": specification, "focal": focal,
                    "endpoint": endpoint, "reference_count": len(references),
                    "focal_value": f, "reference_mean": float(ref),
                    "difference": delta,
                })
        for family, endpoints in (
            ("13_modules", module_ids),
            ("4_composites", ["synthesis", "transport",
                              "transport_minus_synthesis", "degradation"]),
        ):
            group = [
                {"specification": specification, "family": family,
                 "endpoint": e, **describe(deltas[e])}
                for e in endpoints
            ]
            for row, q in zip(group, bh([r["p_t"] for r in group])):
                row["q_bh"] = float(q)
            summaries.extend(group)

    # Recover the frozen screen before introducing the one-locus sensitivity.
    base = {r["endpoint"]: r for r in summaries if r["specification"] == "annotation"}
    for row in original:
        calc = base[row["module"]]
        for new, old in (("mean_difference", "mean_diff"), ("p_t", "p_t"),
                         ("q_bh", "fdr_bh_q")):
            assert abs(calc[new] - float(row[old])) <= 1e-4, (row["module"], new)
    for row in read_tsv(ROOT / INPUTS["composites"]):
        name = row["contrast_name"]
        mapping = {
            "primary_synthesis_modules_1.0": "synthesis",
            "primary_transport_modules_1.0": "transport",
            "primary_net_trans_minus_synth_1.0": "transport_minus_synthesis",
            "primary_degradation_modules_1.0": "degradation",
        }
        if name in mapping:
            assert abs(base[mapping[name]]["mean_difference"] - float(row["mean_diff"])) < 1e-4

    before = {(r["focal"], r["endpoint"]): r for r in long_rows
              if r["specification"] == "annotation"}
    changed = [r for r in long_rows if r["specification"] != "annotation"
               and r["difference"] != before[r["focal"], r["endpoint"]]["difference"]]
    assert {(r["focal"], r["endpoint"]) for r in changed} == {
        ("D16_ont.3", "KdpABC"), ("D16_ont.3", "transport"),
        ("D16_ont.3", "transport_minus_synthesis"),
    }
    return long_rows, summaries


def extract_sequence_evidence():
    """Retain the exact source features and short alignment context used in figures."""
    with (ROOT / INPUTS["replicon_annotation"]).open() as handle:
        rows = csv.reader((line for line in handle if not line.startswith("#")),
                          delimiter="\t")
        features = [
            dict(zip(("contig", "type", "start", "end", "strand", "locus_tag",
                      "gene", "product", "dbxrefs"), row))
            for row in rows if row[0] == "contig_261" and row[1] == "cds"
        ]
    assert len(features) == 138

    from Bio import SeqIO
    context = []
    for key, genome, contig, position in (
        ("malq_ont", "D16_ont.3", "contig_401", 2001554),
        ("malq_hifi", "D16_pb.15", "contig_156", 2627235),
    ):
        seq = str(next(r.seq for r in SeqIO.parse(ROOT / INPUTS[key], "fasta")
                       if r.id == contig))
        left = right = position - 1
        while left > 0 and seq[left - 1] == seq[position - 1]:
            left -= 1
        while right + 1 < len(seq) and seq[right + 1] == seq[position - 1]:
            right += 1
        context.append({
            "genome": genome, "contig": contig, "position_1based": position,
            "sequence_start_1based": position - 10,
            "sequence_end_1based": position + 10,
            "forward_strand_sequence": seq[position - 11:position + 10],
            "base_at_position": seq[position - 1],
            "run_length": right - left + 1,
            "run_start_1based": left + 1, "run_end_1based": right + 1,
        })
    assert [r["run_length"] for r in context] == [2, 1]
    # Common flanks anchor the one-base insertion without choosing an arbitrary
    # location within the two identical G bases.
    ont, hifi = [r["forward_strand_sequence"] for r in context]
    assert ont[:9] == hifi[:9] and ont[11:] == hifi[10:-1]
    return features, context


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    lineage_rows, contrasts = calculate()
    features, context = extract_sequence_evidence()
    outputs = {
        "integrity-lineage-contrasts.tsv": serialize(lineage_rows),
        "integrity-summary.tsv": serialize(contrasts),
        "replicon-features.tsv": serialize(features),
        "malq-sequence-context.tsv": serialize(context),
    }
    if args.check:
        for name, expected in outputs.items():
            assert (OUT / name).read_text() == expected, name
        receipt = json.loads((OUT / "integrity-provenance.json").read_text())
        for path, digest in receipt["input_sha256"].items():
            assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == digest, path
        for name, content in outputs.items():
            assert hashlib.sha256(content.encode()).hexdigest() == receipt["output_sha256"][name]
        print("Verified freshly recomputed integrity sensitivity and all input/output hashes.")
    else:
        OUT.mkdir(exist_ok=True)
        for name, content in outputs.items():
            (OUT / name).write_text(content)
        receipt = {
            "scope": "Targeted sensitivity excluding validated split kdpA in D16_ont.3",
            "changed_genome_module": ["D16_ont.3", "KdpABC"],
            "tests": "Two-sided one-sample t; Wilcoxon; BH within 13 modules or 4 composites",
            "input_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest()
                             for p in [*INPUTS.values(), "scripts/revise_osmotic_evidence.py"]},
            "output_sha256": {p: hashlib.sha256(t.encode()).hexdigest()
                              for p, t in outputs.items()},
        }
        (OUT / "integrity-provenance.json").write_text(json.dumps(receipt, indent=2) + "\n")
    for row in contrasts:
        if row["specification"] == "split_kdpA_excluded" and row["endpoint"] in (
            "KdpABC", "transport", "transport_minus_synthesis"
        ):
            print(row)


if __name__ == "__main__":
    main()
