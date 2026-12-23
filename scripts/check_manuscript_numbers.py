#!/usr/bin/env python3
"""Verify key manuscript quantities and bounds against indexed tables S33 and S38-S53.

Checks tabular invariants in any repository copy (software bundle or manuscript
repository), and when manuscript-text.tex / supplementary.tex are present also
verifies that reported prose bounds and denominators have not drifted from the
tables.
"""

import argparse
import csv
from pathlib import Path


def load_tsv(path: Path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Repository root containing table-index.tsv",
    )
    parser.add_argument(
        "--manuscript-dir",
        type=Path,
        default=None,
        help="Optional manuscript directory containing manuscript-text.tex and supplementary.tex",
    )
    args = parser.parse_args()
    root = args.root.resolve()
    ms_dir = args.manuscript_dir.resolve() if args.manuscript_dir else root

    idx = {r["table"]: root / r["path"] for r in load_tsv(root / "table-index.tsv")}

    # 1. S6: 93 primary-screen 95% ANI species representatives
    s6 = load_tsv(idx["S6"])
    reps_93 = [
        r for r in s6
        if r["cohort"] == "primary" and r["ani_threshold"] == "95" and r["genome"] == r["representative"]
    ]
    assert len(reps_93) == 93, f"Expected 93 primary representatives, got {len(reps_93)}"

    # 2. S38 / S38b / S38c: CO-1 provenance, D3 strict count = 17, 520 / 380 / 1,036 totals
    s38 = {r["unit_key"]: r for r in load_tsv(idx["S38"])}
    s38b = load_tsv(idx["S38b"])
    s38c = load_tsv(idx["S38c"])

    co1 = [r for r in s38b if r["enrichment_folder"] == "CO-1"]
    assert len(co1) == 1 and co1[0]["run_alias"] == "FAILED_ASSEMBLY_LOW_YIELD"
    assert co1[0]["ena_run_accession"] == "FAILED_ASSEMBLY_LOW_YIELD"
    assert not any("NA_UNSEQUENCED" in v for r in s38b for v in r.values())

    d3_strict_b = sum(int(r["strict_checkm2_genomes"]) for r in s38b if r["enrichment_folder"] == "D3")
    d3_strict_c = sum(1 for r in s38c if r["enrichment_folder"] == "D3" and r["in_strict_380"] == "True")
    assert d3_strict_b == 17 and d3_strict_c == 17, (d3_strict_b, d3_strict_c)
    assert "17 strict CheckM2" in s38["genome_bearing_named_enrichment_cultures"]["rakpr_companion_mapping"]

    n_total = len(s38c)
    n_rakpr = sum(1 for r in s38c if r["in_rakpr_catalogue_520"] == "True")
    n_strict = sum(1 for r in s38c if r["in_strict_380"] == "True")
    assert (n_total, n_rakpr, n_strict) == (1036, 520, 380)

    # 3. S40: 13-module CI bounds (original [-0.196, +0.237], split-kdpA [-0.214, +0.237], all <= 0.24)
    s40 = load_tsv(idx["S40"])
    orig_13 = [r for r in s40 if r["specification"] == "annotation" and r["family"] == "13_modules"]
    sens_13 = [r for r in s40 if r["specification"] == "split_kdpA_excluded" and r["family"] == "13_modules"]
    assert len(orig_13) == 13 and len(sens_13) == 13
    orig_lo = min(float(r["ci95_lower"]) for r in orig_13)
    orig_hi = max(float(r["ci95_upper"]) for r in orig_13)
    sens_lo = min(float(r["ci95_lower"]) for r in sens_13)
    sens_hi = max(float(r["ci95_upper"]) for r in sens_13)
    assert -0.20 < orig_lo < -0.19 and 0.23 < orig_hi < 0.24, (orig_lo, orig_hi)
    assert -0.22 < sens_lo < -0.21 and 0.23 < sens_hi < 0.24, (sens_lo, sens_hi)
    assert max(abs(orig_lo), abs(orig_hi), abs(sens_lo), abs(sens_hi)) < 0.24

    # 4. S41 & replicon read support: 193,401 bp and 138 Bakta CDS
    s41 = load_tsv(idx["S41"])
    assert len(s41) == 138, f"Expected 138 Bakta CDS in S41, got {len(s41)}"
    span_tsv = root / "revision-20261123/replicon-read-support/replicon_read_support.tsv"
    assert span_tsv.exists(), f"Missing {span_tsv}"
    span = {r["measure"]: r["value"] for r in load_tsv(span_tsv)}
    assert span["replicon_length"] == "193401"
    assert span["reads_spanning_circular_junction_pm500bp"] == "10"
    assert span["reads_spanning_whole_interval"] == "1"
    assert span["min_depth_whole_replicon_100bp_steps"] == "6"
    assert span["min_depth_kdp_to_ect_interval"] == "10"
    assert span["min_reads_spanning_any_5kb_window_in_interval"] == "6"

    # 5. S42 & S43: malQ run lengths and whole-panel linkage census
    s42 = {r["genome"]: r for r in load_tsv(idx["S42"])}
    assert s42["D16_ont.3"]["run_length"] == "2" and s42["D16_pb.15"]["run_length"] == "1"

    s43 = load_tsv(idx["S43"])
    enr_s43 = [r for r in s43 if r["origin"] == "enrichment"]
    ref_s43 = [r for r in s43 if r["origin"] == "reference"]
    assert len(enr_s43) == 93 and len(ref_s43) == 131
    assert sum(int(r["all_three_on_one_contig"]) for r in enr_s43) == 3
    assert sum(int(r["all_three_on_one_contig"]) for r in ref_s43) == 1

    # 6. S33 and S44-S52: split screen, coding-integrity rules, panel structure, read support
    assert idx["S52"] == span_tsv
    s33 = load_tsv(idx["S33"])
    assert len(s33) == 21 and sum(r["is_zero_ref_split"] == "True" for r in s33) == 12
    assert len(load_tsv(idx["S48"])) == 5
    s44 = load_tsv(idx["S44"])
    assert len(s44) == 39 and all(float(r["ci95_lower"]) < 0 < float(r["ci95_upper"]) for r in s44)
    kdp = {r["specification"]: r for r in s44 if r["module"] == "KdpABC"}
    assert (kdp["internal"]["mean_difference"], kdp["internal"]["ci95_lower"], kdp["internal"]["ci95_upper"]) == ("-0.03663", "-0.21374", "0.14048")
    assert (kdp["internal_and_edge"]["mean_difference"], kdp["internal_and_edge"]["ci95_lower"], kdp["internal_and_edge"]["ci95_upper"]) == ("-0.00714", "-0.18465", "0.17036")
    s45 = load_tsv(idx["S45"])
    internal = [r for r in s45 if r["specification"] == "internal"]
    both = [r for r in s45 if r["specification"] == "internal_and_edge"]
    assert [(r["module"], r["genome"]) for r in internal] == [("KdpABC", "D16_ont.3")]
    assert len(both) == 11 and sum(r["role"] == "reference" for r in both) == 10
    assert len(load_tsv(idx["S46"])) == 13
    s47 = {r["quantity"]: r["value"] for r in load_tsv(idx["S47"])}
    assert s47["focal-reference pairs"] == "136"
    assert s47["pairs without a skani alignment at the 15% aligned-fraction floor"] == "53"
    s49 = {r["locus"]: r for r in load_tsv(idx["S49"])}
    assert all(r["spanning_reads"] for r in s49.values()), "blank spanning-read count in S49"
    expected_span = {"pb15_kdpA_hifi": "69", "ont3_kdpA_hifi": "69", "pb15_kdpA_ont": "86", "ont3_kdpA_ont": "86",
                     "pb15_malQ_hifi": "64", "pb15_malQ_ont": "66", "pb20_ppgK_hifi": "17", "pb20_ppgK_ont": "156"}
    for locus, n in expected_span.items():
        assert s49[locus]["spanning_reads"] == n, (locus, s49[locus]["spanning_reads"])
    assert s49["pb20_ppgK_ont"]["lowest_agreement_reads"] == "134/155"

    s53 = load_tsv(idx["S53"])
    assert len(s53) == 51 and sum(r["osmotic_system"] == "yes" for r in s53) == 13
    for t in ("S50", "S51"):
        assert idx[t].open().readline().startswith("locus\tcontig\tposition"), f"{t} lacks its header"
    assert {r["locus"] for r in load_tsv(idx["S50"])} >= set(s49), "S49 locus missing from S50"
    s51 = load_tsv(idx["S51"])
    assert len(s51) == 670 and len({r["locus"] for r in s51}) == 10, "S51 incomplete"
    assert all(len(load_tsv(p)) > 0 for p in idx.values()), "indexed table without data rows"

    # 7. Optional prose assertions when LaTeX manuscript files are present
    ms_tex = ms_dir / "manuscript-text.tex"
    supp_tex = ms_dir / "supplementary.tex"
    prose_checked = False
    if ms_tex.exists() and supp_tex.exists():
        prose_checked = True
        ms_txt = ms_tex.read_text(encoding="utf-8")
        supp_txt = supp_tex.read_text(encoding="utf-8")
        for token in ("193,401", "520", "380", "93", "0.24", "CO-1", "17,349", "138"):
            assert token in ms_txt, f"Expected '{token}' in manuscript-text.tex"
        for forbidden in ("beyond 0.20", "larger than 0.20", "123 were sequenced", "rather than", "makes no plasmid assignment"):
            assert forbidden not in ms_txt, f"Forbidden/stale phrase '{forbidden}' found in manuscript-text.tex"
        for token in ("all 65 supporting tables", "21 KO categories", "$-0.037$", "136 focal-reference pairs, 53 fell below"):
            assert token in ms_txt, f"Expected '{token}' in manuscript-text.tex"
        for token in ("17 passing the primary CheckM2 screen", "100-bp steps", "500 bp", "--secondary=no", "82-nt"):
            assert token in supp_txt, f"Expected '{token}' in supplementary.tex"
        for forbidden in ("27 October 2026", "zenodo-submission", "at every position", "formerly designated near-complete"):
            assert forbidden not in supp_txt, f"Forbidden/stale phrase '{forbidden}' found in supplementary.tex"

    scope = "tables S6/S33/S38-S53 + manuscript/supplement prose" if prose_checked else "tables S6/S33/S38-S53"
    print(
        f"Manuscript-number check passed ({scope}): "
        f"1,036 exported / 520 RAK-PR / 380 strict / 93 reps / D3=17 strict / CO-1=FAILED_ASSEMBLY_LOW_YIELD / "
        f"13-module CIs [{orig_lo:.3f}, +{orig_hi:.3f}] (split-kdpA [{sens_lo:.3f}, +{sens_hi:.3f}], all <0.24) / "
        f"193,401 bp (138 CDS)."
    )


if __name__ == "__main__":
    main()
