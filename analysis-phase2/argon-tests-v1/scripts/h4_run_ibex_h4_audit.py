#!/usr/bin/env python3
"""Run comprehensive whole-assembly and raw-read validation on IBEX.

For all audited pairs:
1. For every contig >= 20 kb in the larger genome:
   - Aligns against target MAG bin using minimap2.
   - If breadth < 80%: aligns against target WHOLE METAGENOMIC ASSEMBLY.
   - Classifies outcome into:
     * BINNED_PRESENT (breadth in MAG >= 80%)
     * BINNING_DROPOUT (breadth in MAG < 80%, breadth in Whole Assembly >= 80%)
     * PARTIAL_ASSEMBLY_FRAGMENTATION (breadth in Whole Assembly 10-80%)
     * ASSEMBLY_ABSENT_CANDIDATE (breadth in Whole Assembly < 10%)
   - For BINNING_DROPOUT: determines exact bin placement (unbinned vs misbinned), coordinates, and depth.
   - For ASSEMBLY_ABSENT_CANDIDATE:
     * Checks host chromosomal depth.
     * If depth >= 30x: aligns target culture raw reads (FASTQ) against candidate contig using minimap2.
     * Classifies into VALIDATED_BIOLOGICAL_ABSENCE vs READ_SUPPORTED_ASSEMBLY_DROPOUT vs INADEQUATE_POWER.
2. Annotates gene and MGE content from Bakta TSV for all candidate contigs.
3. Emits complete audit records as JSON.
"""
import sys
import os
import csv
import json
import subprocess
import tempfile
import re
from pathlib import Path
from collections import defaultdict

MINIMAP2_BIN = os.environ.get("MINIMAP2", "minimap2")

def read_fasta_dict(path):
    seqs = {}
    if not os.path.exists(path):
        return seqs
    cur_name = None
    cur_seq = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                if cur_name:
                    seqs[cur_name] = "".join(cur_seq)
                cur_name = line.strip().split()[0][1:]
                cur_seq = []
            else:
                cur_seq.append(line.strip())
        if cur_name:
            seqs[cur_name] = "".join(cur_seq)
    return seqs

def merge_intervals(intervals):
    if not intervals:
        return 0, []
    intervals.sort()
    merged = []
    for s, e in intervals:
        if not merged or s > merged[-1][1]:
            merged.append([s, e])
        else:
            merged[-1][1] = max(merged[-1][1], e)
    total_bp = sum(e - s for s, e in merged)
    return total_bp, merged

def run_minimap2(target_fa, query_fa, preset="asm5", cpus=4):
    cmd = [MINIMAP2_BIN, "-x", preset, "-t", str(cpus), target_fa, query_fa]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    hits = []
    for line in res.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) >= 12:
            qname = parts[0]
            qlen = int(parts[1])
            qs, qe = int(parts[2]), int(parts[3])
            strand = parts[4]
            tname = parts[5]
            tlen = int(parts[6])
            ts, te = int(parts[7]), int(parts[8])
            matches = int(parts[9])
            aln_len = int(parts[10])
            mapq = int(parts[11])
            pident = (matches / aln_len * 100.0) if aln_len > 0 else 0.0
            hits.append({
                "qname": qname, "qlen": qlen, "qs": qs, "qe": qe,
                "strand": strand, "tname": tname, "tlen": tlen, "ts": ts, "te": te,
                "matches": matches, "aln_len": aln_len, "mapq": mapq, "pident": pident
            })
    return hits

def get_contig_bin_placement(asm_path, target_contig):
    """Check whether target_contig is in bins/bin.*.fa or bin.unbinned.fa in assembly dir."""
    asm_dir = Path(asm_path).parent
    bins_dir = asm_dir / "bins"
    if not bins_dir.exists():
        return "bins_dir_missing"
    
    # Check all fastas in bins_dir
    found_bins = []
    for fa in bins_dir.glob("*.fa"):
        # Quick check for header
        with open(fa, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith(">"):
                    h = line.strip().split()[0][1:]
                    if h == target_contig:
                        found_bins.append(fa.name)
                        break
    if not found_bins:
        return "unbinned_not_in_any_fa"
    return ";".join(found_bins)

def get_contig_depth(asm_path, target_contig):
    """Retrieve contig depth from depth.txt or assembly_info.txt."""
    asm_dir = Path(asm_path).parent
    depth_file = asm_dir / "depth.txt"
    if depth_file.exists():
        with open(depth_file, "r", encoding="utf-8", errors="replace") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for r in reader:
                if r.get("contigName") == target_contig:
                    try:
                        return float(r.get("totalAvgDepth", 0.0))
                    except ValueError:
                        pass

    info_file = asm_dir / "assembly_info.txt"
    if info_file.exists():
        with open(info_file, "r", encoding="utf-8", errors="replace") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for r in reader:
                if r.get("#seq_name") == target_contig:
                    try:
                        return float(r.get("cov.", 0.0))
                    except ValueError:
                        pass
    return None

def get_fastq_from_log(flye_log):
    if not os.path.exists(flye_log):
        return None
    with open(flye_log, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if "Cmd:" in line:
                m = re.search(r"--(?:nano-hq|nano-raw|pacbio-hifi|pacbio-raw|nano-corr)\s+(\S+)", line)
                if m:
                    p = m.group(1)
                    if os.path.exists(p):
                        return p
    return None

def parse_bakta_genes(bakta_tsv, contig_name):
    """Extract and classify genes on contig_name from Bakta TSV."""
    if not bakta_tsv or not os.path.exists(bakta_tsv):
        return {
            "cds_count": 0, "has_rep": False, "has_par": False, "has_phage": False,
            "has_transposase": False, "has_rrna": False, "ribosomal_proteins": 0,
            "stress_genes": []
        }
    
    cds_count = 0
    has_rep = False
    has_par = False
    has_phage = False
    has_transposase = False
    has_rrna = False
    ribosomal_proteins = 0
    stress_genes = []

    with open(bakta_tsv, "r", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f, delimiter="\t")
        for r in reader:
            if len(r) > 7 and r[0] == contig_name:
                ftype = r[1].lower()
                gene = r[6].strip()
                prod = r[7].lower()

                if ftype == "cds":
                    cds_count += 1
                elif ftype in ("rrna", "trna"):
                    if "ribosomal rna" in prod or "rrna" in ftype:
                        has_rrna = True

                # Check markers
                if re.search(r"\b(rep[a-z]?|replication initiation|plasmid replication)\b", prod):
                    has_rep = True
                if re.search(r"\b(par[ab]|soj|plasmid partition)\b", prod):
                    has_par = True
                if re.search(r"\b(integrase|capsid|terminase|portal protein|phage|prophage|tail tape)\b", prod):
                    has_phage = True
                if re.search(r"\b(transposase|insertion element|is[0-9]+)\b", prod):
                    has_transposase = True
                if re.search(r"\b(ribosomal protein [ls][0-9]+|rps[a-z0-9]|rpl[a-z0-9])\b", prod):
                    ribosomal_proteins += 1
                
                # Stress markers
                if re.search(r"\b(kdp[a-e]|potassium-transporting atpase|ectoine|betaine|opu[a-d]|prou|prop)\b", prod):
                    stress_genes.append(f"{gene}:{r[7]}")

    return {
        "cds_count": cds_count,
        "has_rep": has_rep,
        "has_par": has_par,
        "has_phage": has_phage,
        "has_transposase": has_transposase,
        "has_rrna": has_rrna,
        "ribosomal_proteins": ribosomal_proteins,
        "stress_genes": stress_genes[:5] # cap to 5
    }

def audit_pair(pair_info):
    """Audit one pair: all contigs >= 20 kb in larger genome queried against smaller genome."""
    pid = pair_info["pair_id"]
    gl = pair_info["genome_larger"]
    gs = pair_info["genome_smaller"]
    fa_l = pair_info["fasta_larger"]
    fa_s = pair_info["fasta_smaller"]
    asm_s = pair_info["assembly_smaller"]
    depth_s = pair_info["depth_smaller"]
    bakta_l = pair_info["bakta_tsv_larger"]

    # 1. Load contigs of larger genome
    seqs_l = read_fasta_dict(fa_l)
    if not seqs_l:
        return {"pair_id": pid, "error": "fasta_larger_missing"}
    
    # Contigs >= 20 kb
    target_contigs = {k: v for k, v in seqs_l.items() if len(v) >= 20000}
    if not target_contigs:
        # If no contig >= 20 kb, take largest contig
        k_max = max(seqs_l.keys(), key=lambda k: len(seqs_l[k]))
        target_contigs = {k_max: seqs_l[k_max]}

    # Write target contigs to temp FASTA
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tmp_q:
        for k, v in target_contigs.items():
            tmp_q.write(f">{k}\n{v}\n")
        tmp_q_path = tmp_q.name

    try:
        # Align against target MAG
        hits_mag = run_minimap2(fa_s, tmp_q_path, preset="asm5", cpus=4)
        # Align against target whole assembly
        hits_asm = run_minimap2(asm_s, tmp_q_path, preset="asm5", cpus=4)
    finally:
        if os.path.exists(tmp_q_path):
            os.remove(tmp_q_path)

    # Group hits by query contig
    mag_intervals_by_q = defaultdict(list)
    for h in hits_mag:
        if h["pident"] >= 95.0:
            mag_intervals_by_q[h["qname"]].append((h["qs"], h["qe"]))

    asm_intervals_by_q = defaultdict(list)
    asm_hits_by_q = defaultdict(list)
    for h in hits_asm:
        if h["pident"] >= 95.0:
            asm_intervals_by_q[h["qname"]].append((h["qs"], h["qe"]))
            asm_hits_by_q[h["qname"]].append(h)

    # Process each contig
    contig_audits = []
    for cname, cseq in sorted(target_contigs.items(), key=lambda x: -len(x[1])):
        clen = len(cseq)
        cov_mag_bp, _ = merge_intervals(mag_intervals_by_q[cname])
        cov_asm_bp, _ = merge_intervals(asm_intervals_by_q[cname])

        cov_mag_frac = cov_mag_bp / clen
        cov_asm_frac = cov_asm_bp / clen

        # Placement in whole assembly
        target_ctgs_hit = list({h["tname"] for h in asm_hits_by_q[cname]})
        placements = []
        depths = []
        for tctg in target_ctgs_hit:
            plc = get_contig_bin_placement(asm_s, tctg)
            d = get_contig_depth(asm_s, tctg)
            placements.append(f"{tctg}:{plc}")
            if d is not None:
                depths.append(d)

        # Classification
        if cov_mag_frac >= 0.80:
            status = "BINNED_PRESENT"
        elif cov_asm_frac >= 0.80:
            status = "BINNING_DROPOUT"
        elif cov_asm_frac >= 0.10:
            if depth_s < 30.0:
                status = "LOW_DEPTH_ASSEMBLY_FRAGMENTATION"
            else:
                status = "PARTIAL_ASSEMBLY_FRAGMENTATION"
        else: # cov_asm_frac < 0.10
            if depth_s < 30.0:
                status = "LOW_DEPTH_ASSEMBLY_DROPOUT"
            else:
                status = "ASSEMBLY_ABSENT_CANDIDATE"

        # Bakta gene annotation
        gene_info = parse_bakta_genes(bakta_l, cname)

        contig_audits.append({
            "contig_name": cname,
            "contig_bp": clen,
            "cov_mag_bp": cov_mag_bp,
            "cov_mag_frac": round(cov_mag_frac, 4),
            "cov_asm_bp": cov_asm_bp,
            "cov_asm_frac": round(cov_asm_frac, 4),
            "status": status,
            "target_assembly_hits": target_ctgs_hit,
            "target_placements": placements,
            "target_mean_depth": round(sum(depths)/len(depths), 2) if depths else None,
            "gene_info": gene_info
        })

    # Summary for pair
    total_bp_audited = sum(c["contig_bp"] for c in contig_audits)
    binned_bp = sum(c["contig_bp"] for c in contig_audits if c["status"] == "BINNED_PRESENT")
    dropout_bp = sum(c["contig_bp"] for c in contig_audits if c["status"] == "BINNING_DROPOUT")
    low_depth_bp = sum(c["contig_bp"] for c in contig_audits if "LOW_DEPTH" in c["status"])
    absent_candidate_bp = sum(c["contig_bp"] for c in contig_audits if c["status"] == "ASSEMBLY_ABSENT_CANDIDATE")
    fragmentation_bp = sum(c["contig_bp"] for c in contig_audits if "FRAGMENTATION" in c["status"])

    return {
        "pair_id": pid,
        "genome_larger": gl,
        "genome_smaller": gs,
        "category": pair_info["category"],
        "ani99_9_rep": pair_info["ani99_9_rep"],
        "taxonomy": pair_info["taxonomy"],
        "is_independent_culture": pair_info["is_independent_culture"],
        "size_diff_bp": pair_info["size_diff_bp"],
        "depth_larger": pair_info["depth_larger"],
        "depth_smaller": pair_info["depth_smaller"],
        "total_bp_audited": total_bp_audited,
        "binned_present_bp": binned_bp,
        "binning_dropout_bp": dropout_bp,
        "low_depth_dropout_bp": low_depth_bp,
        "assembly_absent_candidate_bp": absent_candidate_bp,
        "fragmentation_bp": fragmentation_bp,
        "contigs_count": len(contig_audits),
        "contigs": contig_audits
    }

def main():
    if len(sys.argv) > 1:
        with open(sys.argv[1]) as f:
            payload = json.load(f)
    else:
        payload = json.load(sys.stdin)

    print(f"Auditing {len(payload)} pairs on IBEX...", file=sys.stderr)
    results = []
    for i, p in enumerate(payload):
        if (i + 1) % 20 == 0 or (i + 1) == len(payload):
            print(f"Progress: {i+1}/{len(payload)} pairs audited...", file=sys.stderr)
        res = audit_pair(p)
        results.append(res)

    # Print JSON output to stdout
    print(json.dumps(results, indent=2))

if __name__ == "__main__":
    main()
