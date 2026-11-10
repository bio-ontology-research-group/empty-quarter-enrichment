#!/usr/bin/env python3
"""Run proteome-wide and single-copy core-KO isoelectric point (pI) analysis across all 224 genomes on IBEX.

Designed to be executed on an IBEX compute node via Slurm srun.
Reads all 224 uniform .faa files (903,685 proteins) and gene-profile-evidence.tsv.
Computes:
  - Exact isoelectric point (pI) via bisection (EMBOSS/Lehninger pKa scale)
  - Amino acid usage: D+E (acidic), K+R (basic), (D+E)/(D+E+K+R)
  - CDS GC% from Prodigal headers
  - Genome-wide proteome distributions (median pI, mean pI, mean length, mean GC)
  - KO-resolved protein pI for all metabolic evidence hits
Emits:
  - ibex_genome_pi_summary.tsv (224 rows)
  - ibex_ko_protein_pi.tsv (~28,645 rows)
  - ibex_execution_receipt.json
"""

import csv
import glob
import json
import math
import os
import re
import socket
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path

# Paths on IBEX (or override via EQ_ANALYSIS_DIR)
BASE_DIR = Path(os.environ.get("EQ_ANALYSIS_DIR", "/ibex/scratch/projects/c2014/rob/enrichment-review-loop-20261013/phase2/analysis"))
PROTEIN_DIR = BASE_DIR / "uniform-metabolism-v1" / "proteins"
EVIDENCE_TSV = BASE_DIR / "metabolism-summary-v1" / "gene-profile-evidence.tsv"
PANELS_TSV = BASE_DIR / "metabolism-summary-v1" / "reference-panels.tsv"

OUTPUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")

def calc_pi(seq, precision=0.005):
    cnt = {}
    for aa in seq:
        cnt[aa] = cnt.get(aa, 0) + 1
    
    d_cnt = cnt.get('D', 0)
    e_cnt = cnt.get('E', 0)
    c_cnt = cnt.get('C', 0)
    y_cnt = cnt.get('Y', 0)
    h_cnt = cnt.get('H', 0)
    k_cnt = cnt.get('K', 0)
    r_cnt = cnt.get('R', 0)
    
    c_term_pk = 2.34
    n_term_pk = 9.69
    d_pk = 3.86
    e_pk = 4.25
    c_pk = 8.33
    y_pk = 10.07
    h_pk = 6.00
    k_pk = 10.53
    r_pk = 12.48
    
    low = 0.0
    high = 14.0
    
    while high - low > precision:
        mid = (low + high) / 2.0
        q_pos = (1.0 / (1.0 + 10.0 ** (mid - n_term_pk)) +
                 k_cnt / (1.0 + 10.0 ** (mid - k_pk)) +
                 r_cnt / (1.0 + 10.0 ** (mid - r_pk)) +
                 h_cnt / (1.0 + 10.0 ** (mid - h_pk)))
        q_neg = (1.0 / (1.0 + 10.0 ** (c_term_pk - mid)) +
                 d_cnt / (1.0 + 10.0 ** (d_pk - mid)) +
                 e_cnt / (1.0 + 10.0 ** (e_pk - mid)) +
                 c_cnt / (1.0 + 10.0 ** (c_pk - mid)) +
                 y_cnt / (1.0 + 10.0 ** (y_pk - mid)))
        if q_pos - q_neg > 0:
            low = mid
        else:
            high = mid
            
    return round((low + high) / 2.0, 4)

def parse_prodigal_header(header):
    # Header format: >contig_177_1 # 3 # 332 # 1 # ID=1_1;partial=10;start_type=Edge;rbs_motif=None;rbs_spacer=None;gc_cont=0.633
    prot_id = header[1:].split()[0]
    gc_val = None
    m = re.search(r"gc_cont=([0-9.]+)", header)
    if m:
        try:
            gc_val = float(m.group(1))
        except ValueError:
            pass
    return prot_id, gc_val

def main():
    t0 = time.time()
    hostname = socket.gethostname()
    slurm_job_id = os.environ.get("SLURM_JOB_ID", "local")
    slurm_node = os.environ.get("SLURMD_NODENAME", hostname)
    
    print(f"Starting pI analysis on node {slurm_node} (job {slurm_job_id}) at {time.ctime()}")
    
    # 1. Load KO annotations for matching
    print(f"Loading KO evidence from {EVIDENCE_TSV}...")
    ko_map = defaultdict(lambda: defaultdict(list))  # genome -> prot_id -> list of (ko, ratio, score)
    with open(EVIDENCE_TSV, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if float(row["ratio"]) >= 1.0:
                g = row["genome"]
                p = row["protein"]
                ko = row["ko"]
                ko_map[g][p].append({
                    "ko": ko,
                    "ratio": float(row["ratio"]),
                    "score": float(row["score"]),
                    "protein_length": int(row["protein_length"])
                })
    print(f"Loaded evidence for {len(ko_map)} genomes and {sum(len(vv) for v in ko_map.values() for vv in v.values())} hits.")

    # 2. Find all 224 .faa files
    faa_files = sorted(glob.glob(str(PROTEIN_DIR / "*.faa")))
    print(f"Found {len(faa_files)} .faa files in {PROTEIN_DIR}.")
    assert len(faa_files) == 224, f"Expected 224 .faa files, found {len(faa_files)}"

    genome_summaries = []
    ko_protein_rows = []
    total_proteins_processed = 0

    for idx, faa_path in enumerate(faa_files, 1):
        g_name = Path(faa_path).stem
        g_kos = ko_map.get(g_name, {})
        
        prot_pis = []
        prot_lengths = []
        prot_gcs = []
        prot_de_fractions = []
        prot_kr_fractions = []
        prot_de_over_dekr = []
        
        with open(faa_path, "r", encoding="utf-8") as f:
            cur_header = None
            cur_seq = []
            
            for line in f:
                if line.startswith(">"):
                    if cur_header and cur_seq:
                        seq_str = "".join(cur_seq)
                        prot_id, gc_val = parse_prodigal_header(cur_header)
                        p_len = len(seq_str)
                        if p_len > 0:
                            p_pi = calc_pi(seq_str)
                            d_cnt = seq_str.count("D")
                            e_cnt = seq_str.count("E")
                            k_cnt = seq_str.count("K")
                            r_cnt = seq_str.count("R")
                            
                            de = d_cnt + e_cnt
                            kr = k_cnt + r_cnt
                            dekr = de + kr
                            
                            de_frac = de / p_len
                            kr_frac = kr / p_len
                            de_dekr = (de / dekr) if dekr > 0 else 0.5
                            
                            prot_pis.append(p_pi)
                            prot_lengths.append(p_len)
                            if gc_val is not None:
                                prot_gcs.append(gc_val)
                            prot_de_fractions.append(de_frac)
                            prot_kr_fractions.append(kr_frac)
                            prot_de_over_dekr.append(de_dekr)
                            
                            total_proteins_processed += 1
                            
                            if prot_id in g_kos:
                                for ko_info in g_kos[prot_id]:
                                    ko_protein_rows.append({
                                        "genome": g_name,
                                        "protein_id": prot_id,
                                        "ko": ko_info["ko"],
                                        "pi": p_pi,
                                        "length": p_len,
                                        "d_count": d_cnt,
                                        "e_count": e_cnt,
                                        "k_count": k_cnt,
                                        "r_count": r_cnt,
                                        "de_fraction": round(de_frac, 5),
                                        "kr_fraction": round(kr_frac, 5),
                                        "de_over_dekr": round(de_dekr, 5),
                                        "cds_gc": round(gc_val, 4) if gc_val is not None else "NA"
                                    })
                                
                    cur_header = line.strip()
                    cur_seq = []
                else:
                    cur_seq.append(line.strip())
                    
            if cur_header and cur_seq:
                seq_str = "".join(cur_seq)
                prot_id, gc_val = parse_prodigal_header(cur_header)
                p_len = len(seq_str)
                if p_len > 0:
                    p_pi = calc_pi(seq_str)
                    d_cnt = seq_str.count("D")
                    e_cnt = seq_str.count("E")
                    k_cnt = seq_str.count("K")
                    r_cnt = seq_str.count("R")
                    
                    de = d_cnt + e_cnt
                    kr = k_cnt + r_cnt
                    dekr = de + kr
                    
                    de_frac = de / p_len
                    kr_frac = kr / p_len
                    de_dekr = (de / dekr) if dekr > 0 else 0.5
                    
                    prot_pis.append(p_pi)
                    prot_lengths.append(p_len)
                    if gc_val is not None:
                        prot_gcs.append(gc_val)
                    prot_de_fractions.append(de_frac)
                    prot_kr_fractions.append(kr_frac)
                    prot_de_over_dekr.append(de_dekr)
                    
                    total_proteins_processed += 1
                    
                    if prot_id in g_kos:
                        for ko_info in g_kos[prot_id]:
                            ko_protein_rows.append({
                                "genome": g_name,
                                "protein_id": prot_id,
                                "ko": ko_info["ko"],
                                "pi": p_pi,
                                "length": p_len,
                                "d_count": d_cnt,
                                "e_count": e_cnt,
                                "k_count": k_cnt,
                                "r_count": r_cnt,
                                "de_fraction": round(de_frac, 5),
                                "kr_fraction": round(kr_frac, 5),
                                "de_over_dekr": round(de_dekr, 5),
                                "cds_gc": round(gc_val, 4) if gc_val is not None else "NA"
                            })

        n_p = len(prot_pis)
        med_pi = float(statistics.median(prot_pis)) if n_p else 0.0
        mean_pi = float(statistics.mean(prot_pis)) if n_p else 0.0
        mean_len = float(statistics.mean(prot_lengths)) if n_p else 0.0
        mean_gc = float(statistics.mean(prot_gcs)) if prot_gcs else 0.0
        mean_de = float(statistics.mean(prot_de_fractions)) if n_p else 0.0
        mean_kr = float(statistics.mean(prot_kr_fractions)) if n_p else 0.0
        mean_de_dekr = float(statistics.mean(prot_de_over_dekr)) if n_p else 0.5

        genome_summaries.append({
            "genome": g_name,
            "total_proteins": n_p,
            "median_pi": round(med_pi, 4),
            "mean_pi": round(mean_pi, 4),
            "mean_length": round(mean_len, 2),
            "mean_cds_gc": round(mean_gc, 4),
            "mean_acidic_fraction": round(mean_de, 5),
            "mean_basic_fraction": round(mean_kr, 5),
            "mean_de_over_dekr": round(mean_de_dekr, 5)
        })

        if idx % 25 == 0 or idx == 224:
            print(f"[{idx:3d}/224] Processed {g_name}: {n_p} proteins, median pI={med_pi:.3f}, GC={mean_gc:.3f} ({total_proteins_processed} total)")

    t1 = time.time()
    elapsed = t1 - t0
    print(f"Finished processing {total_proteins_processed} proteins across 224 genomes in {elapsed:.2f} seconds.")

    # Write output files
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    # 1. Genome summaries
    genome_tsv = OUTPUT_DIR / "ibex_genome_pi_summary.tsv"
    with open(genome_tsv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(genome_summaries[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(genome_summaries)
        
    # 2. KO protein rows
    ko_tsv = OUTPUT_DIR / "ibex_ko_protein_pi.tsv"
    with open(ko_tsv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(ko_protein_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(ko_protein_rows)

    # 3. Execution receipt
    receipt = {
        "execution_host": hostname,
        "slurm_job_id": slurm_job_id,
        "slurm_node": slurm_node,
        "start_time": time.ctime(t0),
        "end_time": time.ctime(t1),
        "elapsed_seconds": round(elapsed, 2),
        "total_genomes_processed": len(genome_summaries),
        "total_proteins_processed": total_proteins_processed,
        "total_ko_evidence_proteins": len(ko_protein_rows),
        "genome_summary_path": str(genome_tsv),
        "ko_protein_path": str(ko_tsv)
    }
    receipt_json = OUTPUT_DIR / "ibex_execution_receipt.json"
    with open(receipt_json, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)

    print(f"Outputs written to:\n  {genome_tsv}\n  {ko_tsv}\n  {receipt_json}")

if __name__ == "__main__":
    main()
