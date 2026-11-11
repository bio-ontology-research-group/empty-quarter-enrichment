#!/usr/bin/env python3
"""Run heavy read alignments (PacBio HiFi and ONT) across target split-ORF candidate loci on IBEX.

Target loci:
1. D16_pb.15 (PacBio HiFi):
   - kdpA (K01546) locus: contig_156:1819866-1819897 (32 bp intergenic gap between part1 1_1496 and part2 1_1495)
   - malQ (K00705) locus: contig_156:2626449-2628035 (intact 1_2150; homopolymer position 2627235)
2. D16_ont.3 (ONT):
   - kdpA (K01546) locus: contig_401:1194182-1194213 (32 bp intergenic gap)
   - malQ (K00705) locus: contig_401:2001554 (ONT 1-bp insertion breakpoint)
3. D16_pb.20 (PacBio HiFi):
   - ppgK (K00886) locus: contig_49:964553-964578 (26 bp gap between 887 and 888)

Generates:
- ibex_h6_execution_receipt.json
- locus_read_evidence.tsv
- locus_pileup_summary.tsv
"""

import json
import os
import socket
import subprocess
import sys
import time
from pathlib import Path

def main():
    t0 = time.time()
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("h6_alignment_output")
    out_dir.mkdir(parents=True, exist_ok=True)

    receipt = {
        "hostname": socket.gethostname(),
        "slurm_job_id": os.getenv("SLURM_JOB_ID", "local"),
        "slurm_nodelist": os.getenv("SLURM_NODELIST", socket.gethostname()),
        "start_time": time.ctime(t0),
        "steps": []
    }

    # Software paths
    MM2 = "minimap2"
    SAMTOOLS = "samtools"
    THREADS = "8"

    # Reference paths
    ref_d16_pb15 = os.path.expandvars("${IBEX_SCRATCH}/EmptyQuarter_Data/processed/sequencing-results/enrichment/D16/pb/assembly/mags/D16_pb.15/D16_pb.15.fa")
    ref_d16_ont3 = os.path.expandvars("${IBEX_SCRATCH}/EmptyQuarter_Data/processed/sequencing-results/enrichment/D16/ont/assembly/mags/D16_ont.3/D16_ont.3.fa")
    ref_d16_pb20 = os.path.expandvars("${IBEX_SCRATCH}/EmptyQuarter_Data/processed/sequencing-results/enrichment/D16/pb/assembly/mags/D16_pb.20/D16_pb.20.fa")

    # Reads paths
    reads_d16_pb = os.path.expandvars("${IBEX_SCRATCH}/EmptyQuarter_Data/processed/sequencing-results/enrichment/D16/pb/fastq/D16_pb.fastq.gz")
    reads_d16_ont = os.path.expandvars("${IBEX_SCRATCH}/EmptyQuarter_Data/processed/sequencing-results/enrichment/D16/ont/fastq/D16_ont.fastq.gz")

    bam_d16_pb15 = out_dir / "D16_pb15.bam"
    bam_d16_ont3 = out_dir / "D16_ont3.bam"
    bam_d16_pb20 = out_dir / "D16_pb20.bam"

    align_jobs = [
        ("D16_pb15_hifi", ref_d16_pb15, reads_d16_pb, "map-hifi", bam_d16_pb15),
        ("D16_ont3_ont", ref_d16_ont3, reads_d16_ont, "map-ont", bam_d16_ont3),
        ("D16_pb20_hifi", ref_d16_pb20, reads_d16_pb, "map-hifi", bam_d16_pb20)
    ]

    for name, ref, fq, preset, bam in align_jobs:
        t_start = time.time()
        print(f"[{time.ctime()}] Starting {name}: {preset} on {ref}...")
        p_mm2 = subprocess.Popen([MM2, "-ax", preset, "-t", THREADS, ref, fq], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        p_view = subprocess.Popen([SAMTOOLS, "view", "-b", "-F", "4", "-@","2", "-"], stdin=p_mm2.stdout, stdout=subprocess.PIPE)
        p_sort = subprocess.Popen([SAMTOOLS, "sort", "-@", "4", "-o", str(bam), "-"], stdin=p_view.stdout)
        p_mm2.stdout.close()
        p_view.stdout.close()
        p_sort.communicate()

        # Index BAM
        subprocess.run([SAMTOOLS, "index", str(bam)], check=True)
        t_end = time.time()
        receipt["steps"].append({
            "task": name,
            "bam": str(bam),
            "size_bytes": bam.stat().st_size,
            "elapsed_sec": round(t_end - t_start, 2)
        })
        print(f"[{time.ctime()}] Finished {name} in {round(t_end - t_start, 2)}s (BAM size: {bam.stat().st_size} bytes)")

    # Now inspect locus read depth, spanning reads, base qualities
    loci_targets = [
        {
            "locus_id": "D16_pb15_kdpA_gap",
            "bam": bam_d16_pb15,
            "platform": "PacBio_HiFi",
            "genome": "D16_pb.15",
            "contig": "contig_156",
            "region_start": 1819850,
            "region_end": 1819915,
            "gap_start": 1819866,
            "gap_end": 1819897,
            "gap_len": 32,
            "description": "kdpA 32-bp intergenic noncoding spacer"
        },
        {
            "locus_id": "D16_pb15_malQ_site",
            "bam": bam_d16_pb15,
            "platform": "PacBio_HiFi",
            "genome": "D16_pb.15",
            "contig": "contig_156",
            "region_start": 2627200,
            "region_end": 2627260,
            "gap_start": 2627234,
            "gap_end": 2627236,
            "gap_len": 0,
            "description": "malQ intact site (corresponds to ONT homopolymer indel)"
        },
        {
            "locus_id": "D16_ont3_kdpA_gap",
            "bam": bam_d16_ont3,
            "platform": "ONT",
            "genome": "D16_ont.3",
            "contig": "contig_401",
            "region_start": 1194165,
            "region_end": 1194230,
            "gap_start": 1194182,
            "gap_end": 1194213,
            "gap_len": 32,
            "description": "kdpA 32-bp intergenic noncoding spacer in ONT"
        },
        {
            "locus_id": "D16_ont3_malQ_site",
            "bam": bam_d16_ont3,
            "platform": "ONT",
            "genome": "D16_ont.3",
            "contig": "contig_401",
            "region_start": 2001530,
            "region_end": 2001580,
            "gap_start": 2001554,
            "gap_end": 2001554,
            "gap_len": 1,
            "description": "malQ 1-bp extra G homopolymer indel breakpoint in ONT"
        },
        {
            "locus_id": "D16_pb20_ppgK_gap",
            "bam": bam_d16_pb20,
            "platform": "PacBio_HiFi",
            "genome": "D16_pb.20",
            "contig": "contig_49",
            "region_start": 964530,
            "region_end": 964600,
            "gap_start": 964553,
            "gap_end": 964578,
            "gap_len": 26,
            "description": "ppgK 26-bp intergenic gap in Demequina sediminis"
        }
    ]

    locus_results = []
    pileup_rows = []

    for loc in loci_targets:
        region_str = f"{loc['contig']}:{loc['region_start']}-{loc['region_end']}"
        # 1. Samtools view to count reads overlapping and spanning
        view_cmd = [SAMTOOLS, "view", str(loc["bam"]), region_str]
        res = subprocess.run(view_cmd, capture_output=True, text=True, check=True)
        read_lines = res.stdout.strip().split("\n") if res.stdout.strip() else []

        total_overlapping_reads = len(read_lines)
        spanning_reads = 0
        mapqs = []

        g_start = loc["gap_start"]
        g_end = loc["gap_end"]

        for l in read_lines:
            parts = l.split("\t")
            if len(parts) < 11:
                continue
            r_start = int(parts[3])
            mapq = int(parts[4])
            cigar = parts[5]
            seq = parts[9]
            qual = parts[10]
            mapqs.append(mapq)

            # Estimate read end on reference (simplified)
            # A read spans if r_start <= g_start - 20 and r_end >= g_end + 20
            # Let's compute reference span from CIGAR:
            import re
            ref_span = sum(int(num) for num, op in re.findall(r'(\d+)([MDN=X])', cigar))
            r_end = r_start + ref_span - 1
            if r_start <= (g_start - 10) and r_end >= (g_end + 10):
                spanning_reads += 1

        avg_mapq = round(sum(mapqs) / len(mapqs), 2) if mapqs else 0.0

        # 2. Samtools mpileup across the region
        mpileup_cmd = [SAMTOOLS, "mpileup", "-Q", "0", "-r", region_str, str(loc["bam"])]
        res_mp = subprocess.run(mpileup_cmd, capture_output=True, text=True, check=True)
        mp_lines = res_mp.stdout.strip().split("\n") if res_mp.stdout.strip() else []

        depths = []
        base_quals = []

        for mpl in mp_lines:
            if not mpl:
                continue
            mparts = mpl.split("\t")
            if len(mparts) < 6:
                continue
            c_name = mparts[0]
            pos = int(mparts[1])
            ref_base = mparts[2]
            depth = int(mparts[3])
            bases_str = mparts[4]
            quals_str = mparts[5]
            q_vals = [ord(c) - 33 for c in quals_str]
            avg_q = round(sum(q_vals) / len(q_vals), 2) if q_vals else 0.0

            depths.append(depth)
            base_quals.extend(q_vals)

            pileup_rows.append({
                "locus_id": loc["locus_id"],
                "contig": c_name,
                "position": pos,
                "ref_base": ref_base,
                "depth": depth,
                "mean_base_qual": avg_q,
                "is_gap_feature": (g_start <= pos <= g_end)
            })

        mean_depth = round(sum(depths) / len(depths), 2) if depths else 0.0
        min_depth = min(depths) if depths else 0
        max_depth = max(depths) if depths else 0
        mean_bqual = round(sum(base_quals) / len(base_quals), 2) if base_quals else 0.0

        locus_results.append({
            "locus_id": loc["locus_id"],
            "platform": loc["platform"],
            "genome": loc["genome"],
            "contig": loc["contig"],
            "region": region_str,
            "feature_description": loc["description"],
            "gap_or_site_span": f"{g_start}..{g_end} ({loc['gap_len']} bp)",
            "overlapping_reads": total_overlapping_reads,
            "spanning_reads": spanning_reads,
            "mean_depth": mean_depth,
            "min_depth": min_depth,
            "max_depth": max_depth,
            "mean_base_qual": mean_bqual,
            "mean_mapq": avg_mapq
        })

    # Write outputs
    tsv_out = out_dir / "locus_read_evidence.tsv"
    with open(tsv_out, "w") as f:
        fields = [
            "locus_id", "platform", "genome", "contig", "region", "feature_description",
            "gap_or_site_span", "overlapping_reads", "spanning_reads",
            "mean_depth", "min_depth", "max_depth", "mean_base_qual", "mean_mapq"
        ]
        f.write("\t".join(fields) + "\n")
        for row in locus_results:
            f.write("\t".join(str(row[k]) for k in fields) + "\n")

    pileup_out = out_dir / "locus_pileup_summary.tsv"
    with open(pileup_out, "w") as f:
        fields = ["locus_id", "contig", "position", "ref_base", "depth", "mean_base_qual", "is_gap_feature"]
        f.write("\t".join(fields) + "\n")
        for row in pileup_rows:
            f.write("\t".join(str(row[k]) for k in fields) + "\n")

    t1 = time.time()
    receipt["end_time"] = time.ctime(t1)
    receipt["elapsed_seconds"] = round(t1 - t0, 2)
    receipt["total_loci_profiled"] = len(locus_results)
    receipt["locus_summary_path"] = str(tsv_out)
    receipt["pileup_summary_path"] = str(pileup_out)

    receipt_out = out_dir / "ibex_h6_execution_receipt.json"
    with open(receipt_out, "w") as f:
        json.dump(receipt, f, indent=2)

    print(f"[{time.ctime()}] All done in {round(t1 - t0, 2)}s! Receipt written to {receipt_out}")

if __name__ == "__main__":
    main()
