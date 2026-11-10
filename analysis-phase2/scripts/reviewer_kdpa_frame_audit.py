#!/usr/bin/env python3
"""Round-4 audit: reading-frame relationship of the two D16-lineage KdpA ORFs.
Inputs: within-lineage-v1/kdp-regions.fna and gene-evidence.tsv (read-only)."""
import csv, json, sys, hashlib
from pathlib import Path
W = Path(sys.argv[1]); OUT = Path(sys.argv[2])
seqs = {}; name = None
for l in open(W / 'kdp-regions.fna'):
    l = l.strip()
    if l.startswith('>'):
        name = l[1:]; seqs[name] = []
    elif l:
        seqs[name].append(l.upper())
seqs = {k: ''.join(v) for k, v in seqs.items()}
B = 'TCAG'; AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
code = {x+y+z: AA[16*B.index(x)+4*B.index(y)+B.index(z)] for x in B for y in B for z in B}
tr = lambda s: ''.join(code.get(s[i:i+3], 'X') for i in range(0, len(s)-2, 3))
rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
ev = [r for r in csv.DictReader(open(W / 'gene-evidence.tsv'), delimiter='\t') if r['ko'] == 'K01546']
out = {}
for g in ['C-21.1', 'D13_ont.6', 'D13_pb.3', 'D16_ont.3', 'D16_pb.15']:
    rows = sorted([r for r in ev if r['genome'] == g], key=lambda r: int(r['hmm_start']))
    key = next(k for k in seqs if k.startswith(g + '|'))
    off = int(key.split('|')[2].split('-')[0]); s = seqs[key]
    strand = rows[0]['strand']
    if strand == '1':
        n, c = rows
        start, end = int(n['start']), int(c['end'])
        region = s[start-off:end-off+1]
        c_off = int(c['start']) - start
        n_len = int(n['end']) - start + 1
    else:
        n, c = rows
        start, end = int(c['start']), int(n['end'])
        region = rc(s[start-off:end-off+1])
        c_off = end - int(c['end'])
        n_len = end - int(n['start']) + 1
    f0 = tr(region); fc = tr(region[c_off % 3:])
    stops0 = [i for i, x in enumerate(f0) if x == '*']
    stopsc = [i*3 + c_off % 3 for i, x in enumerate(fc) if x == '*' and i*3 + c_off % 3 < c_off]
    open_from = (max(stopsc) + 3) if stopsc else 0
    out[g] = dict(strand=strand, n_orf_nt=n_len, c_orf_start_offset_nt=c_off,
                  c_frame_relative_to_n=c_off % 3, intergenic_nt=c_off - n_len,
                  n_frame_first_stop_nt=stops0[0]*3 if stops0 else None,
                  c_frame_open_upstream_from_nt=open_from,
                  overlap_of_open_frames_nt=(stops0[0]*3 - open_from) if stops0 else None,
                  fused_length_aa_if_single_indel=round((len(region) - 3) / 3),
                  hmm_intervals=[(n['hmm_start'], n['hmm_end']), (c['hmm_start'], c['hmm_end'])],
                  region_sha256=hashlib.sha256(region.encode()).hexdigest())
(OUT / 'kdpa-frame.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(out, indent=1))
