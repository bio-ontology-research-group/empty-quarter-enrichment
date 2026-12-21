#!/usr/bin/env python3
"""Allele-level read support at a locus from `samtools mpileup -f` output (stdin).
Usage: pile.py LABEL GAP_START GAP_END  -> per-position rows on stdout."""
import sys, re
label, gs, ge = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
for line in sys.stdin:
    c, pos, ref, depth, bases = line.rstrip("\n").split("\t")[:5]
    pos = int(pos); s = bases; i = 0
    match = mism = dele = ins = delstart = 0
    while i < len(s):
        ch = s[i]
        if ch == "^": i += 2; continue
        if ch == "$": i += 1; continue
        if ch in "+-":
            m = re.match(r"\d+", s[i+1:]); n = int(m.group()); i += 1 + len(m.group()) + n
            if ch == "+": ins += 1
            else: delstart += 1
            continue
        if ch in ".,": match += 1
        elif ch == "*" or ch == "#": dele += 1
        elif ch in "ACGTNacgtn": mism += 1
        i += 1
    print(label, c, pos, ref.upper(), depth, match, mism, dele, ins, delstart, int(gs <= pos <= ge), sep="\t")
