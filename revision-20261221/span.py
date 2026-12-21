#!/usr/bin/env python3
"""Count primary MAPQ>=20 reads spanning [gs-10, ge+10] from SAM on stdin."""
import sys, re
gs, ge = int(sys.argv[1]), int(sys.argv[2]); n = sp = 0
for l in sys.stdin:
    p = l.split("\t", 6); st = int(p[3])
    en = st + sum(int(a) for a, o in re.findall(r"(\d+)([MDN=X])", p[5])) - 1
    n += 1; sp += (st <= gs - 10 and en >= ge + 10)
print(n, sp, sep="\t")
