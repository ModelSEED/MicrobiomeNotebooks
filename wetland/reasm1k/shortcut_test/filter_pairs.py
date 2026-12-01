#!/usr/bin/env python3
"""Keep the read pairs in which at least one mate did not map (primary) to the KBase assembly.
A read name listed twice in MAPPED (one primary record per mate) means both mates mapped: that pair is dropped.
Usage: filter_pairs.py MAPPED_NAMES R1.fq.gz R2.fq.gz OUT1.fq.gz OUT2.fq.gz   (prints counts as JSON)
"""
import gzip, json, subprocess, sys
from collections import Counter
names, r1, r2, o1, o2 = sys.argv[1:6]
c = Counter(l.rstrip("\n") for l in open(names))
both = {n for n, k in c.items() if k >= 2}; del c
z = lambda p: subprocess.Popen(["gzip", "-dc", p], stdout=subprocess.PIPE).stdout
w = lambda p: subprocess.Popen(["gzip", "-1", "-c"], stdin=subprocess.PIPE, stdout=open(p, "wb"))
a, b = z(r1), z(r2); wa, wb = w(o1), w(o2); n = kept = 0
while True:
    ra = [a.readline() for _ in range(4)]; rb = [b.readline() for _ in range(4)]
    if not ra[0]: break
    n += 1
    if ra[0][1:].split()[0].decode() in both: continue
    kept += 1; wa.stdin.write(b"".join(ra)); wb.stdin.write(b"".join(rb))
wa.stdin.close(); wb.stdin.close(); wa.wait(); wb.wait()
print(json.dumps({"pairs": n, "pairs_both_mapped": n - kept, "pairs_kept": kept, "kept_pct": round(kept / n * 100, 2)}))
