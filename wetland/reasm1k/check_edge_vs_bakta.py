#!/usr/bin/env python3
"""Validation for edge_genes.py on a pilot: does pyrodigal closed mode reproduce Bakta's CDS calls (so that "edge genes"
are exactly the genes Bakta lacks)? Compares CDS coordinates (contig, start, stop, strand) of Bakta's feature table with
edge_genes' closed-mode calls, and checks that no kept edge gene coincides with a Bakta CDS.
Usage: python3.11 -I check_edge_vs_bakta.py IN.fna BAKTA.tsv EDGE.tsv
"""
import sys, pyrodigal
fa, bk, ed = sys.argv[1:4]
def fasta(path):
    n = None; s = []
    for l in open(path):
        if l[0] == ">":
            if n is not None: yield n, "".join(s)
            n = l[1:].split()[0]; s = []
        else: s.append(l.strip())
    if n is not None: yield n, "".join(s)
gf = pyrodigal.GeneFinder(meta=True, closed=True, mask=True)
mine = {(c, g.begin, g.end, "+" if g.strand == 1 else "-") for c, s in fasta(fa) for g in gf.find_genes(s.encode())}
bak = set()
for l in open(bk):
    if l[0] == "#": continue
    p = l.rstrip("\n").split("\t")
    if p[1] == "cds": bak.add((p[0], int(p[2]), int(p[3]), p[4]))
both = mine & bak
print(f"closed-mode pyrodigal {len(mine)}, Bakta CDS {len(bak)}, identical {len(both)} "
      f"({len(both)/len(bak)*100:.2f}% of Bakta, {len(both)/len(mine)*100:.2f}% of pyrodigal)")
edge = [l.split("\t") for l in open(ed)][1:]
clash = sum(1 for e in edge for b in [(e[1], int(e[2]), int(e[3]), e[4])] if b in bak)
print(f"edge genes {len(edge)}, identical to a Bakta CDS: {clash}")
