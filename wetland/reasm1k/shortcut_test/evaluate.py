#!/usr/bin/env python3
"""Evaluate the shortcut test (run_test.sh) for one sample: arm A (full 1 kb re-assembly) vs arm B (assembly of the
pairs with an unmapped mate). The KBase assembly (>= 2 kb) is the base both are compared on.

  cost       wall time, CPU time and peak memory: A = MEGAHIT; B = mapping + pair filter + MEGAHIT
  B contigs  classified against the KBase assembly (minimap2 asm5, base-level): "redundant" if >= 95% of the contig
             aligns at >= 99% identity (already in KBase); otherwise "new" (partial overlaps at a KBase contig end are
             counted, and their new sequence is what matters)
  recovery   the target is A's contigs < 2 kb, the sequence the KBase floor dropped (A's >= 2 kb contigs are the KBase
             ones). Each target contig is aligned to B's new contigs (asm5, >= 99% identity): bp covered, and the
             share of target contigs covered over >= 95% of their length
  reads      every read mapped (minimap2 -x sr, primary) to (i) KBase, (ii) A = KBase + target, (iii) KBase + B new
             contigs; share of all reads on a contig. The gain over KBase in (iii) vs (ii) is the key number.
Output: shortcut_test/<run>.json (and printed). Usage: evaluate.py RUN [--threads 16]
"""
import argparse, json, os, re, subprocess
from collections import defaultdict

ap = argparse.ArgumentParser(); ap.add_argument("run"); ap.add_argument("--threads", type=int, default=16); a = ap.parse_args()
R = a.run; W = os.path.expanduser("~/gtdbtk_kbase/shortcut_test"); D = f"{W}/{R}"
MM2 = os.path.expanduser("~/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2")
KB = [f for f in os.listdir(os.path.expanduser("~/gtdbtk_kbase/assemblies")) if f.startswith(R + "_")][0]
KB = os.path.expanduser(f"~/gtdbtk_kbase/assemblies/{KB}")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"); os.makedirs(OUT, exist_ok=True)


def tv(path):
    t = open(path).read()
    g = lambda k: re.search(k + r":\s*(.+)", t).group(1).strip()
    el = g(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\)").split(":")
    wall = sum(float(x) * 60 ** i for i, x in enumerate(reversed(el)))
    return {"wall_s": round(wall), "cpu_s": round(float(g("User time \\(seconds\\)")) + float(g("System time \\(seconds\\)"))),
            "max_rss_gb": round(int(g("Maximum resident set size \\(kbytes\\)")) / 1e6, 1)}


def fasta(path):
    n = None; s = []
    for l in open(path):
        if l[0] == ">":
            if n is not None: yield n, "".join(s)
            n = l[1:].split()[0]; s = []
        else: s.append(l.strip())
    if n is not None: yield n, "".join(s)


def paf(ref, qry, preset, extra=()):
    p = subprocess.run([MM2, "-x", preset, "-c", "-t", str(a.threads), *extra, ref, qry], capture_output=True, text=True, check=True)
    for l in p.stdout.splitlines():
        x = l.split("\t"); yield x[0], int(x[1]), int(x[2]), int(x[3]), x[5], int(x[9]) / int(x[10])


def union(iv):
    tot = 0; e0 = -1
    for s, e in sorted(iv):
        if e <= e0: continue
        tot += e - max(s, e0); e0 = e
    return tot


def reads_on(ref):
    p = subprocess.Popen(f"{MM2} -x sr --secondary=no -t {a.threads} {ref} {D}/{R}_1.fastq.gz {D}/{R}_2.fastq.gz 2>/dev/null"
                         " | awk -F'\\t' '$13 == \"tp:A:P\"' | wc -l", shell=True, stdout=subprocess.PIPE, text=True)
    return int(p.communicate()[0])


o = {"run": R}
o["cost_A"] = tv(f"{D}/A.time")
B = {k: tv(f"{D}/B_{k}.time") for k in ("map", "filter", "megahit")}
o["cost_B"] = {"wall_s": sum(v["wall_s"] for v in B.values()), "cpu_s": sum(v["cpu_s"] for v in B.values()),
               "max_rss_gb": max(v["max_rss_gb"] for v in B.values()), "steps": B}
o["B_wall_vs_A_pct"] = round(o["cost_B"]["wall_s"] / o["cost_A"]["wall_s"] * 100, 1)
o["B_cpu_vs_A_pct"] = round(o["cost_B"]["cpu_s"] / o["cost_A"]["cpu_s"] * 100, 1)
o["pairs"] = json.load(open(f"{D}/B_filter.json"))
total_reads = o["pairs"]["pairs"] * 2

A = dict(fasta(f"{D}/A/final.contigs.fa")); Bc = dict(fasta(f"{D}/B/final.contigs.fa")); K = dict(fasta(KB))
tgt = {n: s for n, s in A.items() if len(s) < 2000}
o["A"] = {"contigs": len(A), "bp": sum(map(len, A.values())), "target_lt2kb_contigs": len(tgt), "target_bp": sum(map(len, tgt.values()))}
# B contigs vs KBase
cov = defaultdict(list)
for q, ql, qs, qe, t, ident in paf(KB, f"{D}/B/final.contigs.fa", "asm5"):
    if ident >= 0.99: cov[q].append((qs, qe))
red = {q for q, s in Bc.items() if union(cov.get(q, [])) >= 0.95 * len(s)}
new = {q: s for q, s in Bc.items() if q not in red}
o["B"] = {"contigs": len(Bc), "bp": sum(map(len, Bc.values())), "redundant_with_kbase_contigs": len(red),
          "redundant_bp": sum(len(Bc[q]) for q in red), "new_contigs": len(new), "new_bp": sum(map(len, new.values())),
          "new_contigs_ge2kb": sum(len(s) >= 2000 for s in new.values()),
          "new_bp_overlapping_a_kbase_end": sum(union(cov[q]) for q in new if q in cov)}
with open(f"{D}/B_new.fa", "w") as fo:
    for q, s in new.items(): fo.write(f">B_{q}\n{s}\n")
with open(f"{D}/A_target.fa", "w") as fo:
    for q, s in tgt.items(): fo.write(f">{q}\n{s}\n")
# recovery of A's < 2 kb contigs by B's new contigs
tc = defaultdict(list)
for q, ql, qs, qe, t, ident in paf(f"{D}/B_new.fa", f"{D}/A_target.fa", "asm5"):
    if ident >= 0.99: tc[q].append((qs, qe))
bp_cov = sum(union(v) for v in tc.values())
o["recovery"] = {"target_bp_covered_pct": round(bp_cov / o["A"]["target_bp"] * 100, 2),
                 "target_contigs_ge95pct_covered_pct": round(sum(union(tc[q]) >= 0.95 * len(s) for q, s in tgt.items()) / len(tgt) * 100, 2)}
# reads
for name, files in (("kbase", [KB]), ("A_full", [f"{D}/A/final.contigs.fa"]), ("kbase_plus_B", [KB, f"{D}/B_new.fa"])):
    ref = f"{D}/ref_{name}.fa"
    with open(ref, "w") as fo:
        for f in files: fo.write(open(f).read())
    o.setdefault("reads_on_contigs_pct", {})[name] = round(reads_on(ref) / total_reads * 100, 2); os.remove(ref)
r = o["reads_on_contigs_pct"]
o["read_gain_over_kbase"] = {"A_full_points": round(r["A_full"] - r["kbase"], 2), "B_points": round(r["kbase_plus_B"] - r["kbase"], 2),
                             "B_share_of_A_gain_pct": round((r["kbase_plus_B"] - r["kbase"]) / max(1e-9, r["A_full"] - r["kbase"]) * 100, 1)}
json.dump(o, open(f"{OUT}/{R}.json", "w"), indent=1); print(json.dumps(o, indent=1))
