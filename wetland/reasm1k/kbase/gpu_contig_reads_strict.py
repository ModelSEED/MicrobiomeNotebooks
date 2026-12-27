#!/usr/bin/env python3
"""gpu_contig_reads_strict.py (superseded 2026-12-09 ~2:30 PM CST by gpu_contig_reads.py, the looser minimap2-like rule; kept for pass-0-consistent counts): per-contig read counts for a wetland 1 kb re-assembly from the GPU pass-0 mappings
(2026-12-09, Andrew: "put the whole pipeline through the gpus and ensure that all of the results are through the gpu to be
consistent"). Replaces the CPU count (minimap2 -x sr --secondary=no primaries, <run>.contig_reads.tsv). Checked on
SRR14626312: the GPU rule counts ~11% fewer mates (it needs >= 50% of the mate aligned at >= 90% identity; minimap2 keeps
clipped primaries), median per-contig GPU/CPU 0.90 (IQR 0.80-0.96). Both methods pile adapter-bearing reads onto a few
contigs that contain the TruSeq adapter (AGATCGGAAGAGC), but onto different ones, so flag those contigs downstream.

Rule = pass 0's own "mate aligned" rule (mag_read_lca._unassembled_gpu): a mate counts when any candidate has
columns >= MIN_QCOV x L, identity (matches / columns) >= MIN_ID and score > 0; it is counted on the contig of its best
passing candidate (highest score, then most columns). L = the run's mate length from ENA (base_count / (2 x read_count)); the parquet does
not store read lengths. Checks written to <out>.json: sum of counts vs unassembled.json's mates_aligned (pass 0 used each
read's real length and counts a mate aligned if ANY candidate passes), pairs vs ENA read_count.

Runs whose mates vary in length (trimmed reads; ~135 of 777) cannot meet that check with one L. For them (any run where
the fixed-L count != mates_aligned) the rule becomes "pairmask_lb": only pairs that pass 0 called aligned
(<run>.unassembled.mask.npy, exact per pair) count, and a mate counts if a candidate has columns >= MIN_QCOV x Lb, where
Lb = the largest query_end among the mate's stored rows (a lower bound on its length). On 3 such runs this came within
+0.25%, +0.42% and +0.94% of mates_aligned (mean-L: -6.9% to +0.8%). The JSON records the rule used and both counts.

Runs processed after 2026-12-09 ~1:30 PM CST (workers restarted on prFBA's patched pass 0) carry
<run>.assembly.contig_mates.tsv, named in unassembled.json: pass 0's own counts with real read lengths. When present it
is used as is (rule "pass0") and nothing is recomputed.

Outputs: <out>.tsv (contig <TAB> mates, contigs with 0 omitted; same format as contig_reads.tsv) and <out>.json.
usage: gpu_contig_reads.py --rundir DIR (holding <run>.assembly.mappings.parquet, .meta.json, .unassembled.json)
                           --read-count N --base-count N --out PREFIX [--min-qcov 0.5 --min-id 0.9]
"""
import argparse, json, os
import numpy as np, pyarrow.parquet as pq

ap = argparse.ArgumentParser()
ap.add_argument("--rundir", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--read-count", type=int, required=True); ap.add_argument("--base-count", type=int, required=True)
ap.add_argument("--min-qcov", type=float, default=None); ap.add_argument("--min-id", type=float, default=None)
a = ap.parse_args()
run = os.path.basename(os.path.normpath(a.rundir))
P = os.path.join(a.rundir, run)
un = json.load(open(P + ".unassembled.json"))
qcov = a.min_qcov if a.min_qcov is not None else un.get("min_qcov", 0.5)
mid = a.min_id if a.min_id is not None else un.get("min_id", 0.9)
L = a.base_count / (2 * a.read_count)
names = [c.split("::", 1)[1] for c in json.load(open(P + ".assembly.mappings.meta.json"))["contigs"]]
CM = os.path.join(a.rundir, un["contig_mates"]) if un.get("contig_mates") else None
if CM and os.path.exists(CM):                   # pass 0 itself wrote per-contig counts (prFBA, 2026-12-09 ~12:05 PM CST):
    import pandas as pd                          # real read lengths, exact by construction; use them as they are
    cm = pd.read_csv(CM, sep="\t")
    cm = cm[cm.mates > 0]
    cm.to_csv(a.out + ".tsv.tmp", sep="\t", header=False, index=False); os.replace(a.out + ".tsv.tmp", a.out + ".tsv")
    tot = int(cm.mates.sum())
    info = dict(run=run, rule="pass0", rule_text=un.get("contig_mates_rule"), L=round(a.base_count / (2 * a.read_count), 2),
                min_qcov=un.get("min_qcov"), min_id=un.get("min_id"), mates_counted=tot,
                pass0_mates_aligned=un.get("mates_aligned"), pairs=un.get("pairs"), ena_read_count=a.read_count,
                pairs_match=un.get("pairs") == a.read_count,
                counted_vs_pass0=round(tot / max(un.get("mates_aligned") or 1, 1), 5), exact=tot == un.get("mates_aligned"),
                reads_total=2 * (un.get("pairs") or 0), contigs_with_reads=int(len(cm)), source=os.path.basename(CM))
    json.dump(info, open(a.out + ".json", "w"), indent=1); print(json.dumps(info)); raise SystemExit(0)

pf = pq.ParquetFile(P + ".assembly.mappings.parquet")
cols = ["read_ordinal", "mate", "contig_id", "query_end", "score", "matches", "columns"]
md = pf.metadata
oi = pf.schema_arrow.get_field_index("read_ordinal")
iv = sorted((md.row_group(i).column(oi).statistics.min, md.row_group(i).column(oi).statistics.max, i)
            for i in range(pf.num_row_groups))
clusters, cur, hi = [], [], None                 # a pass-0 batch is written as several row groups with overlapping
for lo, h, i in iv:                              # ordinal ranges; batches themselves are disjoint, so merge
    if cur and lo > hi:                          # overlapping intervals and handle each merged batch whole
        clusters.append(cur); cur, hi = [], None
    cur.append(i); hi = h if hi is None else max(hi, h)
if cur:
    clusters.append(cur)


def count(rule, aligned_pair=None):
    counts = np.zeros(len(names), np.int64); mates_best = 0
    for cl in clusters:
        t = pf.read_row_groups(cl, columns=cols)
        arr = {c: t[c].to_numpy() for c in cols}
        key = arr["read_ordinal"].astype(np.int64) * 2 + (arr["mate"].astype(np.int64) - 1)
        if key.size == 0:
            continue
        o = np.argsort(key, kind="stable"); key = key[o]
        arr = {c: v[o] for c, v in arr.items()}
        st = np.r_[0, np.flatnonzero(key[1:] != key[:-1]) + 1]
        mates_best += int(st.size)
        if rule == "fixed":
            thr = qcov * L
        else:                                    # per-mate lower bound on its length: its largest query_end
            thr = qcov * np.repeat(np.maximum.reduceat(arr["query_end"].astype(np.int64), st), np.diff(np.r_[st, key.size]))
        ok = (arr["columns"] >= thr) & (arr["matches"] >= mid * arr["columns"]) & (arr["score"] > 0)
        if aligned_pair is not None:
            ok &= aligned_pair[key // 2]
        key, cid, sc, co = key[ok], arr["contig_id"][ok], arr["score"][ok], arr["columns"][ok]
        o = np.lexsort((-co, -sc, key))          # among passing candidates: best score, then most columns
        k = key[o]
        first = np.ones(k.size, bool); first[1:] = k[1:] != k[:-1]
        counts += np.bincount(cid[o][first], minlength=len(names))
    return counts, mates_best


counts, mates_best = count("fixed")
rule, fixed_counted = "fixed", int(counts.sum())
if fixed_counted != un.get("mates_aligned"):
    m = np.load(P + ".unassembled.mask.npy")
    aligned_pair = ~np.unpackbits(m)[: un["pairs"]].astype(bool)
    counts, _ = count("pairmask_lb", aligned_pair)
    rule = "pairmask_lb"

nz = np.flatnonzero(counts)
with open(a.out + ".tsv.tmp", "w") as fh:
    fh.writelines(f"{names[i]}\t{counts[i]}\n" for i in nz)
os.replace(a.out + ".tsv.tmp", a.out + ".tsv")
RULES = {"fixed": f"each mate on its best (score, then columns) candidate among those with columns >= {qcov} x L, identity >= {mid}, score > 0",
         "pairmask_lb": f"as fixed, but L = the mate's largest stored query_end (lower bound on its length) and only pairs pass 0 called aligned (unassembled.mask.npy)"}
info = dict(run=run, rule=rule, rule_text=RULES[rule], L=round(L, 2), min_qcov=qcov, min_id=mid, mates_with_candidate=mates_best,
            mates_counted=int(counts.sum()), fixed_rule_counted=fixed_counted,
            pass0_mates_aligned=un.get("mates_aligned"), pairs=un.get("pairs"), ena_read_count=a.read_count,
            pairs_match=un.get("pairs") == a.read_count,
            counted_vs_pass0=round(int(counts.sum()) / max(un.get("mates_aligned") or 1, 1), 5),
            exact=int(counts.sum()) == un.get("mates_aligned"),
            reads_total=2 * (un.get("pairs") or 0), contigs_with_reads=int(nz.size))
json.dump(info, open(a.out + ".json", "w"), indent=1)
print(json.dumps(info))
