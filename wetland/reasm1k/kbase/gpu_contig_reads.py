#!/usr/bin/env python3
"""gpu_contig_reads.py: per-contig read counts for a wetland 1 kb re-assembly, from the GPU seedmap mappings that the
unassembled-read worker's pass 0 stores (<run>.assembly.mappings.parquet). Replaces the CPU count (minimap2 -x sr
--secondary=no primaries, <run>.contig_reads.tsv).
2026-12-09, Andrew: ~11:40 AM CST "put the whole pipeline through the gpus and ensure that all of the results are through
the gpu to be consistent"; ~2:10 PM CST "can the gpu mapping be loosened to match the cpu threshold? more mapped reads
should be preferable here".

Rule (default): each mate is counted once, on its best candidate (highest score, then most columns) among those with
>= MIN_COLS aligned columns (30) at identity (matches / columns) >= MIN_IDENT (0.8) and score > 0. It does not depend on
read length, so it is the same rule for every run, fixed-length or trimmed. Calibrated on 4 runs against minimap2's
counts (GPU / CPU total): 0.97 (SRR14626312, 151 bp), 0.98 (SRR21679861, 251 bp), 0.93 (SRR13615826, trimmed),
0.95 (SRR9617301, trimmed). Pass 0's own rule (>= 50% of the mate at >= 90% identity; gpu_contig_reads_strict.py) gave
0.67-0.89, and minimap2's own score floor (2 x matches - 8 x mismatches >= 40) gave 0.96-1.14.
Caveats: the parquet keeps every candidate with >= 50 columns plus each mate's best, so a 30-49-column candidate that is
not its mate's best is not seen (that mate is then counted on its best passing stored candidate, if any). Counts are
looser than pass 0's unassembled split: a mate can be counted here and still be "unassembled" for pass 0. Both aligners
load reads onto a few contigs that contain the TruSeq adapter (different ones), so flag those downstream.

Outputs: <out>.tsv (contig <TAB> mates, contigs with 0 omitted; same format as contig_reads.tsv) and <out>.json (rule,
thresholds, mates counted, pass 0's mates_aligned and the strict fixed-L count for reference, pairs vs ENA, reads_total
= 2 x pairs).
usage: gpu_contig_reads.py --rundir DIR (holding <run>.assembly.mappings.parquet, .meta.json, .unassembled.json)
                           --read-count N --base-count N --out PREFIX [--min-cols 30 --min-ident 0.8]
"""
import argparse, json, os
import numpy as np, pyarrow.parquet as pq

ap = argparse.ArgumentParser()
ap.add_argument("--rundir", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--read-count", type=int, required=True); ap.add_argument("--base-count", type=int, required=True)
ap.add_argument("--min-cols", type=int, default=30); ap.add_argument("--min-ident", type=float, default=0.8)
a = ap.parse_args()
run = os.path.basename(os.path.normpath(a.rundir))
P = os.path.join(a.rundir, run)
un = json.load(open(P + ".unassembled.json"))
L = a.base_count / (2 * a.read_count)
qcov, mid = un.get("min_qcov", 0.5), un.get("min_id", 0.9)
names = [c.split("::", 1)[1] for c in json.load(open(P + ".assembly.mappings.meta.json"))["contigs"]]

pf = pq.ParquetFile(P + ".assembly.mappings.parquet")
cols = ["read_ordinal", "mate", "contig_id", "score", "matches", "columns"]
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


def best(key, ok, cid, sc, co):
    """contig of each mate's best passing candidate (highest score, then most columns)"""
    key, cid, sc, co = key[ok], cid[ok], sc[ok], co[ok]
    o = np.lexsort((-co, -sc, key))
    k = key[o]
    first = np.ones(k.size, bool); first[1:] = k[1:] != k[:-1]
    return cid[o][first]


counts = np.zeros(len(names), np.int64)
mates_any = strict = 0
for cl in clusters:
    t = pf.read_row_groups(cl, columns=cols)
    arr = {c: t[c].to_numpy() for c in cols}
    key = arr["read_ordinal"].astype(np.int64) * 2 + (arr["mate"].astype(np.int64) - 1)
    if key.size == 0:
        continue
    mates_any += int(np.unique(key).size)
    co = arr["columns"].astype(np.int64); m = arr["matches"].astype(np.int64); sc = arr["score"]
    good = sc > 0
    ok = good & (co >= a.min_cols) & (m >= a.min_ident * co)
    counts += np.bincount(best(key, ok, arr["contig_id"], sc, co), minlength=len(names))
    strict += int(np.unique(key[good & (co >= qcov * L) & (m >= mid * co)]).size)   # reference only (one L per run)

nz = np.flatnonzero(counts)
with open(a.out + ".tsv.tmp", "w") as fh:
    fh.writelines(f"{names[i]}\t{counts[i]}\n" for i in nz)
os.replace(a.out + ".tsv.tmp", a.out + ".tsv")
tot = int(counts.sum())
info = dict(run=run, rule=f"loose_c{a.min_cols}_i{round(a.min_ident * 100)}",
            rule_text=f"each mate on its best (score, then columns) candidate among those with columns >= {a.min_cols}, "
                      f"identity >= {a.min_ident}, score > 0 (length-free)",
            min_cols=a.min_cols, min_ident=a.min_ident, L_mean=round(L, 2), mates_with_candidate=mates_any, mates_counted=tot,
            pass0_mates_aligned=un.get("mates_aligned"), strict_fixedL_counted=strict,
            counted_vs_pass0=round(tot / max(un.get("mates_aligned") or 1, 1), 5),
            pairs=un.get("pairs"), ena_read_count=a.read_count, pairs_match=un.get("pairs") == a.read_count,
            reads_total=2 * (un.get("pairs") or 0), contigs_with_reads=int(nz.size))
json.dump(info, open(a.out + ".json.tmp", "w"), indent=1); os.replace(a.out + ".json.tmp", a.out + ".json")
print(json.dumps(info))
