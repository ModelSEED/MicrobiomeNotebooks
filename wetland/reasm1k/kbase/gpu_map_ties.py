#!/usr/bin/env python3
"""gpu_map_ties.py: are the CPU-vs-GPU per-contig read-count differences (gpu_map_compare.py) only tie-breaking among
equally good hits? (2026-12-09, Andrew: "if the difference comes from arbitrary tie breaking, then the differences aren't
significant and it's fine".) For every mate, the tied set = contigs whose GPU candidate has the mate's best score. Per
contig: lo = mates whose best is unique to it, hi = mates with it in their tied set. The CPU count (minimap2 primary) is
tie-explained if lo <= cpu <= hi (with a 2 % / 5-read slack). Also reports how much of the total |gpu - cpu| lies on
contigs where the CPU count is outside [lo, hi].
usage: gpu_map_ties.py --parquet P --meta META.json --cpu CONTIG_READS.tsv [--json OUT]"""
import argparse, json
import numpy as np, pandas as pd, pyarrow.parquet as pq
ap = argparse.ArgumentParser()
ap.add_argument("--parquet", required=True); ap.add_argument("--meta", required=True)
ap.add_argument("--cpu", required=True); ap.add_argument("--json")
a = ap.parse_args()
names = [c.split("::", 1)[1] for c in json.load(open(a.meta))["contigs"]]
t = pq.read_table(a.parquet, columns=["read_ordinal", "mate", "contig_id", "score", "columns"])
key = t["read_ordinal"].to_numpy() * 2 + (t["mate"].to_numpy().astype(np.int64) - 1)
cid = t["contig_id"].to_numpy(); sc = t["score"].to_numpy(); co = t["columns"].to_numpy()
del t
o = np.lexsort((-co, -sc, key)); key, cid, sc, co = key[o], cid[o], sc[o], co[o]
start = np.ones(len(key), bool); start[1:] = key[1:] != key[:-1]
gidx = np.cumsum(start) - 1
best = sc[start][gidx]
tied = sc == best
# a contig can appear twice for one mate (two candidates); count it once per mate
pair = gidx.astype(np.int64) * (len(names) + 1) + cid
tk = tied & np.r_[True, pair[1:] != pair[:-1]]          # rows are grouped by mate; dedupe adjacent same contig is enough after sort by contig
# robust dedupe: unique (mate, contig) among tied rows
u = np.unique(pair[tied])
um, uc = u // (len(names) + 1), u % (len(names) + 1)
ntie = np.bincount(um, minlength=gidx[-1] + 1)
hi = np.bincount(uc, minlength=len(names))
lo = np.bincount(uc[ntie[um] == 1], minlength=len(names))
first_c = cid[start]
gpu = np.bincount(first_c, minlength=len(names))
cpu = pd.read_csv(a.cpu, sep="\t", header=None, names=["contig", "cpu"]).set_index("contig")["cpu"]
d = pd.DataFrame({"gpu": gpu, "lo": lo, "hi": hi}, index=names).join(cpu, how="outer").fillna(0)
slack = np.maximum(5, 0.02 * d["cpu"])
inside = (d["cpu"] >= d["lo"] - slack) & (d["cpu"] <= d["hi"] + slack)
diff = (d["gpu"] - d["cpu"]).abs()
res = {"mates": int(start.sum()), "mates_with_ties": int((ntie > 1).sum()), "share_mates_tied": round(float((ntie > 1).mean()), 4),
       "contigs": len(d), "contigs_cpu_inside_tie_range": round(float(inside.mean()), 4),
       "abs_diff_total": int(diff.sum()), "abs_diff_outside_share": round(float(diff[~inside].sum() / max(diff.sum(), 1)), 4),
       "cpu_reads_on_outside_contigs_share": round(float(d.loc[~inside, "cpu"].sum() / d["cpu"].sum()), 4)}
top = d.assign(diff=diff).sort_values("diff", ascending=False).head(10)
res["top"] = [{"contig": c, "cpu": int(r.cpu), "gpu": int(r.gpu), "lo": int(r.lo), "hi": int(r.hi), "inside": bool(inside[c])} for c, r in top.iterrows()]
out = d[~inside].assign(diff=diff[~inside]).sort_values("diff", ascending=False).head(10)
res["top_outside"] = [{"contig": c, "cpu": int(r.cpu), "gpu": int(r.gpu), "lo": int(r.lo), "hi": int(r.hi)} for c, r in out.iterrows()]
print(json.dumps(res, indent=1))
if a.json: json.dump(res, open(a.json, "w"), indent=1)
