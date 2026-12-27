#!/usr/bin/env python3
"""gpu_map_compare.py: does the GPU read->own-assembly mapping (gpusw.seedmap pass 0, <run>.assembly.mappings.parquet)
reproduce the CPU per-contig read counts (<run>.contig_reads.tsv: minimap2 2.28 -x sr --secondary=no, primary
alignments per contig, each mate counted)? (2026-12-09, Andrew: "run the comparison, and if the results are nearly
identical, switch completely to gpu".)

GPU count per contig = mates whose best candidate (highest score, then most columns; the parquet stores every mate's
best) lies on that contig and passes a filter. Filters tried: none, and identity (matches/columns) >= 0.9 with
columns >= 50 / 75 / 100. Reports totals, Pearson/Spearman over contigs, the share of contigs within 5 % / 10 %, and the
same for 1-2 kb contigs (the reasm1k analysis target).

usage: gpu_map_compare.py --parquet P --meta META.json --cpu CONTIG_READS.tsv --asm ASM.fa(.gz) [--json OUT]
"""
import argparse, gzip, json, re
import numpy as np, pandas as pd, pyarrow.parquet as pq

ap = argparse.ArgumentParser()
ap.add_argument("--parquet", required=True); ap.add_argument("--meta", required=True)
ap.add_argument("--cpu", required=True); ap.add_argument("--asm", required=True); ap.add_argument("--json")
a = ap.parse_args()

meta = json.load(open(a.meta))
names = [c.split("::", 1)[1] for c in meta["contigs"]]
lens = {}
op = gzip.open if a.asm.endswith(".gz") else open
for l in op(a.asm, "rt"):
    if l.startswith(">"):
        m = re.search(r"len=(\d+)", l); lens[l[1:].split()[0]] = int(m.group(1))

t = pq.read_table(a.parquet, columns=["read_ordinal", "mate", "contig_id", "score", "matches", "columns"])
ro = t["read_ordinal"].to_numpy(); mt = t["mate"].to_numpy().astype(np.int64); cid = t["contig_id"].to_numpy()
sc = t["score"].to_numpy(); ma = t["matches"].to_numpy(); co = t["columns"].to_numpy()
del t
key = ro * 2 + (mt - 1)
o = np.lexsort((-co, -sc, key))                 # per mate: best score, then most columns, first
key, cid, ma, co = key[o], cid[o], ma[o], co[o]
first = np.ones(len(key), bool); first[1:] = key[1:] != key[:-1]
cid, ma, co = cid[first], ma[first], co[first]
ident = ma / np.maximum(co, 1)
cpu = pd.read_csv(a.cpu, sep="\t", header=None, names=["contig", "cpu"]).set_index("contig")["cpu"]

out = {"mates_with_candidate": int(first.sum()), "cpu_total": int(cpu.sum()), "filters": {}}
for lab, keep in [("none", np.ones(len(cid), bool))] + [
        (f"id>=0.9,cols>={c}", (ident >= 0.9) & (co >= c)) for c in (50, 75, 100)]:
    g = pd.Series(np.bincount(cid[keep], minlength=len(names)), index=names, name="gpu")
    d = pd.concat([cpu, g], axis=1).fillna(0)
    d["len"] = [lens.get(c, 0) for c in d.index]
    res = {}
    for part, s in (("all", d), ("1-2kb", d[d["len"] < 2000])):
        rel = (s["gpu"] - s["cpu"]).abs() / s["cpu"].clip(lower=1)
        res[part] = {"contigs": len(s), "cpu": int(s["cpu"].sum()), "gpu": int(s["gpu"].sum()),
                     "total_ratio": round(s["gpu"].sum() / max(s["cpu"].sum(), 1), 4),
                     "pearson": round(s["cpu"].corr(s["gpu"]), 5),
                     "spearman": round(s["cpu"].corr(s["gpu"], method="spearman"), 5),
                     "within5pct": round(float((rel <= 0.05).mean()), 4), "within10pct": round(float((rel <= 0.10).mean()), 4),
                     "median_abs_rel": round(float(rel.median()), 4)}
    out["filters"][lab] = res
    if lab == "none":
        d["diff"] = d["gpu"] - d["cpu"]
        top = d.reindex(d["diff"].abs().sort_values(ascending=False).index).head(8)
        out["top_diff_none"] = [{"contig": c, "len": int(r["len"]), "cpu": int(r["cpu"]), "gpu": int(r["gpu"])} for c, r in top.iterrows()]
        out["abs_diff_top20_share"] = round(float(d["diff"].abs().nlargest(20).sum() / d["diff"].abs().sum()), 4)
print(json.dumps(out, indent=1))
if a.json:
    json.dump(out, open(a.json, "w"), indent=1)
