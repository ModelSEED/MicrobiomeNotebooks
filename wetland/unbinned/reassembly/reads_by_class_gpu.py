#!/usr/bin/env python3
"""Share of each sample's reads per contig class, from the GPU read->contig counts (2026-12-09, Andrew: "put the whole
pipeline through the gpus and ensure that all of the results are through the gpu to be consistent").

Same classes and fields as reads_by_class.py (the CPU minimap2 version, kept as the reference in reassembly_reads.json),
but the counts are <run>.contig_reads.gpu.tsv from reasm1k/kbase/gpu_contig_reads.py (>= 30 columns at >= 80% identity on the
GPU seedmap mappings) and reads_total = 2 x pass-0 pairs from <run>.contig_reads.gpu.json. Extra fields: count_rule,
mates_counted, pass0_mates_aligned and counted_vs_pass0 (the count is looser than pass 0's split), and adapter_contig_reads_pct
(reads on contigs containing the TruSeq adapter AGATCGGAAGAGC or its reverse complement; assembly artifacts that both
mappers load with reads, so read shares can be quoted with and without them).
Inputs: ~/gtdbtk_kbase/reasm/<run>.classes.tsv.gz, .min1000.fa.gz, .contig_reads.gpu.tsv, .contig_reads.gpu.json
Output: $REASM_OUT/reassembly_reads_gpu.json (default wetland/reasm1k/results), updated under a lock.
Usage: ~/Documents/py_venv/bin/python -I reads_by_class_gpu.py RUN [RUN ...]
"""
import fcntl, gzip, json, os, re, sys
import pandas as pd

RE = os.path.expanduser("~/gtdbtk_kbase/reasm")
OUT = os.environ.get("REASM_OUT") or os.path.expanduser("~/Documents/MicrobiomeNotebooks/wetland/reasm1k/results")
P = f"{OUT}/reassembly_reads_gpu.json"
AD = re.compile("AGATCGGAAGAGC|GCTCTTCCGATCT")


def adapter_contigs(run):
    out, name, seq = set(), None, []
    f = f"{RE}/{run}.min1000.fa.gz"
    if not os.path.exists(f):
        if not os.path.exists(f[:-3]):
            return None                          # no assembly FASTA here: adapter fields left empty
        fh = open(f[:-3])
    else:
        fh = gzip.open(f, "rt")
    for l in fh:
        if l[0] == ">":
            if name and AD.search("".join(seq)):
                out.add(name)
            name, seq = l[1:].split()[0], []
        else:
            seq.append(l.strip())
    if name and AD.search("".join(seq)):
        out.add(name)
    return out


res = {}
for run in sys.argv[1:]:
    meta = json.load(open(f"{RE}/{run}.contig_reads.gpu.json"))
    tot = int(meta["reads_total"])
    c = pd.read_csv(f"{RE}/{run}.classes.tsv.gz", sep="\t", keep_default_na=False)
    r = pd.read_csv(f"{RE}/{run}.contig_reads.gpu.tsv", sep="\t", header=None, names=["contig", "reads"])
    missing = int((~r.contig.isin(c.contig)).sum())
    if missing:
        sys.exit(f"{run}: {missing} counted contigs are not in classes.tsv.gz (different assembly?)")
    c = c.merge(r, on="contig", how="left").fillna({"reads": 0})
    g = c.groupby("class").agg(reads=("reads", "sum"), bp=("length", "sum"))
    o = {"reads_total": tot, "reads_mapped_pct": round(g.reads.sum() / tot * 100, 2)}
    dens_b = g.loc["binned", "reads"] / g.loc["binned", "bp"] if "binned" in g.index else float("nan")
    for k in ("binned", "unb_2.5", "unb_2.0", "unb_1.0"):
        if k in g.index:
            o[f"{k}_reads_pct"] = round(g.loc[k, "reads"] / tot * 100, 2)
            o[f"{k}_depth_rel_binned"] = round((g.loc[k, "reads"] / g.loc[k, "bp"]) / dens_b, 3)
    o["unmapped_pct"] = round(100 - g.reads.sum() / tot * 100, 2)
    o["kbase_2kb_floor_reads_pct"] = round(g.loc[[k for k in ("binned", "unb_2.5", "unb_2.0") if k in g.index], "reads"].sum() / tot * 100, 2)
    o["gain_from_1kb_floor_reads_pct"] = o.get("unb_1.0_reads_pct", 0.0)
    ad = adapter_contigs(run)
    o["adapter_contigs"] = None if ad is None else len(ad)
    o["adapter_contig_reads_pct"] = None if ad is None else round(c.loc[c.contig.isin(ad), "reads"].sum() / tot * 100, 2)
    o.update(counts="gpu", count_rule=meta["rule"], mates_counted=meta["mates_counted"],
             pass0_mates_aligned=meta.get("pass0_mates_aligned"), counted_vs_pass0=meta["counted_vs_pass0"],
             pairs_match_ena=meta["pairs_match"])
    res[run] = o; print(run, json.dumps(o), flush=True)

os.makedirs(OUT, exist_ok=True)
with open(P + ".lock", "w") as lk:
    fcntl.flock(lk, fcntl.LOCK_EX)
    summ = json.load(open(P)) if os.path.exists(P) else {}
    summ.update(res)
    json.dump(summ, open(P + ".tmp", "w"), indent=1); os.replace(P + ".tmp", P)
