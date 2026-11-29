#!/usr/bin/env python3
"""Edge-tolerant gene pass for the 1-2 kb contigs (per Andrew, 2026-11-29), run beside Bakta's coding-mode run.

Why: Bakta calls genes on linear contigs with pyrodigal closed=True, so a gene that runs off a contig end is never
called. On the 4 pilot samples 74% of the genes on 1-2 kb contigs touch an edge, and Bakta finds only 71% of the genes
an open-ended pass finds (unbinned/threshold/genes_summary.json). This pass recovers the missing edge genes.

Logic, per input FASTA (one sample's 1-2 kb contigs):
 1. Gene calls with the same pyrodigal as Bakta (3.7.1, in Bakta's env), metagenome mode (its built-in models), mask=True, twice:
      closed=True  -> the genes Bakta calls (its model; used only to know what Bakta already has)
      closed=False -> genes may run off either contig end (partial_begin / partial_end)
 2. Edge genes = open-mode genes that are partial at a contig end, at least MIN_AA amino acids, and NOT overlapping a
    closed-mode gene: not on the same strand and frame at all (that is Bakta's shorter, internal call of the same
    gene), and by no more than 50% of the shorter of the two on any other frame or strand.
 3. Annotation as in Bakta 6.0: DIAMOND 2.2.9 blastp against Bakta's psc.dmnd (UniRef90 seeds), identity >= 50%, query
    coverage >= 80%. Subject coverage is NOT required (Bakta requires 80%): an edge gene is a fragment of its protein,
    so it can cover only part of the subject. Subject coverage is reported. Tiers as in Bakta:
      identity >= 90%  -> PSC: UniRef90 gene, product, EC, COG, KO, GO from bakta.db
      50-90%           -> PSCC: the UniRef50 cluster's product only (no cross-references, as in Bakta)
      no hit           -> hypothetical protein
 4. Outputs in OUTDIR: <name>.edge_genes.tsv (contig, start, stop, strand, partial_5/partial_3 (gene orientation),
    aa_len, tier, uniref, identity, qcov, scov, gene, product, EC, COG, KO, GO), <name>.edge_genes.faa,
    <name>.edge_summary.json (gene counts of both modes, edge genes kept, annotation tiers), and DONE.
Usage (Bakta env python on poplar): python3.11 -I edge_genes.py IN.fna OUTDIR [--threads 8]
"""
import argparse, json, os, sqlite3, subprocess, sys
import pyrodigal

ap = argparse.ArgumentParser(); ap.add_argument("fasta"); ap.add_argument("outdir"); ap.add_argument("--threads", type=int, default=8)
ap.add_argument("--db", default="/scratch/afreiburger/bakta_db_6.0_full"); a = ap.parse_args()
MIN_AA, MAX_OVL = 60, 0.5
name = os.path.basename(a.fasta).rsplit(".", 1)[0]; os.makedirs(a.outdir, exist_ok=True)
P = lambda ext: os.path.join(a.outdir, f"{name}.{ext}")


def fasta(path):
    n = None; s = []
    for l in open(path):
        if l[0] == ">":
            if n is not None: yield n, "".join(s)
            n = l[1:].split()[0]; s = []
        else: s.append(l.strip())
    if n is not None: yield n, "".join(s)


closed = pyrodigal.GeneFinder(meta=True, closed=True, mask=True)
opened = pyrodigal.GeneFinder(meta=True, closed=False, mask=True)
edge, stats = [], {"contigs": 0, "bp": 0, "closed_genes": 0, "open_genes": 0, "open_partial": 0,
                   "edge_short": 0, "edge_same_frame_as_closed": 0, "edge_overlap_gt50": 0}
for cid, seq in fasta(a.fasta):
    stats["contigs"] += 1; stats["bp"] += len(seq)
    cg = closed.find_genes(seq.encode()); og = opened.find_genes(seq.encode())
    stats["closed_genes"] += len(cg); stats["open_genes"] += len(og)
    cl = [(g.begin, g.end, g.strand, (g.begin % 3) if g.strand == 1 else (g.end % 3)) for g in cg]
    for g in og:
        if not (g.partial_begin or g.partial_end): continue
        stats["open_partial"] += 1
        aa = g.translate(translation_table=None).rstrip("*")   # as Bakta in meta mode: the table the gene was called with
        if len(aa) < MIN_AA: stats["edge_short"] += 1; continue
        fr = (g.begin % 3) if g.strand == 1 else (g.end % 3); L = g.end - g.begin + 1; drop = None
        for b, e, st, f in cl:
            ov = min(e, g.end) - max(b, g.begin) + 1
            if ov <= 0: continue
            if st == g.strand and f == fr: drop = "edge_same_frame_as_closed"; break
            if ov > MAX_OVL * min(L, e - b + 1): drop = "edge_overlap_gt50"; break
        if drop: stats[drop] += 1; continue
        # partial_begin/end are in contig coordinates; express as the gene's 5' / 3' end
        p5, p3 = (g.partial_begin, g.partial_end) if g.strand == 1 else (g.partial_end, g.partial_begin)
        edge.append([cid, g.begin, g.end, "+" if g.strand == 1 else "-", int(p5), int(p3), len(aa), aa])
stats["edge_genes"] = len(edge)
with open(P("edge_genes.faa.tmp"), "w") as fo:
    for i, x in enumerate(edge): fo.write(f">E{i}\n{x[7]}\n")
hits = {}
if edge:
    dm = P("diamond.tsv")
    subprocess.run(["diamond", "blastp", "--db", f"{a.db}/psc.dmnd", "--query", P("edge_genes.faa.tmp"), "--out", dm,
                    "--id", "50", "--query-cover", "80", "--max-target-seqs", "1", "--outfmt", "6", "qseqid", "sseqid",
                    "qlen", "slen", "length", "pident", "evalue", "bitscore", "qstart", "qend", "sstart", "send",
                    "--threads", str(a.threads), "--block-size", "3", "--fast", "--tmpdir", a.outdir],
                   check=True, stdout=subprocess.DEVNULL, stderr=open(P("diamond.log"), "w"))
    for l in open(dm):
        q, s, ql, sl, ln, pid, ev, bs, qs, qe, ss, se = l.rstrip("\n").split("\t")
        if q in hits: continue
        hits[q] = (s, float(pid), (int(qe) - int(qs) + 1) / int(ql), (int(se) - int(ss) + 1) / int(sl))
    os.remove(dm)
db = sqlite3.connect(f"file:{a.db}/bakta.db?mode=ro", uri=True)
tiers = {"PSC": 0, "PSCC": 0, "hypothetical": 0}
with open(P("edge_genes.tsv.tmp"), "w") as fo:
    fo.write("gene_id\tcontig\tstart\tstop\tstrand\tpartial_5\tpartial_3\taa_len\ttier\tuniref\tidentity\tqcov\tscov\tgene\tproduct\tEC\tCOG\tKO\tGO\n")
    for i, x in enumerate(edge):
        h = hits.get(f"E{i}"); row = ["hypothetical", "", "", "", "", "", "hypothetical protein", "", "", "", ""]
        if h:
            u, pid, qc, sc = h
            r = db.execute("select uniref50_id, gene, product, ec_ids, cog_id, kegg_orthology_id, go_ids from psc where uniref90_id=?", (u,)).fetchone()
            if r and pid >= 90:
                row = ["PSC", f"UniRef90_{u}", f"{pid:.1f}", f"{qc:.3f}", f"{sc:.3f}", r[1] or "", r[2] or "hypothetical protein",
                       r[3] or "", r[4] or "", r[5] or "", r[6] or ""]
            elif r:
                p50 = db.execute("select product from pscc where uniref50_id=?", (r[0],)).fetchone()
                row = ["PSCC", f"UniRef50_{r[0]}", f"{pid:.1f}", f"{qc:.3f}", f"{sc:.3f}", "", (p50[0] if p50 and p50[0] else "hypothetical protein"), "", "", "", ""]
        tiers[row[0]] += 1
        fo.write("\t".join(map(str, [f"{name}_E{i}"] + x[:7] + row)) + "\n")
stats["tiers"] = tiers
os.rename(P("edge_genes.faa.tmp"), P("edge_genes.faa")); os.rename(P("edge_genes.tsv.tmp"), P("edge_genes.tsv"))
json.dump(stats, open(P("edge_summary.json"), "w"), indent=1); open(os.path.join(a.outdir, "DONE"), "w").write("ok\n")
print(json.dumps(stats))
