"""Assembly stats of the 3 rejected MEGAHIT versions per below-floor sample (total, contigs, N50, >= 1 / 2.5 kb, GC,
MEGAHIT k-mer coverage from the headers)."""
import json, os, re, statistics
HERE = os.path.dirname(os.path.abspath(__file__))
rows = []
for s in ("NASQAN2011_239", "NASQAN2016_060"):
    for v in (1, 2, 3):
        seqs, cov = [], []
        name = None
        for line in open(os.path.join(HERE, f"{s}.v{v}.fa")):
            if line.startswith(">"):
                m = re.search(r"multi=([\d.]+)", line)
                cov.append(float(m.group(1)) if m else None)
                seqs.append([])
            else:
                seqs[-1].append(line.strip())
        seqs = ["".join(x) for x in seqs]
        L = sorted((len(x) for x in seqs), reverse=True)
        tot, acc, n50 = sum(L), 0, 0
        for l in L:
            acc += l
            if acc >= tot / 2:
                n50 = l
                break
        gc = sum(x.upper().count("G") + x.upper().count("C") for x in seqs) / tot
        big = [(len(x), c) for x, c in zip(seqs, cov) if len(x) >= 2500]
        rows.append({"sample": s, "ref": f"{'276048/676' if s.endswith('239') else '276048/1539'}/{v}", "total_bp": tot,
                     "contigs": len(L), "n50": n50, "max_contig": L[0], "contigs_ge_1kb": sum(l >= 1000 for l in L),
                     "contigs_ge_2.5kb": len(big), "bp_ge_2.5kb": sum(l for l, _ in big), "gc": round(gc, 4),
                     "median_kmer_cov": statistics.median(c for c in cov if c is not None) if any(cov) else None,
                     "median_kmer_cov_ge_2.5kb": statistics.median(c for _, c in big if c is not None) if big else None})
json.dump(rows, open(os.path.join(HERE, "asm_stats.json"), "w"), indent=1)
keys = list(rows[0])
print("\t".join(keys))
for r in rows:
    print("\t".join(str(r[k]) for k in keys))
