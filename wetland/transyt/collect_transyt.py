#!/usr/bin/env python3
"""Collect the TRANSYT results of the 1,202 representatives (transyt_sweep.py; KBDLGenomeAnnotation TRANSYT_LOCAL,
finished 2026-11-25) into compact tables.

Input: ~/gtdbtk_kbase/transyt_results/<mag>.json, copied from poplar /scratch/afreiburger/wetland_kbdl_build/
transyt_results/. Each is {gene_id: {"TRANSYT": {TC, MSRXN, TRANSYT_RXN, MSCPD}}}, with an empty dict for genes
without a transport annotation.
Outputs (transyt/results/):
  transyt_genes.tsv.gz  one row per annotated gene: mag, gene, TC, MSRXN, TRANSYT_RXN, MSCPD ("|"-joined)
  transyt_per_mag.tsv   per MAG: genes, annotated genes, distinct ModelSEED transport
                        reactions (MSRXN), distinct TRANSYT reactions, distinct compounds
  summary.json          totals and medians; the 4 representatives without a KBDL genome
Note: the KBDL TRANSYT_LOCAL output carries no TC numbers (the TC field is the word "transporter" for every gene), so
transporter families cannot be read from it; the reactions (MSRXN, TRANSYT_RXN) and compounds are the usable output.
Usage: ~/Documents/py_venv/bin/python -I collect_transyt.py
"""
import csv, glob, gzip, json, os, statistics as st

SRC = os.path.expanduser("~/gtdbtk_kbase/transyt_results")
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "results"); os.makedirs(OUT, exist_ok=True)
reps = [r["mag"] for r in csv.DictReader(open(os.path.join(HERE, "rep_taxids.tsv")), delimiter="\t")]
per, j = [], lambda v: "|".join(v or [])
with gzip.open(os.path.join(OUT, "transyt_genes.tsv.gz"), "wt") as g:
    g.write("mag\tgene\tTC\tMSRXN\tTRANSYT_RXN\tMSCPD\n")
    for f in sorted(glob.glob(f"{SRC}/*.json")):
        mag = os.path.basename(f)[:-5]; d = json.load(open(f))
        ann = 0; ms, ty, cp = set(), set(), set()
        for gene, v in d.items():
            t = (v or {}).get("TRANSYT") or {}
            if not t: continue
            ann += 1
            ms |= set(t.get("MSRXN") or []); ty |= set(t.get("TRANSYT_RXN") or []); cp |= set(t.get("MSCPD") or [])
            g.write(f"{mag}\t{gene}\t{j(t.get('TC'))}\t{j(t.get('MSRXN'))}\t{j(t.get('TRANSYT_RXN'))}\t{j(t.get('MSCPD'))}\n")
        per.append({"mag": mag, "genes": len(d), "annotated_genes": ann,
                    "modelseed_transport_rxns": len(ms), "transyt_rxns": len(ty), "compounds": len(cp)})
with open(os.path.join(OUT, "transyt_per_mag.tsv"), "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(per[0]), delimiter="\t"); w.writeheader(); w.writerows(per)
med = lambda k: st.median(p[k] for p in per)
summ = {"representatives": len(reps), "with_results": len(per), "missing": sorted(set(reps) - {p["mag"] for p in per}),
        "annotated_genes_total": sum(p["annotated_genes"] for p in per),
        "median_per_mag": {k: med(k) for k in ("genes", "annotated_genes", "modelseed_transport_rxns", "transyt_rxns", "compounds")},
        "annotated_share_of_genes_pct": round(sum(p["annotated_genes"] for p in per) / sum(p["genes"] for p in per) * 100, 2)}
json.dump(summ, open(os.path.join(OUT, "summary.json"), "w"), indent=1); print(json.dumps(summ, indent=1))
