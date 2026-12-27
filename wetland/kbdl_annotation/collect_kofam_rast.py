#!/usr/bin/env python3
"""Collect the KOFAMSCAN and RAST_API annotations of the 13,115 wetland MAGs with a verified KBDL genome into compact tables
(2026-12-20, Andrew: "start the wetlands tasks"; the brief's "collect KOFAMSCAN (12-12) and RAST (12-04) into the repo").

Input: ~/gtdbtk_kbase/kbdl_annot_results/, copied from poplar /scratch/afreiburger/wetland_kbdl_build/:
  kofam_results/<mag>.json        KBDL KofamScan 1.3.0 (1,403 MAGs; ledger state done)
  kofam_local_results/<mag>.json  local pyhmmer KOfam on FM/TF (11,712; state local_done), + <mag>.prov.json (host, engine);
                                  the same calls as KBDL's (KOFAM_LOCAL.md: 29/30 MAGs byte-identical, the 30th tied-KO order)
  rast_results/<mag>.json         KBDL RAST_API (13,114; bin.011.fasta__SRR9710561 was rejected: KBase Internal Server Error)
  kofam_ledger.sqlite, rast_ledger.sqlite (table t: mag, genome, tax_id, job_id, state, ...)
Each JSON is {gene_id: {"KOFAMSCAN": {"KO": [...], "FUNCTION": [...]}}} or {gene_id: {"RAST": {"role": [...]}}}, with an
empty dict for a gene without a call. KOfam 2025-11-03 profiles.
Outputs (kbdl_annotation/results/):
  kofam_genes.tsv.gz   mag, gene, KO ("|"-joined), source (kbdl | local)
  rast_genes.tsv.gz    mag, gene, role ("|"-joined)
  per_mag.tsv          mag, genes, genes with a KO, distinct KOs, genes with a RAST role, distinct roles, genes with
                       both, kofam source
  kofam_ko_counts.tsv  KO, function, MAGs carrying it, genes
  summary.json         totals, medians, missing MAGs
Usage: ~/Documents/py_venv/bin/python -I collect_kofam_rast.py
"""
import csv, glob, gzip, json, os, sqlite3, statistics as st
from collections import Counter, defaultdict

SRC = os.path.expanduser("~/gtdbtk_kbase/kbdl_annot_results")
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "results"); os.makedirs(OUT, exist_ok=True)
led = lambda n: {m: s for m, s in sqlite3.connect(f"{SRC}/{n}_ledger.sqlite").execute("select mag, state from t")}
kled, rled = led("kofam"), led("rast")
kfiles = {}
for src, d in (("kbdl", "kofam_results"), ("local", "kofam_local_results")):
    for f in glob.glob(f"{SRC}/{d}/*.json"):
        if f.endswith(".prov.json"): continue
        mag = os.path.basename(f)[:-5]
        assert mag not in kfiles, f"{mag} in both KOfam sets"
        kfiles[mag] = (src, f)
rfiles = {os.path.basename(f)[:-5]: f for f in glob.glob(f"{SRC}/rast_results/*.json")}
mags = sorted(set(kled) | set(rled))
j = lambda v: "|".join(v or [])
ko_mags, ko_genes, ko_fn = Counter(), Counter(), {}
per = []
with gzip.open(f"{OUT}/kofam_genes.tsv.gz", "wt") as gk, gzip.open(f"{OUT}/rast_genes.tsv.gz", "wt") as gr:
    gk.write("mag\tgene\tKO\tsource\n"); gr.write("mag\tgene\trole\n")
    for mag in mags:
        kd = json.load(open(kfiles[mag][1])) if mag in kfiles else None
        rd = json.load(open(rfiles[mag])) if mag in rfiles else None
        kos, roles, kg, rg = set(), set(), set(), set()
        for gene, v in (kd or {}).items():
            k = (v or {}).get("KOFAMSCAN") or {}
            if not k.get("KO"): continue
            kg.add(gene); kos |= set(k["KO"])
            for ko, fn in zip(k["KO"], k.get("FUNCTION") or []):
                ko_fn.setdefault(ko, fn); ko_genes[ko] += 1
            gk.write(f"{mag}\t{gene}\t{j(k['KO'])}\t{kfiles[mag][0]}\n")
        for gene, v in (rd or {}).items():
            r = (v or {}).get("RAST") or {}
            if not r.get("role"): continue
            rg.add(gene); roles |= set(r["role"])
            gr.write(f"{mag}\t{gene}\t{j(r['role'])}\n")
        ko_mags.update(kos)
        genes = len(set(kd or {}) | set(rd or {}))
        per.append({"mag": mag, "genes": genes, "genes_with_ko": len(kg), "distinct_kos": len(kos),
                    "genes_with_rast_role": len(rg), "distinct_rast_roles": len(roles), "genes_with_both": len(kg & rg),
                    "kofam_source": kfiles[mag][0] if mag in kfiles else "", "has_rast": int(rd is not None)})
with open(f"{OUT}/per_mag.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(per[0]), delimiter="\t"); w.writeheader(); w.writerows(per)
with open(f"{OUT}/kofam_ko_counts.tsv", "w") as fo:
    fo.write("KO\tfunction\tmags\tgenes\n")
    for ko, n in ko_mags.most_common():
        fo.write(f"{ko}\t{ko_fn.get(ko, '')}\t{n}\t{ko_genes[ko]}\n")
withk = [p for p in per if p["kofam_source"]]; withr = [p for p in per if p["has_rast"]]
med = lambda rows, k: st.median(p[k] for p in rows)
G = sum(p["genes"] for p in per)
summ = {"mags_in_ledgers": len(mags),
        "kofam": {"mags": len(withk), "kbdl": sum(p["kofam_source"] == "kbdl" for p in per),
                  "local": sum(p["kofam_source"] == "local" for p in per),
                  "missing": sorted(m for m in mags if m not in kfiles), "ledger_states": dict(Counter(kled.values())),
                  "genes_with_ko": sum(p["genes_with_ko"] for p in per), "distinct_kos": len(ko_mags),
                  "median_genes_with_ko_per_mag": med(withk, "genes_with_ko"), "median_distinct_kos_per_mag": med(withk, "distinct_kos"),
                  "profiles": "KOfam 2025-11-03"},
        "rast": {"mags": len(withr), "missing": sorted(m for m in mags if m not in rfiles), "ledger_states": dict(Counter(rled.values())),
                 "genes_with_role": sum(p["genes_with_rast_role"] for p in per),
                 "median_genes_with_role_per_mag": med(withr, "genes_with_rast_role")},
        "genes_total": G,
        "share_of_genes_pct": {"ko": round(sum(p["genes_with_ko"] for p in per) / G * 100, 2),
                               "rast_role": round(sum(p["genes_with_rast_role"] for p in per) / G * 100, 2),
                               "both": round(sum(p["genes_with_both"] for p in per) / G * 100, 2)}}
json.dump(summ, open(f"{OUT}/summary.json", "w"), indent=1); print(json.dumps(summ, indent=1))
