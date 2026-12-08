#!/usr/bin/env python3
"""Export each MAG's KBDL Genome proteins for the local KOfam runs on FM and TF (2026-12-08; per Andrew: "queue this work
to Poplar, FM, and TF to accelerate the effort").

Runs ON POPLAR against http://localhost:8791 (read only: GET /objects/{genome}/content). For each MAG it writes
OUT/<mag>.tsv.gz, one line per Genome feature in feature order: "<feature id>\t<protein_translation>" (the protein is
empty for a feature without one). These are exactly the gene_order and gene_to_protein that KBDLGenomeAnnotation builds
(genome_annotation._genes_from_features), so a local result can be laid out identically to a KBDL one.
A file is written to a temporary name and renamed, so an existing file is always complete; existing files are skipped.
Usage: python3 -I export_proteins.py --mags FILE --out DIR < token      (FILE: one MAG name per line)
"""
import argparse, gzip, os, sqlite3, sys, time
import requests

BASE = "http://localhost:8791"
LEDGER = "/scratch/afreiburger/wetland_kbdl_build/ledger.sqlite"   # the build ledger: MAG -> verified Genome object
p = argparse.ArgumentParser(); p.add_argument("--mags", required=True); p.add_argument("--out", required=True)
a = p.parse_args()
TOKEN = sys.stdin.read().strip(); assert len(TOKEN) >= 20
S = requests.Session(); S.headers["Authorization"] = "Bearer " + TOKEN
b = sqlite3.connect(f"file:{LEDGER}?mode=ro", uri=True)
gen = {m: g for m, v, g in b.execute("SELECT mag, verified, genome_object_id FROM members") if v == 1 and g}; b.close()
os.makedirs(a.out, exist_ok=True)
want = [l.strip() for l in open(a.mags) if l.strip()]
n = skip = miss = 0; t0 = time.time()
for i, m in enumerate(want):
    dst = os.path.join(a.out, f"{m}.tsv.gz")
    if os.path.exists(dst): skip += 1; continue
    if m not in gen: miss += 1; print(f"NO-GENOME {m}", flush=True); continue
    for k in range(5):
        try:
            r = S.get(f"{BASE}/objects/{gen[m]}/content", timeout=600)
            if r.status_code == 200: break
            print(f"WARN {m}: HTTP {r.status_code}", flush=True)
        except requests.RequestException as e:
            print(f"WARN {m}: {e!s:.100}", flush=True)
        time.sleep(30 * (k + 1))
    else:
        print(f"FAIL {m}", flush=True); continue
    feats = r.json()["features"]
    tmp = dst + ".part"
    with gzip.open(tmp, "wt", compresslevel=6) as fh:
        for f in feats:
            fh.write(f"{f['id']}\t{f.get('protein_translation') or ''}\n")
    os.rename(tmp, dst); n += 1
    if n % 100 == 0:
        print(f"[{time.strftime('%F %T')}] {n} written, {skip} skipped, {miss} without genome, {i + 1}/{len(want)}; "
              f"{(time.time() - t0) / n:.2f} s each", flush=True)
print(f"[{time.strftime('%F %T')}] DONE {n} written, {skip} already there, {miss} without a verified genome", flush=True)
