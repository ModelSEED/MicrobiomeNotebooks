#!/usr/bin/env python3
"""Compare local KOfam results (kofam_local.py) with KBDL KOFAMSCAN results, MAG by MAG.
Usage: compare_kofam.py KBDL_DIR LOCAL_DIR [MAG ...]   (default: every MAG in KBDL_DIR that LOCAL_DIR also has)
Per MAG: identical JSON; else identical up to the order within each gene's lists (score ties sort arbitrarily in
KofamScan); else the differing genes are listed. Exit status 0 only if every MAG is identical up to order."""
import json, os, sys
from collections import Counter
kd, ld = sys.argv[1], sys.argv[2]
mags = sys.argv[3:] or sorted(f[:-5] for f in os.listdir(kd) if f.endswith(".json") and os.path.exists(os.path.join(ld, f)))
exact = ordered = bad = 0; genes = ko_k = ko_l = 0
for m in mags:
    k = json.load(open(os.path.join(kd, f"{m}.json"))); l = json.load(open(os.path.join(ld, f"{m}.json")))
    genes += len(k)
    ko_k += sum(len(v.get("KOFAMSCAN", {}).get("KO", [])) for v in k.values())
    ko_l += sum(len(v.get("KOFAMSCAN", {}).get("KO", [])) for v in l.values())
    if k == l: exact += 1; continue
    norm = lambda d: {g: {t: {ns: Counter(x) for ns, x in b.items()} for t, b in v.items()} for g, v in d.items()}
    if list(k) == list(l) and norm(k) == norm(l): ordered += 1; continue
    bad += 1
    diff = [g for g in set(k) | set(l) if norm({g: k.get(g, {})}) != norm({g: l.get(g, {})})]
    print(f"DIFF {m}: {len(diff)} genes differ, gene order same: {list(k) == list(l)}")
    for g in sorted(diff)[:5]: print(f"   {g}\n     kbdl:  {k.get(g)}\n     local: {l.get(g)}")
print(f"{len(mags)} MAGs, {genes} genes: {exact} identical, {ordered} identical up to order within a gene, {bad} differ; "
      f"KO terms kbdl {ko_k}, local {ko_l}")
sys.exit(0 if bad == 0 else 1)
