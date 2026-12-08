#!/usr/bin/env python3
"""Claims in the KOFAMSCAN sweep ledger for the local (FM/TF) KOfam runs. Runs ON POPLAR; called by kofam_dispatch.py.

The KBDL sweep (kbdl_annotation_sweep.py) submits only rows in state 'pending', in MAG-name order. A local claim moves
rows to state 'local' (note "local:<host> <time>"); the sweep ignores that state and its DONE test still passes. When a
local result is in kofam_local_results/, the row becomes 'local_done'. Rows the sweep is about to submit (the first
--frontier pending rows by name) are never claimed, so the two never take the same MAG.

  claim --host H --n N --clusters FILE [--frontier 50]
      Claim whole species clusters (largest first) until at least N MAGs; also KBDL 'failed' rows. Prints
      "<mag>\t<cluster>" per claimed MAG. FILE: "<mag>\t<species cluster>" for every MAG.
  mark-done      'local' rows with a result in kofam_local_results/ -> 'local_done'. Prints the count.
  status         counts by state, and local claims/results by host.
"""
import argparse, collections, os, sqlite3, sys, time

W = "/scratch/afreiburger/wetland_kbdl_build"
DB = os.path.join(W, "kofam_ledger.sqlite"); RES = os.path.join(W, "kofam_local_results")
p = argparse.ArgumentParser(); sp = p.add_subparsers(dest="cmd", required=True)
c = sp.add_parser("claim"); c.add_argument("--host", required=True); c.add_argument("--n", type=int, required=True)
c.add_argument("--clusters", required=True); c.add_argument("--frontier", type=int, default=50)
sp.add_parser("mark-done"); sp.add_parser("status")
a = p.parse_args()
db = sqlite3.connect(DB, timeout=120)

if a.cmd == "claim":
    cl = {}
    for line in open(a.clusters):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2: cl[f[0]] = f[1] or f[0]
    db.execute("BEGIN IMMEDIATE")
    pend = [m for (m,) in db.execute("SELECT mag FROM t WHERE state='pending' ORDER BY mag")]
    frontier = set(pend[:a.frontier])
    avail = [m for m in pend if m not in frontier] + [m for (m,) in db.execute("SELECT mag FROM t WHERE state='failed'")]
    by = collections.defaultdict(list)
    for m in avail: by[cl.get(m, m)].append(m)
    # order clusters by total size in the census (largest first = most shared proteins), then name
    size = collections.Counter(cl.values())
    out = []
    for k in sorted(by, key=lambda k: (-size.get(k, 1), k)):
        if len(out) >= a.n: break
        out += [(m, k) for m in sorted(by[k])]
    note = f"local:{a.host} {time.strftime('%F %T')}"
    db.executemany("UPDATE t SET state='local', note=? WHERE mag=? AND state IN ('pending','failed')", [(note, m) for m, _ in out])
    db.commit()
    for m, k in out: print(f"{m}\t{k}")
elif a.cmd == "mark-done":
    have = {f[:-5] for f in os.listdir(RES) if f.endswith(".json") and not f.endswith(".prov.json")} if os.path.isdir(RES) else set()
    rows = [m for (m,) in db.execute("SELECT mag FROM t WHERE state='local'") if m in have]
    db.executemany("UPDATE t SET state='local_done' WHERE mag=? AND state='local'", [(m,) for m in rows]); db.commit()
    print(len(rows))
else:
    print(dict(db.execute("SELECT state, count(*) FROM t GROUP BY state").fetchall()))
    print(dict(db.execute("SELECT substr(note, 1, instr(note, ' ') - 1) || ' ' || state, count(*) FROM t "
                          "WHERE state LIKE 'local%' GROUP BY 1").fetchall()))
