#!/usr/bin/env python3
"""Safety net for submitting everything before the pilot finished (Andrew 2026-12-03: "fully utilize kbase to get the
wetland assemblies running"): wait for the pilot SRR21679862 to be collected; if it reproduces < 99% of the original
>= 2 kb bp, or fails on KBase/in mapping, cancel every other job still queued or running in jobs.json (state ->
cancelled_pilot) and say so in events.log. Usage: ~/Documents/py_venv/bin/python -I pilot_watch.py (unit wetland-kbase-pilot-watch)"""
import os, re, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbcommon import *  # noqa: F401,F403
PILOT, LOG = "SRR21679862", os.path.expanduser("~/gtdbtk_kbase/reasm1k_collect.log")
EV = os.path.expanduser("~/gtdbtk_kbase/reasm1k_kbase/events.log")


def ev(m):
    line = f"[{time.strftime('%F %T %Z')}] {m}"; print(line, flush=True); open(EV, "a").write(line + "\n")


while True:
    m = re.findall(rf"collected {PILOT} from kbase \(>= 2 kb reproduced: ([\d.]+)%\)", open(LOG).read())
    st = load_ledger().get(PILOT, {}).get("state")
    if m or st in ("failed", "map_failed"):
        break
    time.sleep(300)
rep = float(m[-1]) if m else None
if rep is not None and rep >= 99:
    ev(f"PILOT PASSED: {PILOT} reproduces {rep}% of the original >= 2 kb bp; KBase route confirmed"); sys.exit(0)
ev(f"PILOT FAILED ({'reproduction ' + str(rep) + '%' if rep is not None else 'state ' + str(st)}): cancelling all other KBase jobs")
n = 0
for run, e in load_ledger().items():
    if run != PILOT and e.get("state") == "submitted":
        try:
            rpc(EE2_URL, "execution_engine2.cancel_job", [{"job_id": e["job_id"]}])
        except RuntimeError as x:
            ev(f"cancel {run}: {x}")
        set_run(run, state="cancelled_pilot"); n += 1
ev(f"cancelled {n} jobs; their runs keep 'moved to KBase' markers on poplar/TF/FM: review before handing them back")
