#!/usr/bin/env python3
"""orig_runtimes.json: run -> hours of its original (2 kb) KBase MEGAHIT job in narrative 261700 (longest completed)."""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbcommon import *  # noqa: F401,F403
now = int(time.time() * 1000); jobs = []
for k in range(0, 240, 15):
    jobs += rpc(EE2_URL, "execution_engine2.check_jobs_date_range_for_user", [{"start_time": now - (k + 15) * 86400000,
                "end_time": now - k * 86400000, "limit": 10000}])[0].get("jobs", [])
out = {}
for j in jobs:
    ji = j.get("job_input") or {}
    if ji.get("wsid") != READS_WSID or "megahit" not in ji.get("method", "").lower() or j.get("status") != "completed":
        continue
    run = str((ji.get("params") or [{}])[0].get("output_contigset_name", "")).split("_")[0]
    h = (j["finished"] - j["running"]) / 3.6e6
    out[run] = round(max(out.get(run, 0), h), 2)
json.dump(out, open(os.path.join(HERE, "orig_runtimes.json"), "w"), indent=0, sort_keys=True)
print(len(out), "runs; SRR21679862:", out.get("SRR21679862"), "max", max(out.values()))
