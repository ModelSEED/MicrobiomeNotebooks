#!/usr/bin/env python3
"""precheck_ok.txt: runs whose KBase read library (ws 261700, <run>_reads) is interleaved with read_count = 2 x ENA reads
and total_bases = ENA bases. claim_and_submit.py only moves these (others stay with their drivers)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbcommon import *  # noqa: F401,F403
ena = list_rows(); runs = sorted(ena); ok, bad = [], {}
for k in range(0, len(runs), 100):
    part = runs[k:k + 100]
    res = rpc(WS_URL, "Workspace.get_objects2", [{"objects": [{"wsid": READS_WSID, "name": f"{r}_reads"} for r in part],
              "ignoreErrors": 1, "no_data": 0}])[0]["data"]
    for r, d in zip(part, res):
        if not d:
            bad[r] = "no object"; continue
        x = d["data"]
        if x.get("interleaved") == 1 and x.get("read_count") == 2 * ena[r][0] and x.get("total_bases") == ena[r][1]:
            ok.append(r)
        else:
            bad[r] = {"interleaved": x.get("interleaved"), "read_count": x.get("read_count"), "total_bases": x.get("total_bases"), "ena": ena[r]}
open(os.path.join(HERE, "precheck_ok.txt"), "w").write("\n".join(ok) + "\n")
json.dump(bad, open(os.path.join(HERE, "precheck_bad.json"), "w"), indent=1)
print(len(ok), "ok;", len(bad), "mismatched:", list(bad.items())[:5])
