#!/usr/bin/env python3
"""Submit KBase MEGAHIT (min_contig_length 1000) for wetland runs (Andrew 2026-12-03: "proceed with the kbase allocation
plan for the wetland jobs"). Same app version and parameters as the 822 originals in narrative 261700 except the 1 kb
floor; outputs <run>_reads.MEGAHIT.min1000.assembly in workspace OUT_WSNAME (kept out of 261700 because scripts there
glob its assemblies). Checks each KBase read library against the ENA list (read_count = 2 x ENA reads, same bases).
Skips runs with an output object or a live job. Dry run unless --apply; ledger jobs.json written after every submit.
Usage: ~/Documents/py_venv/bin/python -I submit.py RUN [RUN ...] [--apply]"""
import sys, time
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from kbcommon import *  # noqa: F401,F403

apply = "--apply" in sys.argv
runs = [a for a in sys.argv[1:] if not a.startswith("--")]
ena = list_rows()
try:
    wsinfo = rpc(WS_URL, "Workspace.get_workspace_info", [{"workspace": OUT_WSNAME}])[0]
except RuntimeError:
    if not apply:
        print(f"[dry run] would create workspace {OUT_WSNAME}"); wsinfo = [None, OUT_WSNAME]
    else:
        wsinfo = rpc(WS_URL, "Workspace.create_workspace", [{"workspace": OUT_WSNAME, "description":
                     "Wetland 1 kb re-assemblies (KBase MEGAHIT, min_contig_length 1000) of the read libraries in narrative 261700"}])[0]
        print("created workspace", wsinfo[0], wsinfo[1])
out_wsid = wsinfo[0]
existing = set()
if out_wsid:
    existing = {i[1] for i in rpc(WS_URL, "Workspace.list_objects", [{"ids": [out_wsid], "type": "KBaseGenomeAnnotations.Assembly"}])[0]}
led = load_ledger()
for run in runs:
    out = f"{run}_reads.MEGAHIT.min1000.assembly"
    led = load_ledger(); e = led.get(run, {})
    if out in existing or e.get("state") in ("submitted", "done"):
        print(f"skip {run}: {'output exists' if out in existing else 'ledger state ' + e.get('state')}"); continue
    info = rpc(WS_URL, "Workspace.get_objects2", [{"objects": [{"wsid": READS_WSID, "name": f"{run}_reads"}],
               "no_data": 0}])[0]["data"][0]
    ref = f'{info["info"][6]}/{info["info"][0]}/{info["info"][4]}'
    rc, tb = info["data"].get("read_count"), info["data"].get("total_bases")
    if run not in ena or rc != 2 * ena[run][0] or tb != ena[run][1] or info["data"].get("interleaved") != 1:
        print(f"SKIP {run}: KBase reads {rc}/{tb} (interleaved {info['data'].get('interleaved')}) vs ENA {ena.get(run)}"); continue
    job = {"method": "MEGAHIT.run_megahit", "app_id": "MEGAHIT/run_megahit", "service_ver": SERVICE_VER, "wsid": out_wsid,
           "source_ws_objects": [ref],
           "params": [{"workspace_name": OUT_WSNAME, "read_library_ref": ref, "output_contigset_name": out,
                       "min_contig_length": 1000, "megahit_parameter_preset": None, "min_count": None, "k_min": None,
                       "k_max": None, "k_step": None, "k_list": []}]}
    if not apply:
        print(f"[dry run] {run}: {ref} reads {rc} bases {tb/1e9:.1f} Gbp -> {OUT_WSNAME}/{out}"); continue
    jid = rpc(EE2_URL, "execution_engine2.run_job", [job], tries=1)[0]
    set_run(run, state="submitted", job_id=jid, read_library_ref=ref, output=out, attempts=e.get("attempts", 0) + 1,
            jobs=e.get("jobs", []) + [jid], submitted=time.strftime("%F %T %Z"), bases=tb)
    print(f"+ {run}: job {jid}")
