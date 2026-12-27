#!/usr/bin/env python3
"""Processor for the wetland 1 kb re-assembly on KBase (FM unit wetland-kbase-reasm1k; 2026-12-03).

Every 10 min, for each run in jobs.json (written by submit.py):
  submitted -> ee2 state. completed: download the Assembly FASTA (md5), check it (MEGAHIT len= headers, all contigs
               >= 1000 bp, some < 2000 bp = the 1 kb floor took effect) -> assembled.
               error/terminated, or running > HANG_H(run): cancel if needed and resubmit once (2 attempts), then failed.
  assembled -> write done/<run>/ (<run>.min1000.fa.gz, .1to2kb.fa, .reads_total = ENA read_count x 2, .kbase.json; DONE
               last) -> done. The FASTA is deleted afterwards.
               Until 2026-12-09 this step also downloaded the KBase reads and mapped them on the CPU (map_reads.sh, minimap2
               -x sr) into .contig_reads.tsv. Andrew, 12-09: "put the whole pipeline through the gpus", so the read->contig
               counts now come from the GPU worker's pass 0 (gpu_contig_reads.py), which pulls the reads itself.
The FM collector (collect_reasm1k.sh, source "kbase") takes done/ from there like the other hosts.
Usage: ~/Documents/py_venv/bin/python -I process.py [--once]"""
import fcntl, gzip, json, os, re, shutil, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbcommon import *  # noqa: F401,F403

B = os.path.expanduser("~/gtdbtk_kbase/reasm1k_kbase")
THREADS = int(os.environ.get("MAP_THREADS", "12")); MAPPERS = int(os.environ.get("MAPPERS", "2"))
os.makedirs(f"{B}/work", exist_ok=True); os.makedirs(f"{B}/done", exist_ok=True)
lock = open(f"{B}/.process.lock", "w")
try:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except OSError:
    sys.exit("another process.py holds the lock")


def ev(msg):
    line = f"[{time.strftime('%F %T %Z')}] {msg}"
    print(line, flush=True)
    open(f"{B}/events.log", "a").write(line + "\n")


def hang_hours(run, ena):
    """Resubmit threshold: 3x the run's original 2 kb KBase run time (min 24 h); 120 h if unknown."""
    p = os.path.join(HERE, "orig_runtimes.json")
    orig = json.load(open(p)) if os.path.exists(p) else {}
    return max(24.0, 3 * orig[run]) if run in orig else 120.0


def resubmit(e, run, why):
    if e.get("attempts", 1) >= 2:
        set_run(run, state="failed", failed_why=why); ev(f"FAILED {run}: {why} (2 attempts on KBase)")
        return
    ref, out = e["read_library_ref"], e["output"]
    wsid = rpc(WS_URL, "Workspace.get_workspace_info", [{"workspace": OUT_WSNAME}])[0][0]
    job = {"method": "MEGAHIT.run_megahit", "app_id": "MEGAHIT/run_megahit", "service_ver": SERVICE_VER, "wsid": wsid,
           "source_ws_objects": [ref],
           "params": [{"workspace_name": OUT_WSNAME, "read_library_ref": ref, "output_contigset_name": out,
                       "min_contig_length": 1000, "megahit_parameter_preset": None, "min_count": None, "k_min": None,
                       "k_max": None, "k_step": None, "k_list": []}]}
    jid = rpc(EE2_URL, "execution_engine2.run_job", [job], tries=1)[0]
    set_run(run, state="submitted", job_id=jid, attempts=e.get("attempts", 1) + 1, jobs=e.get("jobs", []) + [jid],
            submitted=time.strftime("%F %T %Z"))
    ev(f"RESUBMIT {run}: {why} -> job {jid}")


def fetch_assembly(run, e, w):
    obj = rpc(WS_URL, "Workspace.get_objects2", [{"objects": [{"workspace": OUT_WSNAME, "name": e["output"],
               "included": ["/fasta_handle_ref", "/num_contigs", "/dna_size"]}]}])[0]["data"][0]
    hid = obj["data"]["fasta_handle_ref"]
    h = rpc(HS_URL, "AbstractHandle.hids_to_handles", [[hid]])[0][0]
    n, s = shock_download(h["url"], h["id"], f"{w}/asm.fa", h.get("remote_md5"))
    lens, bad = [], 0
    for l in open(f"{w}/asm.fa"):
        if l.startswith(">"):
            m = re.search(r"len=(\d+)", l)
            if not m or "multi=" not in l:
                bad += 1
            else:
                lens.append(int(m.group(1)))
    if bad or not lens or min(lens) < 1000 or not any(x < 2000 for x in lens) or len(lens) != obj["data"].get("num_contigs", len(lens)):
        raise RuntimeError(f"assembly check failed: {bad} headers without len=/multi=, {len(lens)} contigs, "
                           f"min {min(lens) if lens else None}, num_contigs {obj['data'].get('num_contigs')}")
    e.update(assembly_ref=f'{obj["info"][6]}/{obj["info"][0]}/{obj["info"][4]}', contigs=len(lens),
             contigs_1to2kb=sum(x < 2000 for x in lens), asm_download_s=round(s))
    return n


def map_run(run, e, ena):
    w = f"{B}/work/{run}"; d = f"{B}/done/{run}"
    os.makedirs(w, exist_ok=True)
    if not os.path.exists(f"{w}/asm.fa"):
        fetch_assembly(run, e, w)
    elif "contigs" not in e:   # restart with the FASTA already here: recount what fetch_assembly would have recorded
        lens = [int(m.group(1)) for m in (re.search(r"len=(\d+)", l) for l in open(f"{w}/asm.fa") if l.startswith(">")) if m]
        e.update(contigs=len(lens), contigs_1to2kb=sum(x < 2000 for x in lens))
    e["map_s"] = 0                                # no CPU mapping since 2026-12-09 (GPU counts instead)
    shutil.rmtree(d + ".tmp", ignore_errors=True); os.makedirs(d + ".tmp")
    open(f"{d}.tmp/{run}.reads_total", "w").write(f"{2 * ena[run][0]}\n")
    keep = False
    with open(f"{w}/asm.fa") as fi, open(f"{d}.tmp/{run}.1to2kb.fa", "w") as fo, gzip.open(f"{d}.tmp/{run}.min1000.fa.gz", "wt") as fz:
        for l in fi:
            fz.write(l)
            if l.startswith(">"):
                keep = int(re.search(r"len=(\d+)", l).group(1)) < 2000
            if keep:
                fo.write(l)
    json.dump({k: e.get(k) for k in ("jobs", "assembly_ref", "read_library_ref", "contigs", "contigs_1to2kb", "map_s", "reads_download")},
              open(f"{d}.tmp/{run}.kbase.json", "w"), indent=1)
    shutil.rmtree(d, ignore_errors=True); os.replace(d + ".tmp", d); open(f"{d}/DONE", "w").close()
    shutil.rmtree(w, ignore_errors=True)


ena = list_rows()
inflight, ilock = set(), threading.Lock()


def map_job(run, e):
    try:
        t0 = time.time(); map_run(run, e, ena)
        set_run(run, state="done", **{k: e.get(k) for k in ("assembly_ref", "contigs", "contigs_1to2kb", "map_s", "reads_download", "asm_download_s")})
        ev(f"DONE {run}: {e['contigs']} contigs ({e['contigs_1to2kb']} 1-2 kb), reads {e.get('reads_download')}, map {e['map_s']} s, "
           f"total {time.time() - t0:.0f} s")
    except Exception as x:
        n = load_ledger().get(run, {}).get("map_errors", 0) + 1
        set_run(run, map_errors=n, **({"state": "map_failed"} if n >= 3 else {}))
        ev(f"MAP_FAIL {run} (#{n}): {str(x)[:300]}")
    finally:
        with ilock:
            inflight.discard(run)


pool = ThreadPoolExecutor(max_workers=MAPPERS)
last_poll = 0
while True:
    if time.time() - last_poll > 600:
        last_poll = time.time()
        for run, e in load_ledger().items():
            if e.get("state") != "submitted":
                continue
            try:
                s_ = rpc(EE2_URL, "execution_engine2.check_job", [{"job_id": e["job_id"], "exclude_fields": ["job_input", "job_output"]}])[0]
            except RuntimeError as x:
                ev(f"check_job {run}: {x}"); continue
            st = s_.get("status")
            cur = load_ledger().get(run, {})   # steal.py may have claimed (and cancelled) it meanwhile: act only if still ours
            if cur.get("state") != "submitted" or cur.get("job_id") != e["job_id"]:
                continue
            if st == "completed":
                rh = round((s_["finished"] - s_["running"]) / 3.6e6, 1)
                set_run(run, state="assembled", run_h=rh)
                ev(f"ASSEMBLED {run} on KBase in {rh} h (queued {(s_['running'] - s_['created']) / 3.6e6:.1f} h)")
            elif st in ("error", "terminated"):
                resubmit(e, run, f"{st}: {(s_.get('errormsg') or '')[:120]}")
            elif st == "running" and s_.get("running") and (time.time() * 1000 - s_["running"]) / 3.6e6 > hang_hours(run, ena):
                try:
                    rpc(EE2_URL, "execution_engine2.cancel_job", [{"job_id": e["job_id"]}])
                except RuntimeError as x:
                    ev(f"cancel {run}: {x}")
                resubmit(e, run, f"running > {hang_hours(run, ena):.0f} h (hung?)")
    for run, e in sorted(load_ledger().items(), key=lambda kv: -kv[1].get("bases", 0)):
        with ilock:
            if e.get("state") != "assembled" or run in inflight or len(inflight) >= MAPPERS:
                continue
            inflight.add(run)
        pool.submit(map_job, run, dict(e))
    if "--once" in sys.argv:
        pool.shutdown(wait=True); break
    time.sleep(60)
