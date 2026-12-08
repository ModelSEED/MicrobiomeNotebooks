#!/usr/bin/env python3
"""Feed the local KOfam workers (kofam_local.py) on FM and TF from the poplar KOFAMSCAN ledger (2026-12-08; per Andrew:
"queue this work to Poplar, FM, and TF to accelerate the effort"). Runs ON FM, detached; every 15 min:
  1. pull TF's results into FM's results dir; push all local results to poplar kofam_local_results/; mark them
     'local_done' in the ledger (kofam_local_ledger.py mark-done);
  2. per host, if fewer than TARGET[host] queued MAGs are unfinished, claim whole species clusters on poplar
     (kofam_local_ledger.py claim), export their proteins there (export_proteins.py), copy them to the host and append
     them to the host's queue;
  3. when poplar has nothing left to claim, close the queues (QUEUE.closed) so the workers exit once done.
The poplar side uses FM's ssh ControlMaster; if it is down, this waits and retries (the workers keep their backlog).
Stop: touch STOP_DISPATCH in the FM work dir.
"""
import os, subprocess, sys, time

L = "/mnt/hot/wetland_kofam_local"                                  # FM work dir
T = "/home/andrew/tf_runs/wetland_kofam"                            # TF work dir
W = "/scratch/afreiburger/wetland_kbdl_build"                       # poplar
CODE = "/scratch/afreiburger/wetland_kbdl_build_code/kbdl_annotation"
TARGET = {"FM": 800, "TF": 500}; CHUNK = 400
def log(m): print(f"[{time.strftime('%F %T')}] {m}", flush=True)
def sh(cmd, timeout=3600):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=timeout)
    if r.returncode: raise RuntimeError(f"{cmd[:120]} -> {r.returncode}: {r.stderr.strip()[-300:]}")
    return r.stdout
def poplar(cmd, timeout=3600): return sh(f"ssh -o BatchMode=yes poplar {subprocess.list2cmdline([cmd])}", timeout)
def queue(host): return os.path.join(L, f"queue_{host}.tsv")
def unfinished(host):
    if not os.path.exists(queue(host)): return 0
    return sum(1 for l in open(queue(host)) if l.strip()
               and not os.path.exists(os.path.join(L, "results", l.split("\t")[0].strip() + ".json")))

closed = False
while not os.path.exists(os.path.join(L, "STOP_DISPATCH")):
    try:
        sh(f"rsync -a TF:{T}/results/ {L}/results/", 1800)
        sh(f"rsync -a {L}/results/ poplar:{W}/kofam_local_results/", 3600)
        n = poplar(f"cd {CODE} && python3 -I kofam_local_ledger.py mark-done").strip()
        if n != "0": log(f"marked {n} MAGs local_done")
        for host in ("FM", "TF"):
            u = unfinished(host)
            if closed or u >= TARGET[host]: continue
            got = poplar(f"cd {CODE} && python3 -I kofam_local_ledger.py claim --host {host} --n {CHUNK} "
                         f"--clusters {W}/kofam_local/clusters.tsv")
            lines = [l for l in got.splitlines() if l.strip()]
            if not lines:
                log("nothing left to claim; closing the queues")
                for h in ("FM", "TF"): open(queue(h) + ".closed", "w").close()
                sh(f"ssh -o BatchMode=yes TF 'touch {T}/queue_TF.tsv.closed'"); closed = True; break
            lst = f"{W}/kofam_local/claim_{host}_{time.strftime('%Y%m%d_%H%M%S')}.txt"
            p = subprocess.run(["ssh", "-o", "BatchMode=yes", "poplar", f"cat > {lst}"], input="\n".join(l.split("\t")[0] for l in lines) + "\n",
                               text=True, capture_output=True, timeout=120)
            if p.returncode: raise RuntimeError(f"writing {lst}: {p.stderr[-200:]}")
            out = poplar(f"cd {CODE} && nice -n 10 python3 -I export_proteins.py --mags {lst} --out {W}/kofam_local/proteins "
                         f"< ~/.kbase/token", 4 * 3600)
            log(f"claimed {len(lines)} MAGs for {host} (backlog was {u}); export: {out.strip().splitlines()[-1][:150]}")
            names = "\n".join(l.split("\t")[0] + ".tsv.gz" for l in lines) + "\n"
            flist = os.path.join(L, "logs", os.path.basename(lst))
            open(flist, "w").write(names)
            sh(f"rsync -a --files-from={flist} poplar:{W}/kofam_local/proteins/ {L}/proteins/", 3600)
            if host == "TF":
                sh(f"rsync -a --files-from={flist} {L}/proteins/ TF:{T}/proteins/", 3600)
                p = subprocess.run(["ssh", "-o", "BatchMode=yes", "TF", f"cat >> {T}/queue_TF.tsv"], input="\n".join(lines) + "\n",
                                   text=True, capture_output=True, timeout=120)
                if p.returncode: raise RuntimeError(f"TF queue append: {p.stderr[-200:]}")
            with open(queue(host), "a") as fh: fh.write("\n".join(lines) + "\n")   # FM keeps a copy of TF's queue too
    except Exception as e:
        log(f"WARN {e!s:.400}")
    if closed and unfinished("FM") == 0 and unfinished("TF") == 0:
        log("all local work done and synced"); break
    time.sleep(900)
log("dispatcher exiting")
