#!/usr/bin/env python3
"""gpu_ready.py: hand the wetland runs re-assembled via KBase (and those taken back by steal.py) to the unassembled-read
GPU campaign on poplar as soon as each is collected (FM unit wetland-kb-gpu-ready; 2026-12-03, Andrew: "also feed the
gpu campaign new reads as they become available from the KBase jobs").

Every 10 min, for each run in jobs.json with state done (KBase assembly, mapped on FM) or done_local (steal.py) whose
1 kb assembly the collector has verified (~/gtdbtk_kbase/reasm/<run>.collected, >= 99% of the >= 2 kb bp reproduced):
  - the assembly on poplar: runs assembled on poplar already have /scratch1/afreiburger/wetland_reasm1k/done/<run>/
    <run>.min1000.fa.gz; the others are copied (rsync through the ControlMaster) from ~/gtdbtk_kbase/reasm/ to
    /scratch1/afreiburger/unasm_wetland/asm/<run>.min1000.fa.gz;
  - then one line is appended to poplar's /scratch1/afreiburger/unasm_wetland/meta/kbase_ready.tsv in the feeder's list
    format (run, read_count, base_count, fastq_ftp, fastq_bytes, fastq_md5 = the ENA row, then the assembly path in
    column 7).
poplar's tmux unasm_kbfeed_kb re-runs kb_handoff_feeder.py (prfba-8e's feeder, unchanged) on that list every 30 min; the
feeder takes the reads from KBase ws 261700 and skips runs already queued, staged or finished.
Published runs are listed in ~/gtdbtk_kbase/reasm1k_kbsteal/gpu_published.txt.
Usage: ~/Documents/py_venv/bin/python -I gpu_ready.py [--once]"""
import json, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbcommon import load_ledger  # noqa: E402

REASM = os.path.expanduser("~/gtdbtk_kbase/reasm")
PUB = os.path.expanduser("~/gtdbtk_kbase/reasm1k_kbsteal/gpu_published.txt")
LIST = "/scratch1/afreiburger/unasm_wetland/meta/kbase_ready.tsv"
ASM = "/scratch1/afreiburger/unasm_wetland/asm"
POPLAR_DONE = "/scratch1/afreiburger/wetland_reasm1k/done"
# FM's own GPU (2026-12-09, Andrew: "run the wetland gpu on FM ... there are almost 200gb free on FM"): while FM_GPU_ON
# exists, runs assembled off poplar (FM, TF, KBase) go to FM's list instead of poplar's, up to FM_MAXPEND not yet
# finished on FM; poplar-assembled runs (reads already on poplar) and any overflow still go to poplar. Each run is
# listed in PUB either way, so it goes to exactly one GPU site. FM's feeder (unit wetland-fm-gpu-feed, prFBA's
# kb_handoff_feeder.py) reads FM_LIST; FM's worker is unit unasm-wetland-fm.
FMG = "/mnt/hot/unasm_wetland_fm"
FM_GPU_ON = f"{FMG}/FM_GPU_ON"
FM_LIST = f"{FMG}/fm_gpu_list.tsv"
FM_MAXPEND = 40


def fm_pending():
    if not os.path.exists(FM_LIST):
        return 0
    runs = [l.split("\t")[0] for l in open(FM_LIST) if l.strip()]
    return sum(1 for r in runs if not os.path.exists(f"{FMG}/out/runs/{r}/{r}.manifest.json")
               and not os.path.exists(f"{FMG}/out/runs/{r}/FAILED"))


def ev(m):
    print(f"[{time.strftime('%F %T %Z')}] {m}", flush=True)


def rows():
    out = {}
    for f in os.listdir(os.path.expanduser("~/gtdbtk_kbase")):
        if f.startswith("reasm1k_list_") and f.endswith(".tsv"):
            for l in open(os.path.expanduser(f"~/gtdbtk_kbase/{f}")):
                p = l.rstrip("\n").split("\t")
                if len(p) >= 6:
                    out[p[0]] = p[:6]
    return out


def up():
    return subprocess.run(["ssh", "-O", "check", "poplar"], capture_output=True).returncode == 0


ROWS = rows()
while True:
    pub = set(open(PUB).read().split()) if os.path.exists(PUB) else set()
    L = load_ledger()
    ready = [r for r, e in L.items() if e.get("state") in ("done", "done_local") and r not in pub
             and os.path.exists(f"{REASM}/{r}.collected") and r in ROWS]
    if ready and os.path.exists(FM_GPU_ON):
        room = FM_MAXPEND - fm_pending()
        to_fm = [r for r in ready if L[r].get("done_host") != "poplar" and os.path.exists(f"{REASM}/{r}.min1000.fa.gz")][:max(room, 0)]
        if to_fm:
            open(FM_LIST, "a").write("".join("\t".join(ROWS[r] + [f"{REASM}/{r}.min1000.fa.gz"]) + "\n" for r in to_fm))
            open(PUB, "a").write("".join(f"{r}\n" for r in to_fm))
            ev(f"routed {len(to_fm)} run(s) to FM's GPU: {' '.join(to_fm)}")
            ready = [r for r in ready if r not in to_fm]
    if ready and up():
        lines, done = [], []
        for r in ready:
            e = L[r]
            if e.get("done_host") == "poplar":
                asm = f"{POPLAR_DONE}/{r}/{r}.min1000.fa.gz"
                ok = subprocess.run(["ssh", "-o", "BatchMode=yes", "poplar", f"test -s {asm}"]).returncode == 0
            else:
                src = f"{REASM}/{r}.min1000.fa.gz"
                asm = f"{ASM}/{r}.min1000.fa.gz"
                ok = os.path.exists(src) and subprocess.run(
                    ["nice", "-n", "10", "rsync", "-a", "-e", "ssh -o BatchMode=yes", src, f"poplar:{asm}"],
                    capture_output=True, timeout=3600).returncode == 0
            if ok:
                lines.append("\t".join(ROWS[r] + [asm]) + "\n"); done.append(r)
            else:
                ev(f"{r}: assembly not on poplar yet; retry next round")
        if lines:
            p = subprocess.run(["ssh", "-o", "BatchMode=yes", "poplar", f"cat >> {LIST}"], input="".join(lines), text=True)
            if p.returncode == 0:
                open(PUB, "a").write("".join(f"{r}\n" for r in done))
                ev(f"published {len(done)} run(s) for the GPU campaign: {' '.join(done)}")
    if "--once" in sys.argv:
        break
    time.sleep(600)
