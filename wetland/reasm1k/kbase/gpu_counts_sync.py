#!/usr/bin/env python3
"""gpu_counts_sync.py (FM unit wetland-gpu-counts-sync): gather the GPU read->contig counts of every wetland run in
~/gtdbtk_kbase/reasm/ and turn them into read shares per contig class (2026-12-09, Andrew: all read counts from the GPU;
rule loosened to match minimap2, see gpu_contig_reads.py).

Every 30 min:
  1. poplar runs: rsync <run>.contig_reads.gpu.{tsv,json} from poplar:/scratch1/afreiburger/wetland_reasm1k/gpu_counts/out
     (computed there by gpu_counts_loop.sh, tmux gpu_counts), only through the live ControlMaster (never a fresh login);
  2. FM runs: for each finished run (manifest.json) in /mnt/hot/unasm_wetland_fm/out/runs and
     ~/Documents/unassembled_nt_lca/wetland/out/runs without current counts, run gpu_contig_reads.py here (nice 19, 1 thread);
  3. read shares: reads_by_class_gpu.py for runs that have current counts and <run>.classes.tsv.gz (i.e. collected) and are
     new or recounted since their last share -> wetland/reasm1k/results/reassembly_reads_gpu.json.
Stop: touch ~/gtdbtk_kbase/STOP_GPU_COUNTS_SYNC. Log: ~/gtdbtk_kbase/gpu_counts_sync.log (stdout).
usage: ~/Documents/py_venv/bin/python -I gpu_counts_sync.py [--once]
"""
import glob, json, os, subprocess, sys, time

HOME = os.path.expanduser("~")
RE = f"{HOME}/gtdbtk_kbase/reasm"
HERE = os.path.dirname(os.path.abspath(__file__))
PY = f"{HOME}/Documents/py_venv/bin/python"
RBC = f"{HOME}/Documents/MicrobiomeNotebooks/wetland/unbinned/reassembly/reads_by_class_gpu.py"
POPLAR_OUT = "/scratch1/afreiburger/wetland_reasm1k/gpu_counts/out/"
LOCAL_RUNS = ["/mnt/hot/unasm_wetland_fm/out/runs", f"{HOME}/Documents/unassembled_nt_lca/wetland/out/runs"]
RULE = "loose_c30_i80"
MARK = f"{RE}/.rbc_gpu"
STOP = f"{HOME}/gtdbtk_kbase/STOP_GPU_COUNTS_SYNC"
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
os.makedirs(MARK, exist_ok=True)


def say(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", flush=True)


def ena():
    rows = {}
    for f in glob.glob(f"{HOME}/gtdbtk_kbase/reasm1k_list_*.tsv"):
        for l in open(f):
            p = l.rstrip("\n").split("\t")
            if len(p) >= 3:
                rows[p[0]] = (int(p[1]), int(p[2]))
    return rows


def current(run):
    j = f"{RE}/{run}.contig_reads.gpu.json"
    try:
        return os.path.exists(f"{RE}/{run}.contig_reads.gpu.tsv") and json.load(open(j)).get("rule") == RULE
    except (OSError, ValueError):
        return False


def one_round():
    E = ena()
    if subprocess.run(["ssh", "-O", "check", "poplar"], capture_output=True).returncode == 0:
        r = subprocess.run(["rsync", "-a", "--include=*.contig_reads.gpu.tsv", "--include=*.contig_reads.gpu.json",
                            "--exclude=*", f"poplar:{POPLAR_OUT}", f"{RE}/"], capture_output=True, text=True, timeout=1800)
        if r.returncode:
            say(f"rsync from poplar failed: {r.stderr.strip()[:200]}")
    else:
        say("poplar ControlMaster down: poplar counts not pulled this round")
    for base in LOCAL_RUNS:
        for m in sorted(glob.glob(f"{base}/*/*.manifest.json")):
            run = os.path.basename(os.path.dirname(m))
            if current(run) or run not in E:
                continue
            t0 = time.time()
            r = subprocess.run(["nice", "-n", "19", PY, "-I", f"{HERE}/gpu_contig_reads.py", "--rundir", os.path.dirname(m),
                                "--read-count", str(E[run][0]), "--base-count", str(E[run][1]),
                                "--out", f"{RE}/{run}.contig_reads.gpu"], capture_output=True, text=True, env=ENV)
            say(f"{'counted' if r.returncode == 0 else 'COUNT FAILED'} {run} on FM in {time.time() - t0:.0f} s"
                + ("" if r.returncode == 0 else f": {r.stderr.strip()[-300:]}"))
    todo = []
    for j in sorted(glob.glob(f"{RE}/*.contig_reads.gpu.json")):
        run = os.path.basename(j).split(".")[0]
        mk = f"{MARK}/{run}.done"
        if current(run) and os.path.exists(f"{RE}/{run}.classes.tsv.gz") and \
                (not os.path.exists(mk) or os.path.getmtime(mk) < os.path.getmtime(j)):
            todo.append(run)
    for i in range(0, len(todo), 25):
        batch = todo[i:i + 25]
        r = subprocess.run(["nice", "-n", "19", PY, "-I", RBC] + batch, capture_output=True, text=True, env=ENV)
        if r.returncode == 0:
            for run in batch:
                open(f"{MARK}/{run}.done", "w").close()
            say(f"read shares for {len(batch)} runs ({batch[0]} .. {batch[-1]})")
        else:
            say(f"reads_by_class_gpu FAILED for {batch[0]} .. {batch[-1]}: {r.stderr.strip()[-400:]}")
    have = sum(current(os.path.basename(j).split(".")[0]) for j in glob.glob(f"{RE}/*.contig_reads.gpu.json"))
    say(f"round done: {have} runs with GPU counts, {len(glob.glob(f'{MARK}/*.done'))} with GPU read shares")


while not os.path.exists(STOP):
    try:
        one_round()
    except Exception as x:                       # keep the service alive; the next round retries
        say(f"round error: {x!r}")
    if "--once" in sys.argv:
        break
    for _ in range(180):
        if os.path.exists(STOP):
            break
        time.sleep(10)
say("exit")
