#!/usr/bin/env python3
"""steal.py: hosts take queued wetland 1 kb runs back from the KBase queue as their CPU frees up (FM unit
wetland-kbase-steal; 2026-12-03, Andrew: "have poplar keep pulling jobs from the KBase queue as it finishes wetlands
assemblies so that all of the jobs are finished faster" and "same for TF/FM, as CPU compute becomes available with other
jobs ending").

KBase runs our jobs in submission order (largest first) and only 10 at a time, so the finish is throughput-bound: every
hour of MEGAHIT done elsewhere takes about 0.1 h off the KBase finish. Runs are taken from the queue's tail (smallest
first), only while their ee2 job is still "queued".

Every 2 min:
  1. Reconcile every run this script holds (jobs.json state "local", host fm|tf|poplar, phase staging|running):
     done -> "done_local"; failed -> one more try on the host, then back to KBase (a new job; the KBase attempt count
     is not used up; no_steal records the host).
  2. For each host with room, take the smallest queued run: claim it in jobs.json (compare-and-swap: still "submitted"
     with the same job_id; process.py re-checks this before it acts on a job), stage its reads, and only then cancel
     the KBase job (still "queued" -> cancel; otherwise the claim is reverted and KBase keeps it).
     - fm: KBase interleaved reads (md5) -> local_asm.sh (MEGAHIT --12, 1 kb floor, map_reads.sh) in a transient user
       unit wetland-kbsteal-<run>; output goes straight to reasm1k_kbase/done (collector source "kbase").
     - tf: the same reads, downloaded on FM and rsynced to TF (the token never leaves FM); TF's done/<run> is pulled
       back into reasm1k_kbase/done.
     - poplar: rows (run, read_count, shock url, node, md5) appended to wetland_reasm1k_kbsteal/queue.tsv;
       kbsteal_driver.sh (tmux wetland_kbsteal, shared CPU-slot pool) downloads the KBase reads with poplar's own
       ~/.kbase/token (ENA refuses poplar since 12-03 evening) and runs local_asm.sh; the KBase job is cancelled once
       the reads are complete (READS_OK). It only reports when Bakta/DIAMOND is gone (cpu_slots is raised by hand).
  Every 2 h, runs a host driver gave up on (2 failed attempts, held by nobody) go to the KBase queue via
  claim_and_submit.py (after a dry pass in which every host answered).
  Prefetch (12-04, Andrew: "start staggering the download of the next job approximately 45mins before the current job
  completes"): when a host has no room now, megahit_progress.py estimates from each running MEGAHIT log when it ends;
  once one is within lead_s() (45 min; on TF longer for large runs, whose copy is slower), the next run is claimed and
  its reads staged ("staged": KBase job cancelled, no unit yet). A staged run starts in the first round with room
  (load1 instead of load5, which lags); at most one staged or staging run per host. A staged run that has not started
  within 4 h, failed to launch 3 times, or whose host is gated off goes back to KBase (give_back).
  Drain: the file DRAIN_<host> in reasm1k_kbsteal stops new runs on that host (a staged one goes back to KBase);
  running runs finish (12-07: FM PSU swap, drain from 6 AM CST by a timer).
  Gate: a host stops taking runs if 2 of its last 10 reproduce < 99% (or any < 95%); changes are logged as GATE.
  Room: fm/tf start a run only when the host's MEGAHIT + minimap2 count is under its approved slots, load5 + threads
  <= cores + slack, and MemAvailable is above the floor; at most one start per host per 20 min. poplar adds a run when
  its runs ready for a CPU slot (reads complete, not assembling; runs stuck on ENA do not count) are fewer than
  cpu_slots + 1. Each host is
  held to 1 run until its first one passes the collector's >= 99% reproduction check, and stops if one fails it.
Usage: ~/Documents/py_venv/bin/python -I steal.py [--once] [--dry]"""
import fcntl, glob, json, os, re, shlex, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbcommon import *  # noqa: F401,F403
import megahit_progress as mp

DRY = "--dry" in sys.argv
KB = os.path.expanduser("~/gtdbtk_kbase/reasm1k_kbase")          # done/ = collector source "kbase"
SB = os.path.expanduser("~/gtdbtk_kbase/reasm1k_kbsteal")        # FM work + staging
COLLECT_LOG = os.path.expanduser("~/gtdbtk_kbase/reasm1k_collect.log")
for d in (f"{SB}/work", f"{SB}/stage", f"{KB}/done"):
    os.makedirs(d, exist_ok=True)
lock = open(f"{SB}/.steal.lock", "w")
try:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except OSError:
    sys.exit("another steal.py holds the lock")

HOSTS = {
    "fm": dict(cores=64, slots=5, slack=4, threads=16, mem=70_000_000_000, memmax="100G", min_avail_gb=60, max_mine=4,
               # 12-13: the work folder is on FM's root disk; a run that fills it kills other projects' jobs (12:28 PM CST, prFBA step 8)
               min_disk_gb=25,
               # 12-06 (Andrew: "keep jobs full before the early monday morning wind down"): 4 runs once load allows
               max_bases=None, base=SB,
               MH="/home/freiburger/Documents/metag_env/megahit/MEGAHIT-1.2.9-Linux-x86_64-static/bin/megahit",
               MM2="/home/freiburger/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2",
               code=HERE, done=f"{KB}/done"),
    # 2026-12-21 (Andrew, ~/.claude/CLAUDE.md "TF: use at most 90% of its CPU threads"; TF is also his desktop): a TF start needs
    # load + threads <= 90% of TF's `nproc --all`, read on TF each round (28 of 32 with the 7950X, 21 of 24 with the 9900X).
    # cpu_frac replaces cores + slack for TF; cores/slack stay only as the fallback if nproc can't be read.
    "tf": dict(cores=21, slots=3, slack=0, threads=8, cpu_frac=0.9, mem=16_000_000_000, memmax="24G", min_avail_gb=24, min_swap_gb=4, min_disk_gb=25,
               max_mine=3, max_bases=20e9, every_s=600,   # 12-04 (Andrew: "TF's cpu usage is too low"): 3 x 8 threads
               base="/home/andrew/tf_runs/wetland_kbsteal",
               MH="/home/andrew/tf_runs/wetland_reasm/megahit/bin/megahit",
               MM2="/home/andrew/tf_runs/wetland_reasm1k/minimap2",
               code="/home/andrew/tf_runs/wetland_kbsteal/code", done="/home/andrew/tf_runs/wetland_kbsteal/done"),
    # 12-11 (Andrew: "increase the megahit jobs on poplar now that the machine is undersubscribed"): 6 -> 10, then ~10:40 AM
    # ("increase poplar's jobs to 12 instead of 4, it's undersubscribed this weekend") -> 14: 12 CPU slots (weekend autoslots
    # MAX) + 1 downloading ahead + 1 queued. The driver's in-flight limit is $PB/jobs_max (13; back to 9 after the weekend).
    # poplar_round caps our poplar runs at min(max_mine, cpu_slots + 2), so this follows the slots back down on Monday.
    # 11:05 AM ("keep increase assembling jobs on poplar until we reach at least 160 threads on poplar"): 14 -> 22, for the
    # weekend autoscaler's floor mode (up to 20 slots); jobs_max 21.
    "poplar": dict(max_mine=22, lookahead_extra=1, base="/scratch1/afreiburger/wetland_reasm1k_kbsteal"),
}
POPLAR_DRIVERS = [("/scratch1/afreiburger/wetland_reasm1k", "reasm1k_list_poplar.tsv"),
                  ("/scratch1/afreiburger/wetland_reasm1k_big", "lists/big_and_rescue.tsv"),
                  ("/scratch1/afreiburger/wetland_reasm1k_rescue", "lists/rescue_tf_20261203.tsv"),
                  ("/scratch1/afreiburger/wetland_reasm1k_kbsteal", "queue.tsv")]
PB = HOSTS["poplar"]["base"]
POPLAR_ENV = ("B=%s TMPROOT=%s/tmp JOBS=21 THREADS=24 MEM=200000000000 SLOT_DIR=/dev/shm/afreiburger_reasm1k_slots "
              "SLOT_FILE=/scratch1/afreiburger/wetland_reasm1k/cpu_slots BAKTA_IN=/scratch1/afreiburger/wetland_bakta_asm/inputs "
              "MH=/scratch/afreiburger/grow_hybrid/env/megahit/MEGAHIT-1.2.9-Linux-x86_64-static/bin/megahit "
              "MM2=/scratch1/afreiburger/wetland_reasm1k/minimap2") % (PB, PB)
PREFETCH_LEAD_S = 45 * 60   # Andrew 12-04: "start staggering the download of the next job approximately 45mins before
                            # the current job completes to prevent lulls in the compute" (estimate: megahit_progress.py)
STAGED_MAX_S = 4 * 3600     # a staged run that cannot start within 4 h (or whose host is gated off) goes back to KBase
last_start = {}
draining = set()
STAGERS = ThreadPoolExecutor(max_workers=2)   # reads are staged in the background: TF's link moves ~3-14 MB/s
staging_now = {}                              # run -> (host, future)


def ev(msg):
    line = f"[{time.strftime('%F %T %Z')}] {msg}"
    print(line, flush=True)
    open(f"{SB}/events.log", "a").write(line + "\n")


def sh(host, cmd, timeout=600, inp=None):
    """Run bash on a host; returns (rc, stdout). rc 255 = host unreachable."""
    if host == "fm":
        argv = ["bash", "-c", cmd]
    else:
        if host == "poplar" and subprocess.run(["ssh", "-O", "check", "poplar"], capture_output=True).returncode != 0:
            return 255, ""
        argv = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=30", "TF" if host == "tf" else "poplar", "bash", "-s"]
        inp, cmd = cmd, None
    try:
        p = subprocess.run(argv, input=inp, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return 254, ""
    return p.returncode, p.stdout


def ena_rows():
    rows = {}
    for f in glob.glob(os.path.expanduser("~/gtdbtk_kbase/reasm1k_list_*.tsv")):
        for l in open(f):
            p = l.rstrip("\n").split("\t")
            if len(p) >= 6:
                rows[p[0]] = p[:6]
    return rows


ROWS = ena_rows()
ENA = {r: (int(p[1]), int(p[2])) for r, p in ROWS.items()}


def ena_bad():
    """Runs with an ENA download failure recorded on any host (poplar gets only the others)."""
    bad = set()
    cmds = {"fm": "grep -l 'attempt download' ~/gtdbtk_kbase/reasm1k_work/work/*/FAILED* 2>/dev/null",
            "tf": "grep -l 'attempt download' ~/tf_runs/wetland_reasm1k/work/*/FAILED* 2>/dev/null",
            "poplar": "grep -l 'attempt download' /scratch1/afreiburger/wetland_reasm1k*/work/*/FAILED* 2>/dev/null"}
    for h, c in cmds.items():
        rc, out = sh(h, c, timeout=120)
        if rc == 255:
            return None
        bad |= set(re.findall(r"/work/([^/]+)/FAILED", out))
    return bad | {"SRR21679862", "SRR5823773", "SRR7151614", "SRR9617297", "SRR23247709", "SRR11595477"}  # ENA 301s


def collected():
    """run -> (source, reproduced %) from the collector's log."""
    out = {}
    if os.path.exists(COLLECT_LOG):
        for m in re.finditer(r"collected (\S+) from (\S+) \(>= 2 kb reproduced: ([\d.]+)%\)", open(COLLECT_LOG).read()):
            out[m.group(1)] = (m.group(2), float(m.group(3)))
    return out


last_gate = {}


def gate(host, L, col):
    """'open' (scale up), 'one' (1 run until the first passes), 'blocked' (the host's runs fail the collector's check
    systematically: 2 of its last 10 below 99% of the >= 2 kb bp reproduced, or any below 95%). One run at 98-99% alone
    does not block: MEGAHIT is not bit-identical across machines, and the hosts' own drivers have 5 of 242 below 99%
    (12-05: SRR11847362 at 98.79% on FM, all 5145 contigs present, had blocked FM from 4:51 PM CST)."""
    mine = sorted((r for r, e in L.items() if e.get("done_host") == host and r in col), key=lambda r: L[r].get("done_local", ""))
    pct = [col[r][1] for r in mine]
    g = "blocked" if any(p < 95 for p in pct) or sum(p < 99 for p in pct[-10:]) >= 2 else ("open" if mine else "one")
    if last_gate.get(host, g) != g:
        ev(f"GATE {host}: {last_gate[host]} -> {g} (last 10 reproduced: {', '.join(f'{p:.2f}' for p in pct[-10:])})")
    last_gate[host] = g
    return g


def job_status(jids):
    st = {}
    for i in range(0, len(jids), 100):
        for j in rpc(EE2_URL, "execution_engine2.check_jobs", [{"job_ids": jids[i:i + 100], "exclude_fields": ["job_input"]}])[0]["job_states"]:
            st[j["job_id"]] = j["status"]
    return st


def claim(run, host, jid):
    def fn(L):
        e = L.get(run)
        if e and e.get("state") == "submitted" and e.get("job_id") == jid:
            e.update(state="local", host=host, stolen_host=host, phase="staging", stolen_job=jid,
                     stolen=time.strftime("%F %T %Z"), local_attempts=0)
            return True
        return False
    return update_ledger(fn)


def unclaim(run, why, no_steal=None):
    """Give a run that is still queued on KBase (job never cancelled) back to process.py."""
    def fn(L):
        e = L[run]
        e.update(state="submitted", phase=None, host=None, unclaimed=why)
        if no_steal:
            e["no_steal"] = sorted(set(e.get("no_steal", [])) | {no_steal})
    update_ledger(fn); ev(f"UNCLAIM {run}: {why}")


def give_back(run, why, host):
    """The KBase job was cancelled: submit a new one (the run's KBase attempt count is kept)."""
    e = load_ledger()[run]
    wsid = rpc(WS_URL, "Workspace.get_workspace_info", [{"workspace": OUT_WSNAME}])[0][0]
    job = {"method": "MEGAHIT.run_megahit", "app_id": "MEGAHIT/run_megahit", "service_ver": SERVICE_VER, "wsid": wsid,
           "source_ws_objects": [e["read_library_ref"]],
           "params": [{"workspace_name": OUT_WSNAME, "read_library_ref": e["read_library_ref"], "output_contigset_name": e["output"],
                       "min_contig_length": 1000, "megahit_parameter_preset": None, "min_count": None, "k_min": None,
                       "k_max": None, "k_step": None, "k_list": []}]}
    jid = rpc(EE2_URL, "execution_engine2.run_job", [job], tries=1)[0]
    def fn(L):
        x = L[run]
        x.update(state="submitted", job_id=jid, jobs=x.get("jobs", []) + [jid], phase=None, host=None,
                 submitted=time.strftime("%F %T %Z"), gave_back=why,
                 no_steal=sorted(set(x.get("no_steal", [])) | {host}))
    update_ledger(fn); ev(f"GIVE_BACK {run} from {host} to KBase (job {jid}): {why}")


def cancel_kbase(run, host, phase="running"):
    """Cancel the claimed run's KBase job if it is still queued. False (and the claim reverted) if KBase started it."""
    e = load_ledger()[run]; jid = e["stolen_job"]
    st = job_status([jid]).get(jid)
    if st == "queued":
        rpc(EE2_URL, "execution_engine2.cancel_job", [{"job_id": jid}])
        for _ in range(10):
            st = job_status([jid]).get(jid)
            if st == "terminated":
                break
            time.sleep(3)
    if st != "terminated":
        unclaim(run, f"KBase job {jid} is {st}; KBase keeps it")
        return False
    set_run(run, phase=phase, cancelled_job=jid, cancelled=time.strftime("%F %T %Z")); return True


def host_state(host):
    b = HOSTS[host]["base"]
    rc, out = sh(host, "cat /proc/loadavg; awk '/MemAvailable|SwapFree/ {print $2}' /proc/meminfo; "
                       "pgrep -fc '[b]in/megahit -'; pgrep -fc '[m]inimap2 -x sr'; "
                       f"echo DISK $(df -B1G --output=avail {b} | tail -1) $(du -s -B1G {b}/work 2>/dev/null | cut -f1); echo NPROC $(nproc --all)", timeout=120)
    if rc == 255 or not out:
        return None
    t = out.split()
    d = dict(load1=float(t[0]), load5=float(t[1]), avail_gb=int(t[5]) / 1048576, swapfree_gb=int(t[6]) / 1048576, asm=int(t[7]) + int(t[8]),
             disk_gb=None, work_gb=0)
    try:                                   # NPROC <logical threads> (TF's 90% cap, 12-21)
        d["nproc"] = int(t[t.index("NPROC") + 1])
    except (ValueError, IndexError):
        d["nproc"] = None
    try:                                   # "DISK <free GB on the work folder's drive> <GB in work/>"; a failed df leaves the gate open
        i = t.index("DISK"); d["disk_gb"] = int(t[i + 1]); d["work_gb"] = int(t[i + 2]) if len(t) > i + 2 else 0
    except (ValueError, IndexError):
        pass
    return d


def run_disk_gb(r):
    """Peak size of a run's work folder: ~4 GB per Gbp (12-13: an 18-Gbp run holds 43 GB at k=59 of 141, ~70 GB at its peak)."""
    return max(30, 4 * ENA[r][1] / 1e9)


disk_said = {}


def fm_root_room():
    """(GB free on FM's root, GB FM's unpaused kbsteal runs will still write); paused runs are listed by fm_diskguard.sh."""
    free = shutil.disk_usage(SB).free / 2**30
    try:
        paused = {l.split()[0] for l in open(os.path.expanduser("~/gtdbtk_kbase/reasm1k_work/.diskguard_paused")) if l.strip()}
    except OSError:
        paused = set()
    need = 0.0
    for r, e in load_ledger().items():
        if e.get("state") == "local" and e.get("host") == "fm" and e.get("phase") == "running" and r not in paused:
            p = subprocess.run(["du", "-s", "-B1G", f"{SB}/work/{r}"], capture_output=True, text=True, timeout=120)
            try:
                need += max(0.0, run_disk_gb(r) - int(p.stdout.split()[0]))
            except (IndexError, ValueError):
                need += run_disk_gb(r)
    return free, need


def disk_ok(host, hs, inflight, new=None):
    """Room on the work folder's drive for every run in flight to reach its peak (plus the new one), keeping min_disk_gb free."""
    c = HOSTS[host]
    if c.get("min_disk_gb") is None or hs.get("disk_gb") is None:
        return True
    need = sum(run_disk_gb(r) for r in inflight) + (run_disk_gb(new) if new else 0)
    spare = hs["disk_gb"] + hs["work_gb"] - need
    ok = spare >= c["min_disk_gb"]
    msg = (f"{hs['disk_gb']} GB free + {hs['work_gb']} GB in run folders vs ~{need:.0f} GB at peak for "
           f"{len(inflight) + (1 if new else 0)} runs; " + ("room again" if ok else f"no new run (keeps {c['min_disk_gb']} GB free)"))
    if ok and new and host != "fm":
        # a TF run's reads (~10 GB) pass through FM's root disk ({SB}/stage) first. 20:20 CST 12-13: a flat 22 GB rule let one
        # land while FM's running assembly still had ~17 GB to write, so count what FM's unpaused runs will still write and keep
        # 15 GB above that (the disk guard's floor is 10 GB).
        fm_free, fm_need = fm_root_room()
        reads = 0.55 * ENA[new][1] / 1e9
        if fm_free - fm_need - reads < 15:
            ok, msg = False, (f"FM's root disk has {fm_free:.0f} GB free, its running assemblies will still write ~{fm_need:.0f} GB, "
                              f"and this run's ~{reads:.0f} GB of reads pass through it; no new run")
    if disk_said.get(host) != ok:
        disk_said[host] = ok
        ev(f"DISK {host}: {msg}")
    return ok


def unit_cmd(host, run, w, nreads):
    c = HOSTS[host]
    env = dict(RUN=run, READS=f"{w}/reads.inter.fastq.gz", NREADS=nreads, W=w, DONE_PARENT=c["done"], THREADS=c["threads"],
               MEM=c["mem"], MH=c["MH"], MM2=c["MM2"], MAPSH=f"{c['code']}/map_reads.sh", HOST=host)
    return (f"systemd-run --user --unit wetland-kbsteal-{run} --nice 10 -p MemoryMax={c['memmax']} -p CPUWeight=50 "
            f"-p CollectMode=inactive-or-failed --working-directory={w} "
            + " ".join(f"-E {k}={v}" for k, v in env.items())
            + f" -p StandardOutput=append:{w}/unit.log -p StandardError=append:{w}/unit.log "
            f"-p Description='wetland 1 kb run taken from the KBase queue (steal.py)' bash {c['code']}/local_asm.sh")


def lib_file(e):
    o = rpc(WS_URL, "Workspace.get_objects2", [{"objects": [{"ref": e["read_library_ref"], "included": ["/lib1/file"]}]}])[0]
    return o["data"][0]["data"]["lib1"]["file"]


def stage_local(host, run):
    """Reads to the host (fm: KBase download; tf: download on FM + rsync), then cancel the KBase job: phase staged."""
    e = load_ledger()[run]; c = HOSTS[host]; w = f"{c['base']}/work/{run}"
    f = lib_file(e)
    dest = f"{SB}/work/{run}/reads.inter.fastq.gz" if host == "fm" else f"{SB}/stage/{run}.inter.fastq.gz"
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    t0 = time.time()
    n, s = shock_download(f["url"], f["id"], dest, f.get("remote_md5"))
    if host == "tf":
        sh("tf", f"mkdir -p {w}")
        p = subprocess.run(["nice", "-n", "10", "rsync", "--partial", "-e", "ssh -o BatchMode=yes", dest, f"TF:{w}/reads.inter.fastq.gz"],
                           capture_output=True, text=True, timeout=6 * 3600)
        rc2, out = sh("tf", f"md5sum {w}/reads.inter.fastq.gz | cut -d' ' -f1", timeout=1800)
        if p.returncode != 0 or out.strip() != f.get("remote_md5"):
            raise RuntimeError(f"copy to TF failed (rsync rc {p.returncode}, md5 {out.strip()[:12]})")
        os.remove(dest)
    if not cancel_kbase(run, host, phase="staged"):
        sh(host, f"rm -rf {w}")
        return False
    set_run(run, reads_download=f"{n / 1e9:.1f} GB in {s:.0f} s", staged=time.strftime("%F %T %Z"), staged_t=time.time())
    ev(f"STAGED {run} on {host} ({ENA[run][1] / 1e9:.2f} Gbp; reads {n / 1e9:.1f} GB, ready after {(time.time() - t0) / 60:.0f} min)")
    return True


def launch_local(host, run):
    w = f"{HOSTS[host]['base']}/work/{run}"
    rc, out = sh(host, unit_cmd(host, run, w, ENA[run][0]) + " 2>&1")
    if rc != 0:
        raise RuntimeError(f"systemd-run failed: {out.strip()[:200]}")
    set_run(run, phase="running", unit_started=time.strftime("%F %T %Z"))
    ev(f"START {run} on {host} ({ENA[run][1] / 1e9:.2f} Gbp)")


def stage_job(host, run, launch):
    """Background: stage, and (launch=True) start at once; a prefetched run (launch=False) waits as 'staged'."""
    try:
        if stage_local(host, run) and launch:
            launch_local(host, run)
    except Exception as x:
        ev(f"{'start' if launch else 'prefetch'} {run} on {host} failed: {str(x)[:300]}")
        e = load_ledger()[run]
        if e.get("phase") == "staging":
            sh(host, f"rm -rf {HOSTS[host]['base']}/work/{run}"); subprocess.run(["rm", "-f", f"{SB}/stage/{run}.inter.fastq.gz"])
            unclaim(run, f"staging failed on {host}: {str(x)[:150]}", no_steal=host)


def remaining(host, runs):
    """run -> estimated seconds until its MEGAHIT finishes (0 = mapping now; None = no estimate yet)."""
    if not runs:
        return {}
    b = HOSTS[host]["base"]
    cmd = "; ".join(f"w={b}/work/{r}; if [ -s $w/megahit_out/final.contigs.fa ]; then echo '{r}|DONE'; else echo \"{r}|$(grep -E "
                    f"'^20[0-9-]+ [0-9:]+ - (Extract|Build|Assemble|Local|Merging|ALL DONE)' $w/megahit_out/log 2>/dev/null | "
                    f"sed -n '1p;$p' | tr '\\n' '|')\"; fi" for r in runs)
    rc, out = sh(host, cmd, timeout=120)
    res = {}
    for l in out.splitlines():
        p = l.split("|")
        if p[0] in runs:
            res[p[0]] = 0 if p[1] == "DONE" else mp.remaining_s([x for x in p[1:] if x])
    return res


def lead_s(host, run):
    """How long before a running assembly ends to fetch the next run's reads: 45 min (Andrew). TF's copy crosses the
    home link at ~2.5-3 MB/s (SRR21398042: 8.66 GB in ~50 min), so a large run's copy starts earlier there
    (KBase reads are 0.5-0.94 bytes per ENA base; 0.95 assumed, + 10 min for the md5 and the KBase cancel)."""
    if host != "tf":
        return PREFETCH_LEAD_S
    return max(PREFETCH_LEAD_S, 0.95 * ENA[run][1] / 2.5e6 + 600)


def pick(host, cand, L):
    c = HOSTS[host]
    for r, j in cand:
        if host in L[r].get("no_steal", []) or (c["max_bases"] and ENA[r][1] > c["max_bases"]):
            continue
        return r, j
    return None, None


def reconcile_local(host, run, e):
    c = HOSTS[host]; w = f"{c['base']}/work/{run}"
    rc, out = sh(host, f"systemctl --user is-active wetland-kbsteal-{run}; test -e {c['done']}/{run}/DONE && echo HAS_DONE; "
                       f"test -s {w}/reads.inter.fastq.gz && echo HAS_READS; tail -2 {w}/local.log 2>/dev/null", timeout=120)
    if rc in (255, 254):
        return
    if out.split("\n")[0].strip() in ("active", "activating", "deactivating"):
        return
    if "HAS_DONE" in out:
        if host == "tf":
            tmp = f"{KB}/done/{run}.tmp"
            p = subprocess.run(["rsync", "-a", "--exclude", "DONE", "-e", "ssh -o BatchMode=yes", f"TF:{c['done']}/{run}/", tmp + "/"],
                               capture_output=True, text=True, timeout=3600)
            if p.returncode != 0:
                ev(f"pull of {run} from TF failed (rc {p.returncode}); retry next round"); return
            subprocess.run(["rm", "-rf", f"{KB}/done/{run}"]); os.replace(tmp, f"{KB}/done/{run}")
            open(f"{KB}/done/{run}/DONE", "w").close()
            sh("tf", f"rm -rf {c['done']}/{run} {w}")
        else:
            subprocess.run(["rm", "-rf", w])
        info = {}
        try:
            info = json.load(open(f"{KB}/done/{run}/{run}.local.json"))
        except Exception:
            pass
        set_run(run, state="done_local", phase=None, done_host=host, local=info, done_local=time.strftime("%F %T %Z"))
        ev(f"DONE {run} on {host}: {info.get('contigs')} contigs, assemble {info.get('assemble_s')} s, map {info.get('map_s')} s")
        return
    why = out.strip().replace("\n", " | ")[-300:]
    n = e.get("local_attempts", 0) + 1
    if n < 2 and "HAS_READS" in out:
        set_run(run, local_attempts=n)
        rc2, o2 = sh(host, unit_cmd(host, run, w, ENA[run][0]) + " 2>&1")
        ev(f"RETRY {run} on {host} (attempt {n + 1}): {why}" + ("" if rc2 == 0 else f"; relaunch failed: {o2.strip()[:150]}"))
        return
    sh(host, f"rm -rf {w}")
    give_back(run, f"failed on {host}: {why}", host)


def poplar_status(runs):
    """One ssh: our runs' state on poplar; poplar runs ready for a CPU slot (reads complete, not yet assembling);
    cpu_slots; whether the kbsteal driver runs; how many Bakta/DIAMOND processes of ours run."""
    script = ["cd /scratch1/afreiburger"]
    script.append("pend=0; for x in " + " ".join(f"{b}:{l}" for b, l in POPLAR_DRIVERS) + "; do b=${x%%:*}; l=${x#*:}; "
                  "[ -s $b/$l ] || continue; for r in $(cut -f1 $b/$l); do w=$b/work/$r; [ -e $b/done/$r/DONE ] && continue; "
                  "[ -e $w/GIVEUP ] && continue; [ -e $w/FAILED ] && [ $(grep -c ^attempt $w/FAILED) -ge 2 ] && continue; "
                  "[ -d $w/megahit_out ] && continue; "
                  "if [ $b = " + PB + " ] || [ $(ls $w/*.ok 2>/dev/null | wc -l) -ge 2 ]; then pend=$((pend+1)); fi; done; done; "
                  "echo PENDING $pend")
    script.append("echo SLOTS $(cat /scratch1/afreiburger/wetland_reasm1k/cpu_slots)")
    script.append("echo BAKTA $(pgrep -u afreiburger -fc '[b]akta|[d]iamond blastp')")
    # 12-11: the driver's loop holds driver_loop.lock (its runs no longer hold it; driver.lock was the pre-12-11 driver's)
    script.append(f"flock -n {PB}/driver_loop.lock true 2>/dev/null && echo DRIVER down || echo DRIVER up")
    for r in runs:
        script.append(f"w={PB}/work/{r}; s=; [ -e {PB}/done/{r}/DONE ] && s=done; "
                      f"[ -z \"$s\" ] && [ -e $w/FAILED ] && [ $(grep -c ^attempt $w/FAILED) -ge 2 ] && s=failed; "
                      f"[ -z \"$s\" ] && {{ [ -e $w/READS_OK ] || [ -d $w/megahit_out ]; }} && s=reads; "
                      f"echo RUN {r} ${{s:-waiting}} $(tail -1 $w/FAILED 2>/dev/null | tr ' ' _)")
    rc, out = sh("poplar", "\n".join(script), timeout=300)
    if rc != 0 or "PENDING" not in out:
        return None
    st = dict(runs={}, bakta=-1)
    for l in out.splitlines():
        p = l.split()
        if not p:
            continue
        if p[0] == "PENDING":
            st["pending"] = int(p[1])
        elif p[0] == "SLOTS":
            st["slots"] = int(p[1]) if len(p) > 1 and p[1].isdigit() else 2
        elif p[0] == "BAKTA":
            st["bakta"] = int(p[1]) if len(p) > 1 and p[1].isdigit() else -1
        elif p[0] == "DRIVER":
            st["driver"] = p[1]
        elif p[0] == "RUN":
            st["runs"][p[1]] = (p[2], p[3] if len(p) > 3 else "")
    return st


def ensure_poplar_driver():
    # 12-11: tmux wetland_kbsteal2 (wetland_kbsteal holds the pre-12-11 driver's last runs); runs run under setsid, so
    # killing this session stops only the loop
    sh("poplar", f"tmux kill-session -t =wetland_kbsteal2 2>/dev/null; cd {PB} && tmux new-session -d -s wetland_kbsteal2 "
                 + shlex.quote(f"cd {PB} && {POPLAR_ENV} nice -n 10 bash kbsteal_driver.sh {PB}/queue.tsv >> driver.log 2>&1; "
                               "echo 'kbsteal driver ended'; exec bash"))
    ev("poplar kbsteal driver (re)started in tmux wetland_kbsteal2")


no_bakta_rounds = 0


def poplar_round(L, cand, gate_p):
    global no_bakta_rounds
    mine = {r: e for r, e in L.items() if e.get("state") == "local" and e.get("host") == "poplar"}
    st = poplar_status(sorted(mine))
    if st is None:
        return
    print(f"[{time.strftime('%F %T %Z')}] poplar: {st['pending']} runs ready for {st['slots']} CPU slots, "
          f"kbsteal driver {st.get('driver')}, ours {len(mine)}, Bakta/DIAMOND processes {st['bakta']}", flush=True)
    # Bakta's DIAMONDs (~75-96 threads) are why cpu_slots is 2; once none has run for 2 rounds, 4 x 24 threads fit in 160
    no_bakta_rounds = no_bakta_rounds + 1 if st["bakta"] == 0 else 0
    if no_bakta_rounds == 2 and st["slots"] < 4:   # report only: prfba-8e (12-04) asked that both sessions recheck
        ev(f"poplar: no Bakta/DIAMOND for 2 rounds; cpu_slots ({st['slots']}) can go up once our running threads are "
           "rechecked against the 160 cap (agree with prfba-8e first)")
    for r, e in mine.items():
        s, why = st["runs"].get(r, ("waiting", ""))
        if s == "done":
            set_run(r, state="done_local", phase=None, done_host="poplar", done_local=time.strftime("%F %T %Z")); ev(f"DONE {r} on poplar")
        elif s == "failed":
            sh("poplar", f"touch {PB}/work/{r}/GIVEUP")
            if e.get("phase") == "staging":
                unclaim(r, f"poplar gave up: {why}", no_steal="poplar")
            else:
                give_back(r, f"failed on poplar: {why}", "poplar")
        elif s == "reads" and e.get("phase") == "staging" and not DRY:
            if cancel_kbase(r, "poplar"):
                ev(f"poplar has {r}'s reads; KBase job cancelled")
            else:
                sh("poplar", f"touch {PB}/work/{r}/GIVEUP")
    if mine and st.get("driver") == "down" and not DRY:
        ensure_poplar_driver()
    n_mine = len(mine)
    cap = 1 if gate_p == "one" else (0 if gate_p == "blocked" else min(HOSTS["poplar"]["max_mine"], st["slots"] + 2))
    room = min(st["slots"] + HOSTS["poplar"]["lookahead_extra"] - st["pending"], cap - n_mine)
    added, rows = [], ""
    for r, jid in cand:
        if room <= 0:
            break
        if "poplar" in L[r].get("no_steal", []):
            continue
        if DRY:
            ev(f"DRY would queue {r} on poplar ({ENA[r][1] / 1e9:.2f} Gbp)"); room -= 1; continue
        if not claim(r, "poplar", jid):
            continue
        try:
            f = lib_file(load_ledger()[r])
            url = f["url"].replace("services.kbase.us", "kbase.us")
            rows += f"{r}\t{ENA[r][0]}\t{url}\t{f['id']}\t{f.get('remote_md5')}\n"
            added.append(r); room -= 1
        except Exception as x:
            unclaim(r, f"no read library file: {str(x)[:150]}")
    if added:
        rc, _ = sh("poplar", f"cat >> {PB}/queue.tsv <<'EOF'\n{rows}EOF")
        if rc != 0:
            for r in added:
                unclaim(r, "could not append to poplar's queue")
            return
        ev(f"QUEUED on poplar (KBase reads): {' '.join(added)} ({st['pending']} ready before, {st['slots']} slots)")
        if st.get("driver") == "down":
            ensure_poplar_driver()


def recover_orphans():
    """Runs a host driver gave up on (2 failed attempts) and that nothing else holds go to the KBase queue (and so to
    the stealers) via claim_and_submit.py; only after a dry pass in which every host answered."""
    cs = os.path.join(HERE, "claim_and_submit.py")
    p = subprocess.run([sys.executable, "-I", cs, "--dry"], capture_output=True, text=True, timeout=3600)
    m = re.search(r"to KBase: (\d+)", p.stdout)
    if p.returncode != 0 or "finished" not in p.stdout or not m:
        ev(f"orphan check: dry pass incomplete (rc {p.returncode}); nothing done"); return
    if int(m.group(1)) == 0:
        return
    p = subprocess.run([sys.executable, "-I", cs], capture_output=True, text=True, timeout=3600)
    open(os.path.join(HERE, "claim.log"), "a").write(p.stdout + p.stderr)
    ev(f"orphan check: {m.group(1)} run(s) without a holder sent to KBase (claim_and_submit rc {p.returncode}; claim.log)")


def setup():
    sh("tf", f"mkdir -p {HOSTS['tf']['code']} {HOSTS['tf']['base']}/work {HOSTS['tf']['done']}")
    for f in ("local_asm.sh", "map_reads.sh"):
        subprocess.run(["rsync", "-a", "-e", "ssh -o BatchMode=yes", os.path.join(HERE, f), f"TF:{HOSTS['tf']['code']}/"], check=False)
    sh("poplar", f"mkdir -p {PB}/work {PB}/tmp && touch {PB}/queue.tsv && {{ [ -e {PB}/done ] || ln -s /scratch1/afreiburger/wetland_reasm1k/done {PB}/done; }}")
    subprocess.run(["rsync", "-a", "-e", "ssh -o BatchMode=yes"] + [os.path.join(HERE, f) for f in ("kbsteal_driver.sh", "local_asm.sh", "map_reads.sh")]
                   + [f"poplar:{PB}/"], check=False)


setup()
for r, e in load_ledger().items():   # staging interrupted by a restart: the KBase job was never cancelled
    if e.get("state") == "local" and e.get("host") in ("fm", "tf") and e.get("phase") == "staging":
        sh(e["host"], f"rm -rf {HOSTS[e['host']]['base']}/work/{r}"); subprocess.run(["rm", "-f", f"{SB}/stage/{r}.inter.fastq.gz"])
        unclaim(r, "staging interrupted (restart)")
    elif e.get("state") == "local" and e.get("host") in ("fm", "tf") and e.get("phase") == "staged":
        if sh(e["host"], f"test -s {HOSTS[e['host']]['base']}/work/{r}/reads.inter.fastq.gz")[0] == 1:
            give_back(r, "staged reads missing after restart", e["host"])
orphan_t = time.time() - 6600          # first orphan check 10 min after start, then every 2 h
ev(f"steal.py start{' (dry run)' if DRY else ''} (poplar takes KBase reads)")
while True:
    try:
        if time.time() - orphan_t > 7200 and not DRY:
            orphan_t = time.time(); recover_orphans()
        L = load_ledger(); col = collected()
        for r, e in L.items():
            if e.get("state") == "local" and e.get("host") in ("fm", "tf") and e.get("phase") == "running" \
                    and r not in staging_now:
                reconcile_local(e["host"], r, e)
        for r in [r for r, (h, f) in staging_now.items() if f.done()]:
            del staging_now[r]
        L = load_ledger()
        sub = sorted(((v.get("bases", 0), r, v["job_id"]) for r, v in L.items() if v.get("state") == "submitted"))
        stj = job_status([j for _, _, j in sub[:60]]) if sub else {}
        cand = [(r, j) for b, r, j in sub[:60] if stj.get(j) == "queued"]
        for host in ("fm", "tf"):
            c = HOSTS[host]; g = gate(host, L, col)
            cap = {"one": 1, "blocked": 0, "open": c["max_mine"]}[g]
            if os.path.exists(f"{SB}/DRAIN_{host}"):     # wind-down before maintenance: running runs finish, no new ones
                if host not in draining:
                    draining.add(host); ev(f"DRAIN {host}: no new runs; running ones finish (remove {SB}/DRAIN_{host} to resume)")
                cap, g = 0, "drain"
            elif host in draining:
                draining.discard(host); ev(f"DRAIN {host} lifted")
            mine = {r: e.get("phase") for r, e in L.items() if e.get("state") == "local" and e.get("host") == host}
            running = [r for r, ph in mine.items() if ph == "running"]
            staged = [r for r, ph in mine.items() if ph == "staged" and r not in staging_now]
            if staged and not DRY:                       # staged runs have no KBase job: never leave one stranded
                r0 = staged[0]; age = time.time() - L[r0].get("staged_t", time.time()); nf = L[r0].get("launch_fail", 0)
                if cap == 0 or age > STAGED_MAX_S or nf >= 3:
                    sh(host, f"rm -rf {c['base']}/work/{r0}")
                    give_back(r0, f"staged on {host} but not started (gate {g}, waited {age / 3600:.1f} h, {nf} launch failures)", host)
                    continue
            if any(h == host for h, _ in staging_now.values()) or any(ph == "staging" for ph in mine.values()) or cap == 0:
                continue
            hs = host_state(host)
            if not hs:
                continue
            mem_ok = hs["avail_gb"] >= c["min_avail_gb"] and hs["swapfree_gb"] >= c.get("min_swap_gb", 0)
            cpu_lim = int(hs["nproc"] * c["cpu_frac"]) if c.get("cpu_frac") and hs.get("nproc") else c["cores"] + c["slack"]
            room = lambda load: len(running) < cap and hs["asm"] < c["slots"] and load + c["threads"] <= cpu_lim and mem_ok
            inflight = running + staged
            if staged:                                   # a prefetched run starts as soon as a slot is free
                if room(hs["load1"]) and disk_ok(host, hs, inflight) and not DRY:
                    try:
                        launch_local(host, staged[0])
                    except Exception as x:
                        set_run(staged[0], launch_fail=L[staged[0]].get("launch_fail", 0) + 1)
                        ev(f"launch {staged[0]} on {host} failed: {str(x)[:200]}")
                continue
            why = None
            if room(hs["load5"]) and time.time() - last_start.get(host, 0) >= c.get("every_s", 1200):
                why, launch = f"slot free (load5 {hs['load5']}, assemblies {hs['asm']}, {hs['avail_gb']:.0f} GB free)", True
            elif running:
                rem = {r: v for r, v in remaining(host, running).items() if v is not None}
                r1, _ = pick(host, cand, L)
                if rem and r1 and min(rem.values()) <= lead_s(host, r1):
                    r0 = min(rem, key=rem.get)
                    why, launch = f"prefetch: {r0} finishes in ~{rem[r0] / 60:.0f} min (lead {lead_s(host, r1) / 60:.0f} min)", False
            if not why:
                continue
            r, j = pick(host, cand, L)
            if not r:
                continue
            if not disk_ok(host, hs, inflight, r):       # covers slot-free and prefetch starts alike
                continue
            if DRY:
                ev(f"DRY would stage {r} for {host} ({why})"); continue
            if not claim(r, host, j):
                continue
            cand = [x for x in cand if x[0] != r]; last_start[host] = time.time()
            staging_now[r] = (host, STAGERS.submit(stage_job, host, r, launch))
            ev(f"STAGING {r} for {host} ({ENA[r][1] / 1e9:.2f} Gbp; {why})")
        poplar_round(load_ledger(), cand, gate("poplar", L, col))
    except Exception as x:
        ev(f"round error: {type(x).__name__}: {str(x)[:300]}")
    if "--once" in sys.argv or DRY:
        STAGERS.shutdown(wait=True); break
    time.sleep(120)
