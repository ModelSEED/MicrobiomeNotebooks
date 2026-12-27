#!/usr/bin/env python3
"""reload_at_boundary.py: restart running wetland GPU workers (wetland_handoff_worker.py) at their next run boundary so
they load the new pass 0 code (mag_read_lca.py writes <run>.assembly.contig_mates.tsv since 2026-12-09 ~12:05 PM CST).
No run in progress is interrupted.

For each worker process that already exists when this starts (an "old" pid):
  - wait for its log to show the end of its current run ("done <run>" / "FAILED <run>", newer than our start);
  - if it then sits idle (no "start" within 5 s), stop it (SIGTERM);
  - if it already claimed a next run ("start <run2>"), stop it within ~2 s of that line and remove handoff/<run2>/.lock
    so the run is claimed again by a worker on the new code (pass 0 reruns from scratch: no unassembled.json yet).
Restart: --mode wrapper (poplar: wetland_poplar_worker.sh relaunches the python 60 s after it exits), --mode unit:NAME
(FM: systemctl --user restart NAME) or --mode cmd:COMMAND (SIGTERM the pid, release its claimed run, then run COMMAND in a
shell, e.g. fm_gpu_workers.sh 2 to relaunch with a different worker count). Workers whose pid is new are left alone.
Exits when every old pid is gone.
usage: reload_at_boundary.py --handoff DIR --mode wrapper|unit:NAME|cmd:COMMAND --worker PID=LOG [--worker PID=LOG ...] [--dry-run]
"""
import argparse, os, re, shutil, signal, subprocess, time

ap = argparse.ArgumentParser()
ap.add_argument("--handoff", required=True); ap.add_argument("--mode", required=True)
ap.add_argument("--worker", action="append", required=True); ap.add_argument("--dry-run", action="store_true")
a = ap.parse_args()
T0 = time.time()
LINE = re.compile(r"^\[(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) [A-Z]{3}\] \S+: (start|done|FAILED) (\S+)")


def say(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", flush=True)


def events(log, since):
    out = []
    with open(log, errors="replace") as fh:
        fh.seek(max(0, os.path.getsize(log) - 300_000))
        for l in fh:
            m = LINE.match(l)
            if m:
                t = time.mktime(time.strptime(m.group(1), "%Y-%m-%d %H:%M:%S"))
                if t >= since:
                    out.append((t, m.group(2), m.group(3)))
    return out


def alive(pid):
    try:
        os.kill(pid, 0); return True
    except ProcessLookupError:
        return False


def stop(pid, claimed=None):
    say(f"stop pid {pid}" + (f" (release {claimed})" if claimed else "") + (" [dry-run]" if a.dry_run else ""))
    if a.dry_run:
        return
    if a.mode.startswith("unit:"):
        subprocess.run(["systemctl", "--user", "restart", a.mode[5:]], check=False)
    else:
        os.kill(pid, signal.SIGTERM)
    for _ in range(60):
        if not alive(pid):
            break
        time.sleep(1)
    if claimed:
        lk = os.path.join(a.handoff, claimed, ".lock")
        if os.path.isdir(lk):
            shutil.rmtree(lk, ignore_errors=True); say(f"released {lk}")
    if a.mode.startswith("cmd:"):
        say(f"run: {a.mode[4:]}")
        r = subprocess.run(a.mode[4:], shell=True, capture_output=True, text=True)
        say(f"exit {r.returncode}: {(r.stdout + r.stderr).strip()[-2000:]}")


W = {int(p): log for p, log in (w.split("=", 1) for w in a.worker)}
ended = {}                                       # pid -> time its run ended
say(f"watching {len(W)} workers: {W}")
while W:
    for pid, log in list(W.items()):
        if not alive(pid):
            say(f"pid {pid} gone"); del W[pid]; continue
        ev = events(log, T0 - 1)
        ends = [e for e in ev if e[1] in ("done", "FAILED")]
        if not ends:
            continue
        last_end = ends[-1][0]
        starts = [e for e in ev if e[1] == "start" and e[0] >= last_end]
        if starts:
            stop(pid, starts[-1][2]); del W[pid]
        elif pid not in ended:
            ended[pid] = time.time()
        elif time.time() - ended[pid] >= 5:
            stop(pid); del W[pid]
    time.sleep(2)
say("all old workers handled")
