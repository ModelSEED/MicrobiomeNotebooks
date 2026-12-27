#!/usr/bin/env python3
"""Move every remaining wetland run that no host is working on to KBase (Andrew 2026-12-03: "run all of the reads on
poplar that are already on poplar. fully utilize kbase to get the wetland assemblies running").
Remaining = in the 777-run lists, not collected, not in jobs.json. Per run and host: DONE if done there; LIVE if a driver
is working on it (a process naming it, *.parts, megahit_out, or both read files downloaded) -> it stays there; otherwise
"attempt moved to KBase" lines are appended to work/<run>/FAILED in every driver whose list holds it (2 attempt lines =
the driver skips it; existing markers are never edited). Runs that are LIVE/DONE nowhere are submitted (submit.py,
largest first), including runs no active driver lists. Usage: ~/Documents/py_venv/bin/python -I claim_and_submit.py [--dry]"""
import glob, json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
DRY = "--dry" in sys.argv
HOSTS = {   # host: (ssh target or None, done dir, [(driver base, list path relative to base)])
    "poplar": ("poplar", "/scratch1/afreiburger/wetland_reasm1k/done",
               [("/scratch1/afreiburger/wetland_reasm1k", "reasm1k_list_poplar.tsv"),
                ("/scratch1/afreiburger/wetland_reasm1k_big", "lists/big_and_rescue.tsv"),
                ("/scratch1/afreiburger/wetland_reasm1k_rescue", "lists/rescue_tf_20261203.tsv")]),
    "tf": ("TF", "/home/andrew/tf_runs/wetland_reasm1k/done", [("/home/andrew/tf_runs/wetland_reasm1k", "reasm1k_list_tf.tsv")]),
    "fm": (None, "/home/freiburger/gtdbtk_kbase/reasm1k_work/done",
           [("/home/freiburger/gtdbtk_kbase/reasm1k_work", "lists/fm_order_20261202.tsv")]),
}
CLAIM = r'''set -u
DONE=__DONE__
PS=$(ps -eo args)
for r in __RUNS__; do
  [ -e "$DONE/$r/DONE" ] && { echo "DONE $r"; continue; }
  live=0; listed=""
  grep -F -- "$r" <<< "$PS" > /dev/null && live=1
  for bl in __BASES__; do b=${bl%%:*}; l=${bl#*:}
    grep -q "^$r	" "$b/$l" 2> /dev/null || continue
    listed="$listed $b"; w=$b/work/$r
    if [ -d "$w" ] && { ls -d "$w"/*.parts > /dev/null 2>&1 || [ -d "$w/megahit_out" ] || [ "$(ls "$w"/*.ok 2> /dev/null | wc -l)" -ge 2 ]; }; then live=1; fi
  done
  [ -z "$listed" ] && { echo "NOTLISTED $r"; continue; }
  [ "$live" = 1 ] && { echo "LIVE $r$listed"; continue; }
  for b in $listed; do w=$b/work/$r; mkdir -p "$w"; n=$(grep -c ^attempt "$w/FAILED" 2> /dev/null); n=${n:-0}
    while [ "$n" -lt 2 ]; do echo "attempt moved to KBase (MicrobiomeNotebooks/wetland/reasm1k/kbase, $(date '+%F %T'))" >> "$w/FAILED"; n=$((n + 1)); done
  done
  echo "MOVED $r$listed"
done
'''


DRY_SUBS = [('mkdir -p "$w"; ', ''), ('>> "$w/FAILED"', '> /dev/null')]


def log(m):
    print(f"[{time.strftime('%F %T %Z')}] {m}", flush=True)


sizes = {}
for f in glob.glob(os.path.expanduser("~/gtdbtk_kbase/reasm1k_list_*.tsv")):
    for l in open(f):
        p = l.rstrip("\n").split("\t")
        if len(p) > 2:
            sizes[p[0]] = int(p[2])
led = json.load(open(os.path.join(HERE, "jobs.json")))
runs = sorted((r for r in sizes if r not in led and not os.path.exists(os.path.expanduser(f"~/gtdbtk_kbase/reasm/{r}.collected"))),
              key=lambda r: -sizes[r])
log(f"{len(runs)} remaining runs not on KBase yet ({sum(sizes[r] for r in runs) / 1e12:.2f} Tbp)")
status = {}
for h, (ssh, done, bases) in HOSTS.items():
    script = (CLAIM.replace("__DONE__", done).replace("__RUNS__", " ".join(runs))
              .replace("__BASES__", " ".join(f"{b}:{l}" for b, l in bases)))
    if DRY:
        for a, b in DRY_SUBS:
            assert a in script
            script = script.replace(a, b)
    if ssh == "poplar":
        while subprocess.run(["ssh", "-O", "check", "poplar"], capture_output=True).returncode != 0:
            log("poplar master down; waiting"); time.sleep(600)
    cmd = ["ssh", "-o", "BatchMode=yes", ssh, "bash -s"] if ssh else ["bash", "-s"]
    out = subprocess.run(cmd, input=script, capture_output=True, text=True, timeout=3600)
    if out.returncode != 0:
        log(f"claim on {h} failed: {out.stderr[-300:]}"); sys.exit(4)
    c = {}
    for line in out.stdout.splitlines():
        k, r = line.split()[:2]
        status.setdefault(r, {})[h] = k
        c[k] = c.get(k, 0) + 1
        if k in ("LIVE", "DONE"):
            log(f"{h}: {line}")
    log(f"{h}: {c}")
live = [r for r in runs if any(v in ("LIVE", "DONE") for v in status.get(r, {}).values())]
go = [r for r in runs if r not in live]
orphans = [r for r in go if all(v == "NOTLISTED" for v in status.get(r, {}).values())]
log(f"stay where they are (LIVE/DONE): {len(live)}; to KBase: {len(go)} ({sum(sizes[r] for r in go) / 1e12:.2f} Tbp), "
    f"of which listed by no active driver: {len(orphans)} {orphans[:12]}")
if not DRY:
    json.dump({"live_or_done": live, "to_kbase": go, "orphans": orphans}, open(os.path.join(HERE, "claim_result.json"), "w"), indent=0)
    if go:
        subprocess.run([sys.executable, "-I", os.path.join(HERE, "submit.py")] + go + ["--apply"], check=False)
log("finished" + (" (dry run: nothing written or submitted)" if DRY else ""))
