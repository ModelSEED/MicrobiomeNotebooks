#!/bin/bash
# wetland_renice.sh <driver.lock> [nice=10] -- keep a wetland re-assembly driver's whole process tree (driver shell, xargs, one() shells, MEGAHIT,
# minimap2, curl; every thread) at nice +10 (2026-12-02, written during the post-maintenance resume).
# Why: FM and TF run the long NON-checkpointable codiffusion chains (and physiology, EmilyKin steps) beside the wetland MEGAHIT slots, all at nice 0.
# When a host is oversubscribed (FM load 68 on 64 threads, TF 33 on 24) every job then slows alike. With the filler at +10 the chains keep their
# cores and MEGAHIT absorbs the contention (it resumes with --continue and has no deadline). Nothing is paused or killed; nice is advisory.
# The driver is found through the holder of its flock (the lock file), so no other session's process can be matched. Children inherit the nice
# of their parent at fork, so new samples are born at +10; the loop also re-applies it every minute (a driver relaunch starts at 0 again).
# A non-root user can only raise the nice value, so this can never raise a priority. Undo: stop the unit; new processes then start at 0.
# 11:30 PM CST addition: also raise oom_score_adj of the tree to OOM (default 500; every user-service process is at 200). The prFBA session's takeover of the drivers
# at 10:20 PM dropped the cgroup unit with OOMScoreAdjust=500; without a bias an out-of-memory event would not prefer the restartable MEGAHITs over the chains.
LOCK=${1:?driver.lock path}; NI=${2:-10}; OOM=${3:-500}
while true; do
  for d in $(fuser "$LOCK" 2>/dev/null); do
    for p in $d $(pstree -p "$d" 2>/dev/null | grep -o '([0-9]\+)' | tr -d '()'); do
      echo "$OOM" > /proc/$p/oom_score_adj 2>/dev/null   # raise only (allowed for the owner): MEGAHIT is the preferred out-of-memory victim
      for t in /proc/$p/task/*; do
        [ -e "$t" ] && renice -n "$NI" -p "${t##*/}" >/dev/null 2>&1
      done
    done
  done
  sleep 60
done
