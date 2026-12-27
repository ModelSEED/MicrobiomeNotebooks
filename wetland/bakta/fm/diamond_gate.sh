#!/bin/bash
# DIAMOND gate for the wetland Bakta TF lane (2026-12-16 ~2:20 PM CST; FM's tf_bakta_lane.sh drives it). Bakta's
# searches (blastp/blastx) wait here until one of N slots is free (N in ~/tf_runs/wetland_bakta/diamond_slots, default
# 2), so TF never runs more than N DIAMOND searches (~10 GB and 12 threads each) at once, while more Bakta jobs run
# their single-threaded phases beside them. Same binary and arguments: the real DIAMOND is diamond.real next to this.
REAL="$(dirname "$0")/diamond.real"
case "${1:-}" in blastp|blastx) ;; *) exec "$REAL" "$@" ;; esac
R=/home/andrew/tf_runs/wetland_bakta
while :; do
  N=$(grep -o -m1 '[0-9][0-9]*' "$R/diamond_slots" 2>/dev/null | head -1); N=${N:-2}
  for ((i = 1; i <= N; i++)); do
    exec 8> "$R/diamond_slot.$i"
    flock -n 8 && exec "$REAL" "$@"
  done
  exec 8>&-; sleep 5
done
