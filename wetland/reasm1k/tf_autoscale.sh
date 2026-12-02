#!/bin/bash
# tf_autoscale.sh -- runs ON TF (2026-12-01, per Andrew: keep TF loaded with FM-independent wetland work while FM is down for
# maintenance, without risking an out-of-memory kill). It adds and removes parallel samples of TF's wetland re-assembly driver
# (reasm1k_driver.sh, `xargs -P N -n 5 bash -c one`, MEGAHIT -m 18 GB / -t 12 per sample) with TF's free memory and CPU, using
# GNU xargs' signals: SIGUSR1 = +1 parallel job, SIGUSR2 = -1 (a running sample is never killed). It needs nothing from FM.
# Slot count: `ps` always shows the ORIGINAL -P, so the count is tracked here (state file keyed by the xargs pid; a new xargs, e.g.
# pass 2 of the driver, starts again at its -P).
#   up   (+1): slots < MAX, MemAvailable >= 30 GB (18 GB cap + 12 GB margin) and load5 <= 16 (1 slot) / <= 10 (2+ slots), twice in a row
#   down (-1): slots > 1 and MemAvailable < 12 GB three polls in a row (e.g. EmilyKin/codiffusion came back and filled TF)
# Polls every 2 min; settles 15 min after a scale-up (memory ramps slowly), 10 min after a scale-down. Exits when the driver ends.
B=$HOME/tf_runs/wetland_reasm1k
LOG=$B/autoscale.log; ST=$B/.autoscale_state
MAX=3
say() { echo "[$(date '+%F %T')] $*" >> "$LOG"; }
say "start (MAX $MAX slots; up: mem>=30 GB & load5<=16/10 x2; down: mem<12 GB x3)"
up=0; dn=0
while true; do
  drv=$(pgrep -f "[b]ash reasm1k_driver.sh reasm1k_list_tf.tsv" | head -1)
  [ -z "$drv" ] && { say "TF wetland driver finished; exiting"; exit 0; }
  x=$(pgrep -f "[x]args -P [0-9]+ -n 5 bash -c one" | head -1)
  [ -z "$x" ] && { sleep 120; continue; }                       # between passes
  recorded=$(cut -d' ' -f1 "$ST" 2>/dev/null); slots=$(cut -d' ' -f2 "$ST" 2>/dev/null)
  if [ "$recorded" != "$x" ]; then slots=$(ps -o args= -p "$x" | awk '{print $3}'); echo "$x $slots" > "$ST"; say "xargs pid $x, starts at -P $slots"; fi
  mem=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo); load=$(cut -d' ' -f2 /proc/loadavg | cut -d. -f1)
  lim=$(( slots == 1 ? 16 : 10 ))
  if [ "$slots" -lt "$MAX" ] && [ "$mem" -ge 30 ] && [ "$load" -le "$lim" ]; then up=$((up + 1)); else up=0; fi
  if [ "$slots" -gt 1 ] && [ "$mem" -lt 12 ]; then dn=$((dn + 1)); else dn=0; fi
  if [ "$up" -ge 2 ]; then
    kill -USR1 "$x" && slots=$((slots + 1)) && echo "$x $slots" > "$ST" && say "room (MemAvailable ${mem} GB, load5 ${load}): +1 -> $slots parallel samples"
    up=0; sleep 900; continue
  fi
  if [ "$dn" -ge 3 ]; then
    kill -USR2 "$x" && slots=$((slots - 1)) && echo "$x $slots" > "$ST" && say "memory tight (${mem} GB): -1 -> $slots parallel samples (running samples keep going)"
    dn=0; sleep 600; continue
  fi
  sleep 120
done
