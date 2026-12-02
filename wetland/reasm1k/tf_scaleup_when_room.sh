#!/bin/bash
# tf_scaleup_when_room.sh -- FM-side poller (2026-12-01, per Andrew: maximize use of TF without risking an out-of-memory kill and
# without disturbing running jobs). Persistent: it covers both passes of TF's wetland driver.
# TF's wetland re-assembly driver (reasm1k_driver.sh, JOBS=1 -> `xargs -P 1 -n 5 bash -c one`, MEGAHIT -m 18 GB / -t 12 per sample)
# runs one sample at a time, and one() does not wait for free memory before it starts an assembly, so a second slot is only safe
# when TF really has room. Every 2 minutes this checks TF; when the xargs is at -P 1 and MemAvailable >= 30 GB (18 GB cap + 12 GB
# margin) and load5 <= 16 hold twice in a row, it sends SIGUSR1 to that xargs (GNU xargs 4.9: +1 parallel job, nothing restarted),
# then waits 15 min for memory to settle. A new xargs (pass 2 re-reads the list, which now holds the 45 samples reassigned from FM
# on 2026-12-01) starts at -P 1 again and gets the same treatment. It exits when the TF driver is gone.
# Undo: send SIGUSR2 to the xargs on TF (the running sample is not killed).
LOG=/home/freiburger/Documents/MicrobiomeNotebooks/wetland/reasm1k/tf_scaleup.log
say() { echo "[$(date '+%F %T')] $*" >> "$LOG"; }
say "watching TF (persistent): fire when xargs is at -P 1, MemAvailable >= 30 GB and load5 <= 16 twice in a row"
ok=0; last=""
while true; do
  out=$(timeout 40 ssh -o BatchMode=yes -o ConnectTimeout=10 TF '
    mem=$(awk "/MemAvailable/ {print int(\$2/1048576)}" /proc/meminfo); load=$(cut -d" " -f2 /proc/loadavg | cut -d. -f1)
    drv=$(pgrep -f "bash reasm1k_driver.sh reasm1k_list_tf.tsv" | head -1)
    x=$(ps -eo pid,args --no-headers | grep -E "xargs -P [0-9]+ -n 5 bash -c one" | grep -v grep | head -1)
    echo "$mem $load ${drv:-none} $(echo $x | awk "{print \$1, \$4}")"' 2>/dev/null)
  read -r mem load drv xpid xp <<< "$out"
  if [[ ! "$mem" =~ ^[0-9]+$ ]]; then say "TF not reachable; waiting"; ok=0; sleep 120; continue; fi
  if [ "$drv" = none ]; then say "TF wetland driver finished; exiting"; exit 0; fi
  if [ -z "${xpid:-}" ]; then ok=0; sleep 120; continue; fi           # between passes
  if [ "$xp" = 1 ] && [ "$mem" -ge 30 ] && [ "$load" -le 16 ]; then ok=$((ok + 1)); else ok=0; fi
  if [ "$ok" -ge 2 ]; then
    timeout 40 ssh -o BatchMode=yes TF "kill -USR1 $xpid" && say "TF has room (MemAvailable ${mem} GB, load5 ${load}): SIGUSR1 to xargs pid $xpid, -P 1 -> 2" || say "kill failed"
    ok=0; sleep 900; continue
  fi
  s="mem ${mem} GB, load5 ${load}, xargs -P ${xp}"; [ "$s" != "$last" ] && say "no action ($s)"; last="$s"
  sleep 120
done
