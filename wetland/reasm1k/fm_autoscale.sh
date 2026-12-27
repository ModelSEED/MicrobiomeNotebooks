#!/bin/bash
# fm_autoscale.sh -- runs ON FM (2026-12-02, per Andrew: FM memory > 160 GB used, ideally 220-240 GB). Adds parallel samples to FM's wetland
# re-assembly driver (reasm1k_driver.sh, `xargs -P N -n 5 bash -c one`, MEGAHIT -m 70 GB / -t 16 per sample) whenever the NEXT sample in the
# list is estimated to fit into FM's free memory, using GNU xargs' signal SIGUSR1 (= +1 parallel job; a running sample is never touched).
# Modeled on TF's tf_autoscale.sh, but FM is memory-bound, not CPU-bound, so the test is a fit test that also counts memory that started
# samples have not claimed yet (a new sample spends 20-30 min downloading, near 0 GB, before MEGAHIT ramps to its peak):
#   add +1 when  MemAvailable - reserved - est_peak(next sample) >= MARGIN_GB   and  load5 <= LOADMAX  and  slots < MAX,  on 2 polls in a row,
#   reserved = sum over started samples of max(0, est_peak - largest RSS seen so far for that sample's processes),
#   est_peak = K GB per Gbp of reads (measured on 58 finished FM samples <= 8.6 Gbp: median 1.69, p90 2.39, max 2.58 GB/Gbp), capped at 75 GB
#   (what MEGAHIT -m 70 GB allows); 40 GB when a sample is not in the list.
# MARGIN_GB 25 leaves room for the codiffusion chains to grow from their usual 12-14 GB toward their 18-26 GB peaks: the decision point is about
# 226 GB used, the chains' growth takes it toward 240. Settle 10 min after every add. Removal is not done here: fm_memguard.sh pauses a MEGAHIT
# under pressure instead. MemAvailable counts reclaimable page cache, i.e. what can still be allocated.
# 10:48 PM CST: LOADMAX 46 -> 80. Andrew approved 4 wetland slots on FM at about 1.1-1.2x CPU (10:31 PM); a gate at 46 would keep the autoscaler from restoring them after a
# driver relaunch (the GPU session relaunched it at 2 slots at 10:20 PM). The memory-fit and PSI gates stay, and MAX stays 4.
B=$HOME/gtdbtk_kbase/reasm1k_work
LIST=${LIST:-$B/lists/fm_order_20261202.tsv}
LOG=$B/autoscale.log; ST=$B/.autoscale_state
MAX=${MAX:-4}; MARGIN_GB=${MARGIN_GB:-25}; K=${K:-2.0}; LOADMAX=${LOADMAX:-80}; START_DELAY=${START_DELAY:-0}; SETTLE=${SETTLE:-600}
# v2 (10:20 PM CST): no new slot while memory pressure is above PSI_ADD_MAX (PSI "full" avg10 of the user@1000 cgroup, %). MemAvailable can read 77 GB while the
# kernel is already swapping (another session's mmapped indices are hot file pages), so the fit test alone over-adds.
PSI_ADD_MAX=${PSI_ADD_MAX:-5}
PSI=/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/memory.pressure
psi_full() { awk '/^full/ {sub("avg10=", "", $2); printf "%d", $2 + 0.5}' "$PSI" 2>/dev/null || echo 0; }
declare -A SEEN   # run -> largest RSS (GB x 100) seen so far
say() { echo "[$(date '+%F %T')] $*" >> "$LOG"; }
est_of() {   # GB for run $1
  awk -F'\t' -v r="$1" -v k="$K" '$1 == r {g = $3 / 1e9 * k; if (g > 75) g = 75; printf "%d", g + 0.5; f = 1; exit} END {if (!f) printf "40"}' "$LIST"
}
next_est() {   # est. peak (GB) of the first list sample that has not started; 40 when none is left
  awk -F'\t' -v b="$B" -v k="$K" '
    { r = $1; if (system("[ -d " b "/work/" r " ] || [ -e " b "/done/" r "/DONE ]") == 0) next
      g = $3 / 1e9 * k; if (g > 75) g = 75; printf "%d\n", g + 0.5; f = 1; exit }
    END { if (!f) print 40 }' "$LIST"
}
reserved_gb() {   # memory (GB) that started samples are still expected to claim
  local r est cur p kb tot=0 res
  for r in $(ps -eo args --no-headers | awk '$1 == "bash" && $2 == "-c" && $3 == "one" {print $6}'); do
    kb=0
    for p in $(pgrep -f '[m]egahit_core|[m]inimap2'); do
      [ "$(readlink /proc/$p/cwd 2>/dev/null)" = "$B/work/$r" ] && kb=$((kb + $(ps -o rss= -p "$p" 2>/dev/null | tr -d ' ' | grep -E '^[0-9]+$' || echo 0)))
    done
    cur=$((kb * 100 / 1048576))                                  # GB x 100
    [ "$cur" -gt "${SEEN[$r]:-0}" ] && SEEN[$r]=$cur
    est=$(est_of "$r")
    res=$(( est - ${SEEN[$r]:-0} / 100 )); [ "$res" -gt 0 ] && tot=$((tot + res))
  done
  echo "$tot"
}
if [ "${1:-}" = "--dry" ]; then
  mem=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo); est=$(next_est); rsv=$(reserved_gb)
  echo "MemAvailable ${mem} GB; reserved for started samples ${rsv} GB; next sample est. ${est} GB; fit margin $((mem - rsv - est)) GB (needs >= ${MARGIN_GB}); load5 $(cut -d' ' -f2 /proc/loadavg) (needs <= ${LOADMAX}); PSI full avg10 $(psi_full)% (needs <= ${PSI_ADD_MAX})"; exit 0
fi
say "restart v2 (MAX $MAX slots; add when MemAvailable - reserved - next est. >= ${MARGIN_GB} GB, load5 <= ${LOADMAX}, PSI <= ${PSI_ADD_MAX}%, twice in a row; K=$K GB/Gbp; settle ${SETTLE}s)"
sleep "$START_DELAY"
up=0
while true; do
  drv=$(pgrep -f "[b]ash .*reasm1k_driver.sh .*fm_order_20261202.tsv" | head -1)
  [ -z "$drv" ] && { say "FM wetland driver finished; exiting"; exit 0; }
  x=$(pgrep -f "[x]args -P [0-9]+ -n 5 bash -c one" | head -1)
  [ -z "$x" ] && { sleep 120; continue; }                       # between passes
  recorded=$(cut -d' ' -f1 "$ST" 2>/dev/null); slots=$(cut -d' ' -f2 "$ST" 2>/dev/null)
  if [ "$recorded" != "$x" ]; then slots=$(ps -o args= -p "$x" | awk '{print $3}'); echo "$x $slots" > "$ST"; say "xargs pid $x, starts at -P $slots"; fi
  mem=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo); load=$(cut -d' ' -f2 /proc/loadavg | cut -d. -f1)
  est=$(next_est); rsv=$(reserved_gb); psi=$(psi_full); psi=${psi:-0}
  if [ "$slots" -lt "$MAX" ] && [ $((mem - rsv - est)) -ge "$MARGIN_GB" ] && [ "$load" -le "$LOADMAX" ] && [ "$psi" -le "$PSI_ADD_MAX" ]; then up=$((up + 1)); else up=0; fi
  if [ "$up" -ge 2 ]; then
    kill -USR1 "$x" && slots=$((slots + 1)) && echo "$x $slots" > "$ST" && say "room (MemAvailable ${mem} GB, reserved ${rsv} GB, next sample est. ${est} GB, load5 ${load}, PSI ${psi}%): +1 -> $slots parallel samples"
    up=0; sleep "$SETTLE"; continue
  fi
  sleep 120
done
