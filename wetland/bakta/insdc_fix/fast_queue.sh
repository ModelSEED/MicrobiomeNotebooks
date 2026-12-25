#!/usr/bin/env bash
# fast_queue.sh (poplar, setsid nohup; 2026-12-22): the last 13 wetland Bakta assemblies with the patched Bakta (fast_one.sh), JOBS at a time.
# First the 8 that lost their worker at 5:09 PM CST on 12-22; then the 5 the main driver still runs unpatched. When one of those 5 is done here
# first, swap() installs this result as runs/<asm> and only then ends the main driver's redundant process for it. Exits when the queue is empty.
# Gate before each start: 400 GB available, our running threads + 16 <= CAP (file fastio/cap, default 200). Stop: touch fastio/STOP
set -uo pipefail
B=/scratch1/afreiburger/wetland_bakta_asm; O=$B/fastio; JOBS=${JOBS:-6}; TH=16
exec 8> $O/queue.lock; flock -n 8 || { echo "queue already running"; exit 1; }
ev() { echo "[$(date '+%F %T %Z')] queue: $*" >> $O/events.log; }
ours() { ps -u $USER -L -o stat= | grep -c '^R'; }
swap() {
  local a=$1 p; [ -e $O/runs/$a/DONE ] || return
  if [ -e $B/runs/$a/DONE ]; then ev "$a: the main driver finished it first; kept its result"; return; fi
  mv $O/runs/$a $B/runs/$a || return; rm -f $B/runs/$a.FM_CLAIMED; echo "[$(date '+%F %T')] DONE $a $(cat $B/runs/$a/DONE)s host=poplar_fastio" >> $B/bakta_asm.events
  p=$(pgrep -u $USER -f -- "bakta --db .* --output $B/runs/$a.tmp " | head -1)
  if [ -n "$p" ]; then kill $p; sleep 20; fi; rm -rf $B/runs/$a.tmp; rm -f $B/runs/$a.FAILED; ev "$a swapped in; main driver's process ${p:-none} ended"
}
declare -A RUN=()
ev "start jobs=$JOBS"
for r in SRR5198901 SRR15532681 SRR15532679 SRR15532682 SRR15532680 SRR14699987 SRR11241203 SRR14699984 SRR15532675 SRR15532677 SRR15532676 SRR15532678 SRR14699986; do
  a=${r}_reasm1to2kb
  while :; do
    for k in "${!RUN[@]}"; do kill -0 ${RUN[$k]} 2>/dev/null || { unset "RUN[$k]"; swap $k; }; done
    [ -e $O/STOP ] && { ev "STOP: no new starts"; break 2; }
    av=$(awk '/MemAvailable/ {printf "%d", $2 / 1048576}' /proc/meminfo); t=$(ours); cap=$(cat $O/cap 2>/dev/null || echo 200)
    [ ${#RUN[@]} -lt $JOBS ] && [ $av -ge 400 ] && [ $((t + TH)) -le $cap ] && break
    sleep 60
  done
  [ -e $B/runs/$a/DONE ] && { ev "$a already done"; continue; }
  $O/fast_one.sh $a $TH 8>&- & RUN[$a]=$!; ev "$a started (our running threads $t, $av GB available)"; sleep 90
done
while [ ${#RUN[@]} -gt 0 ]; do for k in "${!RUN[@]}"; do kill -0 ${RUN[$k]} 2>/dev/null || { unset "RUN[$k]"; swap $k; }; done; sleep 60; done
ev "queue empty: exit ($(ls -d $B/runs/*/DONE | wc -l) of $(ls $B/inputs/*.fna | wc -l) done)"
