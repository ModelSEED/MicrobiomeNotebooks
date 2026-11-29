#!/usr/bin/env bash
# Edge-tolerant gene pass (edge_genes.py) on every sample's 1-2 kb contigs, beside the coding-mode Bakta run.
# Watches the same inputs as Bakta: inputs/<run>_reasm1to2kb.fna (written by reasm1k_driver.sh on poplar or by the
# workstation collector) plus the 4 pilots in reasm_inputs/. Output: edge_runs/<name>/ with DONE.
# Finishes when inputs/ALL_INPUTS_SYNCED exists and every input is done. A failure is retried once.
# Usage (poplar): cd /scratch1/afreiburger/wetland_bakta_asm && setsid nohup bash edge_driver.sh [JOBS] [THREADS] \
#                   > logs/edge_driver.log 2>&1 < /dev/null &
set -uo pipefail
B=/scratch1/afreiburger/wetland_bakta_asm; JOBS=${1:-3}; THREADS=${2:-12}
export PATH=/scratch1/afreiburger/tools/bakta_1.11.4/bin:$PATH B THREADS
cd "$B"; mkdir -p edge_runs logs
exec 9> logs/edge_driver.lock; flock -n 9 || { echo "another edge driver is running"; exit 1; }
ev() { echo "[$(date '+%F %T')] $*" >> "$B/edge.events"; }; export -f ev
one() {
  local f=$1 n o t0; n=$(basename "$f"); n=${n%.*}; o=$B/edge_runs/$n
  [ -e "$o/DONE" ] && return 0
  [ -e "$o.FAILED" ] && [ "$(grep -c ^attempt "$o.FAILED")" -ge 2 ] && return 0
  rm -rf "$o"; t0=$(date +%s)
  if python3.11 -I "$B/edge_genes.py" "$f" "$o" --threads "$THREADS" > "$B/logs/$n.edge.log" 2>&1; then
    rm -f "$o.FAILED"; ev "DONE $n $(( $(date +%s) - t0 ))s $(tail -1 "$B/logs/$n.edge.log" | cut -c1-160)"
  else
    { echo "attempt rc=$?"; tail -3 "$B/logs/$n.edge.log"; } >> "$o.FAILED"; ev "FAILED $n"
  fi
}
export -f one
ev "START jobs=$JOBS threads=$THREADS"
while :; do
  todo=$(for f in inputs/*_reasm1to2kb.fna reasm_inputs/*.1to2kb.fa; do [ -e "$f" ] || continue; n=$(basename "$f"); n=${n%.*}
         [ -e "edge_runs/$n/DONE" ] && continue
         [ -e "edge_runs/$n.FAILED" ] && [ "$(grep -c ^attempt "edge_runs/$n.FAILED")" -ge 2 ] && continue; echo "$B/$f"; done)
  if [ -n "$todo" ]; then echo "$todo" | xargs -P "$JOBS" -I{} bash -c 'one "$@"' _ {}
  elif [ -e inputs/ALL_INPUTS_SYNCED ]; then ev "ALL done=$(ls edge_runs/*/DONE 2>/dev/null | wc -l) failed=$(ls edge_runs/*.FAILED 2>/dev/null | wc -l)"; break
  else sleep 600; fi
done
