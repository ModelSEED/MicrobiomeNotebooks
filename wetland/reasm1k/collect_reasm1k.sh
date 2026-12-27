#!/usr/bin/env bash
# Workstation collector for reasm1k_driver.sh (poplar, TF, workstation). Every 10 min, per newly finished sample:
# pull done/<run>/ into ~/gtdbtk_kbase/reasm/, check that the 1 kb assembly reproduces the KBase one and class its
# contigs (unbinned/reassembly/compare_reassembly.py), compute the read shares per class (reads_by_class.py), and for
# samples assembled off poplar send the 1-2 kb contigs to the poplar Bakta inputs (coding mode). Results:
# wetland/reasm1k/results/{reproduction,reads}.json (REASM_OUT). When all 777 samples are in (the 4 pilots were done
# by hand), drops ALL_INPUTS_SYNCED in the Bakta inputs so that run can finish.
# 2026-12-09 (Andrew: all read counts from the GPU): the CPU read shares (reads_by_class.py, minimap2 contig_reads.tsv) run only
# when a run still brings a CPU contig_reads.tsv; runs without one are collected without it. Their read shares come from the
# GPU counts later (reasm1k/kbase/gpu_counts_sync.py -> reads_by_class_gpu.py -> results/reassembly_reads_gpu.json).
# Usage: setsid nohup bash collect_reasm1k.sh > ~/gtdbtk_kbase/reasm1k_collect.log 2>&1 < /dev/null &
set -uo pipefail
# 2026-12-02: one collector at a time (two would race on the same sample files). The lock is held for the life of the process (fd 8).
mkdir -p "$HOME/gtdbtk_kbase/reasm"; exec 8> "$HOME/gtdbtk_kbase/reasm/.collector.lock"
flock -n 8 || { echo "[$(date '+%F %T')] another collector is already running (lock held); exiting"; exit 0; }
L=$HOME/gtdbtk_kbase/reasm; W=$HOME/Documents/MicrobiomeNotebooks/wetland
export REASM_OUT=$W/reasm1k/results; mkdir -p "$L" "$REASM_OUT"
PY=$HOME/Documents/py_venv/bin/python; BIN=/scratch1/afreiburger/wetland_bakta_asm/inputs
declare -A SRC=([poplar]="poplar:/scratch1/afreiburger/wetland_reasm1k" [tf]="TF:tf_runs/wetland_reasm1k" [local]="$HOME/gtdbtk_kbase/reasm1k_work" [kbase]="$HOME/gtdbtk_kbase/reasm1k_kbase")
# 2026-12-03: "kbase" = runs assembled by KBase MEGAHIT (min_contig_length 1000) and mapped on FM
# (MicrobiomeNotebooks/wetland/reasm1k/kbase/process.py); handled like "local".
NTOT=$(cat "$HOME"/gtdbtk_kbase/reasm1k_list_*.tsv | wc -l)
log() { echo "[$(date '+%F %T')] $*"; }
# 2026-12-02: never open a fresh poplar connection from here. Without the ControlMaster every `ssh poplar` is a new login through the jump host
# (login.kbase.us), the ProxyJump leg ignores BatchMode and fails ~4 authentications per call, and FM got locked out of the jump host after such a burst.
pm_up() { ssh -O check poplar >/dev/null 2>&1; }   # local socket test, no network
while :; do
  for h in poplar tf local kbase; do
    s=${SRC[$h]}
    if [ "$h" = poplar ] && ! pm_up; then log "poplar master connection is down: skipping poplar this round (tmux attach -t =poplar-conn to log in)"; continue; fi
    if [ "$h" = local ] || [ "$h" = kbase ]; then runs=$(ls "$s"/done/*/DONE 2>/dev/null)
    else runs=$(timeout 120 ssh -o BatchMode=yes "${s%%:*}" "ls ${s#*:}/done/*/DONE 2>/dev/null" < /dev/null); fi
    for r in $(echo "$runs" | awk -F/ 'NF > 1 {print $(NF-1)}'); do
      [ -e "$L/$r.collected" ] && continue
      # TF/local samples need poplar at the end (their 1-2 kb contigs are pushed to the Bakta inputs): defer them whole while the master is down,
      # instead of redoing compare/reads_by_class on every 10 minute round.
      if [ "$h" != poplar ] && ! pm_up; then log "poplar master is down: $r ($h) deferred"; continue; fi
      if [ "$h" = local ] || [ "$h" = kbase ]; then cp "$s/done/$r/"* "$L/"; else rsync -a "$s/done/$r/" "$L/" || continue; fi
      gunzip -c "$L/$r.min1000.fa.gz" > "$L/$r.min1000.fa" &&
        "$PY" -I "$W/unbinned/reassembly/compare_reassembly.py" "$r" > "$L/$r.compare.log" 2>&1 &&
        { [ ! -e "$L/$r.contig_reads.tsv" ] || "$PY" -I "$W/unbinned/reassembly/reads_by_class.py" "$r" >> "$L/$r.compare.log" 2>&1; } ||
        { log "FAIL $r compare/reads (see $L/$r.compare.log)"; rm -f "$L/$r.min1000.fa"; continue; }
      rm -f "$L/$r.min1000.fa"
      rep=$("$PY" -c "import json;print(json.load(open('$REASM_OUT/reassembly_summary.json'))['$r']['reasm_ge2kb_identical_or_contained_pct_bp'])")
      awk -v x="$rep" 'BEGIN {exit !(x < 99)}' && log "WARN $r: only $rep% of >= 2 kb bp reproduce the KBase assembly"
      if [ "$h" != poplar ]; then
        rsync -a "$L/$r.1to2kb.fa" "poplar:$BIN/.${r}_reasm1to2kb.fna" &&
          timeout 60 ssh -o BatchMode=yes poplar "mv $BIN/.${r}_reasm1to2kb.fna $BIN/${r}_reasm1to2kb.fna" < /dev/null || { log "FAIL $r push to Bakta"; continue; }
        if [ "$h" = local ] || [ "$h" = kbase ]; then rm -rf "$s/done/$r/"*.gz; else timeout 60 ssh -o BatchMode=yes TF "rm -f ${s#*:}/done/$r/*.gz" < /dev/null; fi
      fi
      touch "$L/$r.collected"; log "collected $r from $h (>= 2 kb reproduced: $rep%)"
    done
  done
  n=$(ls "$L"/*.collected 2>/dev/null | wc -l)
  if [ "$n" -ge "$NTOT" ]; then
    if pm_up && timeout 60 ssh -o BatchMode=yes poplar "touch $BIN/ALL_INPUTS_SYNCED" < /dev/null; then log "ALL $n collected; Bakta inputs complete"; exit 0; fi
    log "ALL $n collected, but poplar is not reachable: ALL_INPUTS_SYNCED not written yet; retrying next round"
  fi
  sleep 600
done
