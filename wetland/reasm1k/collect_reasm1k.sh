#!/usr/bin/env bash
# Workstation collector for reasm1k_driver.sh (poplar, TF, workstation). Every 10 min, per newly finished sample:
# pull done/<run>/ into ~/gtdbtk_kbase/reasm/, check that the 1 kb assembly reproduces the KBase one and class its
# contigs (unbinned/reassembly/compare_reassembly.py), compute the read shares per class (reads_by_class.py), and for
# samples assembled off poplar send the 1-2 kb contigs to the poplar Bakta inputs (coding mode). Results:
# wetland/reasm1k/results/{reproduction,reads}.json (REASM_OUT). When all 777 samples are in (the 4 pilots were done
# by hand), drops ALL_INPUTS_SYNCED in the Bakta inputs so that run can finish.
# Usage: setsid nohup bash collect_reasm1k.sh > ~/gtdbtk_kbase/reasm1k_collect.log 2>&1 < /dev/null &
set -uo pipefail
L=$HOME/gtdbtk_kbase/reasm; W=$HOME/Documents/MicrobiomeNotebooks/wetland
export REASM_OUT=$W/reasm1k/results; mkdir -p "$L" "$REASM_OUT"
PY=$HOME/Documents/py_venv/bin/python; BIN=/scratch1/afreiburger/wetland_bakta_asm/inputs
declare -A SRC=([poplar]="poplar:/scratch1/afreiburger/wetland_reasm1k" [tf]="TF:tf_runs/wetland_reasm1k" [local]="$HOME/gtdbtk_kbase/reasm1k_work")
NTOT=$(cat "$HOME"/gtdbtk_kbase/reasm1k_list_*.tsv | wc -l)
log() { echo "[$(date '+%F %T')] $*"; }
while :; do
  for h in poplar tf local; do
    s=${SRC[$h]}
    if [ "$h" = local ]; then runs=$(ls "$s"/done/*/DONE 2>/dev/null)
    else runs=$(timeout 120 ssh -o BatchMode=yes "${s%%:*}" "ls ${s#*:}/done/*/DONE 2>/dev/null" < /dev/null); fi
    for r in $(echo "$runs" | awk -F/ 'NF > 1 {print $(NF-1)}'); do
      [ -e "$L/$r.collected" ] && continue
      if [ "$h" = local ]; then cp "$s/done/$r/"* "$L/"; else rsync -a "$s/done/$r/" "$L/" || continue; fi
      gunzip -c "$L/$r.min1000.fa.gz" > "$L/$r.min1000.fa" &&
        "$PY" -I "$W/unbinned/reassembly/compare_reassembly.py" "$r" > "$L/$r.compare.log" 2>&1 &&
        "$PY" -I "$W/unbinned/reassembly/reads_by_class.py" "$r" >> "$L/$r.compare.log" 2>&1 ||
        { log "FAIL $r compare/reads (see $L/$r.compare.log)"; rm -f "$L/$r.min1000.fa"; continue; }
      rm -f "$L/$r.min1000.fa"
      rep=$("$PY" -c "import json;print(json.load(open('$REASM_OUT/reassembly_summary.json'))['$r']['reasm_ge2kb_identical_or_contained_pct_bp'])")
      awk -v x="$rep" 'BEGIN {exit !(x < 99)}' && log "WARN $r: only $rep% of >= 2 kb bp reproduce the KBase assembly"
      if [ "$h" != poplar ]; then
        rsync -a "$L/$r.1to2kb.fa" "poplar:$BIN/.${r}_reasm1to2kb.fna" &&
          timeout 60 ssh -o BatchMode=yes poplar "mv $BIN/.${r}_reasm1to2kb.fna $BIN/${r}_reasm1to2kb.fna" < /dev/null || { log "FAIL $r push to Bakta"; continue; }
        if [ "$h" = local ]; then rm -rf "$s/done/$r/"*.gz; else timeout 60 ssh -o BatchMode=yes TF "rm -f ${s#*:}/done/$r/*.gz" < /dev/null; fi
      fi
      touch "$L/$r.collected"; log "collected $r from $h (>= 2 kb reproduced: $rep%)"
    done
  done
  n=$(ls "$L"/*.collected 2>/dev/null | wc -l)
  if [ "$n" -ge "$NTOT" ]; then
    timeout 60 ssh -o BatchMode=yes poplar "touch $BIN/ALL_INPUTS_SYNCED" < /dev/null && log "ALL $n collected; Bakta inputs complete"; exit 0
  fi
  sleep 600
done
