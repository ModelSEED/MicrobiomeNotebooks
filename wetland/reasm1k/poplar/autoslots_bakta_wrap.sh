#!/bin/bash
# autoslots_bakta_wrap.sh (poplar, tmux reasm_autoslots; 2026-12-07, Job-status session at prfba-8e's request).
# Runs reasm_autoslots.sh with the cap of the ~/Documents/CLAUDE.md temporary exception (Andrew, 2026-12-05 ~6:50 PM CST:
# "go to 4 and raise the cap": about 210 busy threads and 4 slots while the wetland Bakta run is running), then, once
# run_bakta_assemblies.sh has ended, restarts it with the normal cap (160 threads, the script's defaults).
D=/scratch1/afreiburger/wetland_reasm1k; cd "$D" || exit 1
lg() { echo "[$(date '+%F %T %Z')] wrap: $*" >> "$D/autoslots.log"; }
rm -f "$D/STOP_AUTOSLOTS"
lg "Bakta running: CAP 210 TARGET 198 MIN 4 MAX 8 (CLAUDE.md temporary exception)"
CAP=210 TARGET=198 MIN=4 MAX=8 nice -n 10 bash "$D/reasm_autoslots.sh" &
A=$!
while kill -0 $A 2>/dev/null && pgrep -u afreiburger -f "[r]un_bakta_assemblies.sh" >/dev/null; do sleep 300; done
if kill -0 $A 2>/dev/null; then                 # Bakta ended (not a manual STOP): back to the 160 cap
  touch "$D/STOP_AUTOSLOTS"; wait $A; rm -f "$D/STOP_AUTOSLOTS"
  lg "run_bakta_assemblies.sh has ended: back to the normal cap (CAP 160 TARGET 148 MIN 2)"
  exec nice -n 10 bash "$D/reasm_autoslots.sh"
fi
lg "autoscaler stopped (STOP_AUTOSLOTS) while Bakta was still running"
