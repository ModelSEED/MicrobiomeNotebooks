#!/bin/bash
# autoslots_weekend_wrap.sh (poplar, tmux reasm_autoslots; 2026-12-11, Documents session). Andrew, ~10:40 AM CST Fri 12-11:
# "increase poplar's jobs to 12 instead of 4, it's undersubscribed this weekend".
# Until UNTIL (default Mon 2026-12-14 7:00 AM CST) it runs reasm_autoslots.sh in floor mode. 11:05 AM CST, Andrew: "keep
# increase assembling jobs on poplar until we reach at least 160 threads on poplar": one slot more every 10 min while the
# mean of our running threads is under FLOOR 160 (and 400 GB stay available), one fewer while it is over HIGH 220, up to
# MAX 20 slots. Valve (the Documents session's choice): one slot fewer, for new starts only, while our running threads
# exceed CAP 300 of poplar's 336. MIN 4. Then it sets cpu_slots back to 8 and the kbsteal driver's jobs_max back to 9 (runs
# holding slots 8-11 finish on their own) and hands over to autoslots_bakta_wrap.sh (210 while Bakta runs, then 160; MAX 8).
# Stop: touch $D/STOP_AUTOSLOTS (as for the other wrappers; then nothing is handed over).
D=/scratch1/afreiburger/wetland_reasm1k; K=/scratch1/afreiburger/wetland_reasm1k_kbsteal; cd "$D" || exit 1
UNTIL=${UNTIL:-$(date -d "2026-12-14 07:00" +%s)}
lg() { echo "[$(date '+%F %T %Z')] weekend: $*" >> "$D/autoslots.log"; }
put() { echo "$2" > "$1.new" && mv "$1.new" "$1"; }
rm -f "$D/STOP_AUTOSLOTS"
lg "start: FLOOR 160 HIGH 220 CAP 300 MIN 4 MAX 20 MEM_MIN_GB 400 RAISE_GAP 600 until $(date -d @"$UNTIL" '+%F %T %Z') (Andrew: at least 160 threads)"
CAP=300 FLOOR=160 HIGH=220 MIN=4 MAX=20 MEM_MIN_GB=400 RAISE_GAP=600 nice -n 10 bash "$D/reasm_autoslots.sh" &
A=$!
while kill -0 $A 2>/dev/null && [ "$(date +%s)" -lt "$UNTIL" ]; do sleep 120; done
if kill -0 $A 2>/dev/null; then
  touch "$D/STOP_AUTOSLOTS"; wait $A; rm -f "$D/STOP_AUTOSLOTS"
  put "$D/cpu_slots" 8; put "$K/jobs_max" 9
  lg "window over: cpu_slots 8, kbsteal jobs_max 9; handing over to autoslots_bakta_wrap.sh (210 while Bakta runs, then 160)"
  exec bash "$D/autoslots_bakta_wrap.sh"
fi
lg "autoscaler stopped (STOP_AUTOSLOTS) inside the weekend window; nothing handed over"
