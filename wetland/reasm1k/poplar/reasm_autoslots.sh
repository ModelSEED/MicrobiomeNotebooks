#!/bin/bash
# reasm_autoslots.sh (runs ON poplar, tmux reasm_autoslots; Documents session, 2026-12-05, Andrew: "increase the number
# of concurrent jobs ... to ensure that we are always using our limited allotment of poplar's threads").
# Sets the shared CPU-slot file of the wetland re-assembly drivers (wetland_main/big/rescue and the kbsteal driver) from
# our measured running threads, so our total stays near, not over, the 160-thread cap (~/Documents/CLAUDE.md):
#   every 3 min: 3 samples of our running (R-state) threads, 20 s apart; M = the max, A = the mean.
#   M > CAP            -> slots - 1 (not below MIN); running jobs keep their slots, so this only stops new starts.
#   M + STEP <= TARGET -> slots + 1 (not above MAX), at most once per RAISE_GAP s (a new MEGAHIT needs time to ramp up).
# Floor mode (FLOOR > 0; 2026-12-11, Andrew: "keep increase assembling jobs on poplar until we reach at least 160 threads
# on poplar"): the TARGET rule is replaced by
#   A < FLOOR, M + STEP <= CAP, MemAvailable >= MEM_MIN_GB -> slots + 1 (not above MAX), at most once per RAISE_GAP s;
#   A > HIGH (default FLOOR + 60)                          -> slots - 1 (not below MIN), at most once per RAISE_GAP s.
# Stop: touch $D/STOP_AUTOSLOTS (the slot value is left as it is).
D=/scratch1/afreiburger/wetland_reasm1k; F=$D/cpu_slots; LOG=$D/autoslots.log
CAP=${CAP:-160}; TARGET=${TARGET:-148}; STEP=${STEP:-24}; MIN=${MIN:-2}; MAX=${MAX:-8}; RAISE_GAP=${RAISE_GAP:-900}
FLOOR=${FLOOR:-0}; HIGH=${HIGH:-$((FLOOR + 60))}; MEM_MIN_GB=${MEM_MIN_GB:-0}
last_raise=0
lg() { echo "[$(date '+%F %T %Z')] $*" >> "$LOG"; }
lg "start CAP $CAP TARGET $TARGET STEP $STEP MIN $MIN MAX $MAX RAISE_GAP $RAISE_GAP FLOOR $FLOOR HIGH $HIGH MEM_MIN_GB $MEM_MIN_GB"
while [ ! -e "$D/STOP_AUTOSLOTS" ]; do
  M=0; T=0; detail=""
  for i in 1 2 3; do
    out=$(ps -L -u afreiburger -o stat=,comm= 2>/dev/null | awk '$1 ~ /^R/ {n++; c[$2]++} END {printf "%d", n; for (k in c) if (c[k]>=8) printf " %s=%d", k, c[k]}')
    n=${out%% *}; [[ $n =~ ^[0-9]+$ ]] || n=0
    T=$((T + n))
    [ "$n" -gt "$M" ] && { M=$n; detail=$out; }
    [ $i -lt 3 ] && sleep 20
  done
  A=$((T / 3)); mem=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)
  s=$(cat "$F" 2>/dev/null); [[ $s =~ ^[0-9]+$ ]] || s=2
  new=$s; now=$(date +%s)
  if [ "$M" -gt "$CAP" ] && [ "$s" -gt "$MIN" ]; then new=$((s - 1))
  elif [ "$FLOOR" -gt 0 ]; then
    if [ "$A" -lt "$FLOOR" ] && [ $((M + STEP)) -le "$CAP" ] && [ "$s" -lt "$MAX" ] && [ "$mem" -ge "$MEM_MIN_GB" ] \
       && [ $((now - last_raise)) -ge "$RAISE_GAP" ]; then new=$((s + 1)); last_raise=$now
    elif [ "$A" -gt "$HIGH" ] && [ "$s" -gt "$MIN" ] && [ $((now - last_raise)) -ge "$RAISE_GAP" ]; then new=$((s - 1)); last_raise=$now
    fi
  elif [ $((M + STEP)) -le "$TARGET" ] && [ "$s" -lt "$MAX" ] && [ $((now - last_raise)) -ge "$RAISE_GAP" ]; then new=$((s + 1)); last_raise=$now
  fi
  info="max running threads $M, mean $A, ${mem} GB available: $detail"
  if [ "$new" != "$s" ]; then echo "$new" > "$F.new" && mv "$F.new" "$F"; lg "slots $s -> $new ($info)"
  else lg "slots $s ($info)"; fi
  sleep 120
done
lg "STOP_AUTOSLOTS present: exiting (slots left at $(cat $F))"
