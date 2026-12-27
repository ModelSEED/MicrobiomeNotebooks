#!/bin/bash
# Claim guard for poplar's wetland Bakta run (2026-12-20 ~12:10 PM CST, Andrew: "maximize [poplar's] jobs right now").
# Installed as the env's bin/bakta (the real entry point is bin/bakta.real). The main driver (run_bakta_assemblies.sh)
# does not look at runs/<asm>.FM_CLAIMED, so it re-ran assemblies that a lane (FM, TF, poplar B/C) was already running.
# For a main-driver call (--output $B/runs/<asm>.tmp) on a claimed assembly this exits at once without output: the
# driver logs a failed attempt and moves on (it retries next pass only if no DONE exists by then). All other calls
# (lanes, --version) go straight to the real Bakta.
REAL="$(dirname "$0")/bakta.real"; B=/scratch1/afreiburger/wetland_bakta_asm
out=""; prev=""
for x in "$@"; do [ "$prev" = --output ] && out=$x; prev=$x; done
case "$out" in
  "$B"/runs/*.tmp)
    a=$(basename "$out" .tmp)
    if [ -e "$B/runs/$a.FM_CLAIMED" ]; then
      echo "[$(date '+%F %T')] GUARD skipped $a for the main driver: claimed ($(cut -d' ' -f1 "$B/runs/$a.FM_CLAIMED"))" >> "$B/claim_guard.events"
      rm -f "$B/logs/$a.stdout"; exit 0
    fi ;;
esac
exec "$REAL" "$@"
