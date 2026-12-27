#!/bin/bash
# fm_diskguard.sh -- runs ON FM (2026-12-13): protects FM's root disk (/) from the wetland kbsteal MEGAHIT runs.
# Why: on 12-13 at 12:28 PM CST four 18-Gbp kbsteal assemblies in ~/gtdbtk_kbase/reasm1k_kbsteal/work (on /) filled the root disk;
# one wetland run (SRR10968224) failed on ENOSPC and the prFBA step-8 lane died with it.
# Same idea as fm_memguard.sh: it PAUSES (SIGSTOP), never kills. A paused run keeps its files and its attempt count; it simply waits.
# v2 (16:58 CST): plans ahead instead of reacting at a low-water mark. A run's work folder grows to about PEAK = 8 x its reads file
# (measured 12-13: an 18-Gbp run, 8.9 GB of reads, holds 43 GB at k=59 of 141 and adds ~5 GB of intermediate contigs per k-step,
# so ~70 GB at its peak), so "need" = sum over running runs of (PEAK - current size) is what they will still write.
#   pause : / free - need < PAUSE_GB  -> stop the NEWEST running run (its whole megahit process tree), one at a time, 60 s apart;
#           the OLDEST running run always keeps going (it frees its folder when steal.py collects it), except below HARD_GB free.
#   resume: oldest paused run p, when / free - need - (PEAK_p - size_p) >= PAUSE_GB + 5  (120 s apart).
#   stuck : all our runs paused, none mapping, and none fits for 30 min -> one STUCK line in events.log + flag file; nothing is resumed into a full disk.
# It never resumes a megahit_core pid that fm_memguard.sh paused (its list: reasm1k_work/.memguard_paused).
# Testing: source it with DG_LIB=1 to get the functions without the loop; AVAIL_FILE overrides the free-space reading.
PAUSE_GB=${PAUSE_GB:-25}; HARD_GB=${HARD_GB:-10}; PEAK_X=${PEAK_X:-8}; PEAK_MIN_GB=${PEAK_MIN_GB:-30}
WORK=${WORK:-$HOME/gtdbtk_kbase/reasm1k_kbsteal/work}; DFPATH=${DFPATH:-/}
STATE=${STATE:-$HOME/gtdbtk_kbase/reasm1k_work}; LOG=$STATE/diskguard.log; STK=$STATE/.diskguard_paused
MEMSTK=${MEMSTK:-$HOME/gtdbtk_kbase/reasm1k_work/.memguard_paused}
EV=${EV:-$HOME/gtdbtk_kbase/reasm1k_kbsteal/events.log}; FLAG=${FLAG:-$HOME/gtdbtk_kbase/reasm1k_kbsteal/DISKGUARD_STUCK}
log() { echo "[$(date '+%F %T')] $*" >> "$LOG"; }
evl() { echo "[$(date '+%F %T %Z')] DISKGUARD $*" >> "$EV"; log "$*"; }
avail() { if [ -n "$AVAIL_FILE" ]; then cat "$AVAIL_FILE"; else df -B1G --output=avail "$DFPATH" | tail -1 | tr -d ' '; fi; }
tree() { local p=$1 c; echo "$p"; for c in $(pgrep -P "$p"); do tree "$c"; done; }
# "birth_epoch run wrapper_pid size_gb rem_gb" for each megahit wrapper of ours, oldest first
runs() {
  local p r sz rd pk
  for p in $(pgrep -f "[b]in/megahit --12 $WORK/"); do
    r=$(tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null | grep -o "$WORK/[^/ ]*" | head -1); r=${r##*/}
    [ -n "$r" ] || continue
    sz=$(du -s -B1G "$WORK/$r" 2>/dev/null | cut -f1); rd=$(stat -c %s "$WORK/$r/reads.inter.fastq.gz" 2>/dev/null || echo 0)
    pk=$(( rd * PEAK_X / 1073741824 )); [ "$pk" -lt "$PEAK_MIN_GB" ] && pk=$PEAK_MIN_GB
    echo "$(stat -c %W "$WORK/$r" 2>/dev/null || echo 0) $r $p ${sz:-0} $(( pk > ${sz:-0} ? pk - ${sz:-0} : 0 ))"
  done | sort -n
}
is_paused() { grep -q "^$1 " "$STK" 2>/dev/null; }
pause_run() {   # $1 run  $2 wrapper pid  $3 reason
  local q
  kill -STOP "$2" 2>/dev/null || return 1        # the wrapper first, so it cannot start the next k-step
  for q in $(tree "$2" | tail -n +2); do kill -STOP "$q" 2>/dev/null; done
  echo "$1 $2 $(date +%s)" >> "$STK"; evl "$3: paused $1 (megahit pid $2; files kept, resumes when / has room)"
}
resume_run() {  # $1 run  $2 wrapper pid  $3 reason
  local q
  for q in $(tree "$2" | tail -n +2 | sort -rn); do
    grep -qx "$q" "$MEMSTK" 2>/dev/null && continue  # paused by fm_memguard: leave it to that guard
    kill -CONT "$q" 2>/dev/null
  done
  kill -CONT "$2" 2>/dev/null
  sed -i "/^$1 /d" "$STK"; evl "$3: resumed $1 (megahit pid $2)"
}
loop() {
  touch "$STK"; local low=0 stuck=0 a x need r p t
  log "guard v2 started (pause newest run while / free - projected need < ${PAUSE_GB} GB, peak = ${PEAK_X} x reads (>= ${PEAK_MIN_GB} GB); oldest keeps running unless < ${HARD_GB} GB free; resume oldest paused when it fits with ${PAUSE_GB}+5 GB to spare)"
  while true; do
    a=$(avail); [[ $a =~ ^[0-9]+$ ]] || { sleep 20; continue; }
    while read -r r p t; do [ -n "$p" ] && ! kill -0 "$p" 2>/dev/null && sed -i "/^$r /d" "$STK" && log "$r (pid $p) is gone; dropped from the paused list"; done < <(cat "$STK")
    mapfile -t ALL < <(runs)
    RUN=(); need=0
    for x in "${ALL[@]}"; do set -- $x; is_paused "$2" || { RUN+=("$2 $3 $4 $5"); need=$((need + $5)); }; done
    if [ $((a - need)) -lt "$PAUSE_GB" ]; then low=$((low + 1)); else low=0; fi
    if [ "$a" -lt "$HARD_GB" ] && [ "${#RUN[@]}" -gt 0 ]; then
      for x in "${RUN[@]}"; do set -- $x; pause_run "$1" "$2" "/ has ${a} GB free (< ${HARD_GB} GB hard floor)"; done
      low=0; sleep 60; continue
    elif [ "$low" -ge 2 ] && [ "${#RUN[@]}" -gt 1 ]; then
      set -- ${RUN[-1]}; pause_run "$1" "$2" "/ has ${a} GB free, running runs still need ~${need} GB"
      low=0; sleep 60; continue
    fi
    if [ -s "$STK" ]; then
      for x in "${ALL[@]}"; do
        set -- $x; is_paused "$2" || continue
        if [ $((a - need - $5)) -ge $((PAUSE_GB + 5)) ]; then
          resume_run "$2" "$3" "/ has ${a} GB free, running runs need ~${need} GB and $2 ~${5} GB"; stuck=0; rm -f "$FLAG"; sleep 120
        elif [ "${#RUN[@]}" -eq 0 ] && [ "$(pgrep -af "$WORK/" | grep -vc megahit)" -eq 0 ]; then   # a run that is mapping is still progressing
          stuck=$((stuck + 1))
          [ "$stuck" -eq "${STUCK_POLLS:-90}" ] && { evl "STUCK: every run is paused and none fits (/ has ${a} GB free, $2 needs ~${5} GB more). Free space on / or give a run back to KBase."; date > "$FLAG"; }
        fi
        break                                       # only the oldest paused run is considered
      done
    fi
    sleep 20
  done
}
[ -n "$DG_LIB" ] || loop
