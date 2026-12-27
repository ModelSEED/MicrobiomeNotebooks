#!/usr/bin/env bash
# kbsteal_driver.sh (poplar): wetland 1 kb runs taken back from the KBase queue (steal.py on FM, 2026-12-03, Andrew: "have
# poplar keep pulling jobs from the KBase queue as it finishes wetlands assemblies"). ENA refuses poplar's connections
# (2026-12-03 evening), so the reads come from KBase: the run's interleaved read library (Shock node, md5-checked;
# 65 MB/s from poplar), fetched with poplar's own ~/.kbase/token (never on the command line). Then local_asm.sh
# (MEGAHIT 1.2.9 --12, --min-contig-len 1000; map_reads.sh = minimap2 2.28 -x sr counting) inside the shared CPU-slot
# pool of the reasm1k drivers (slot_take below is reasm1k_driver.sh's). Output: done/<run>/ (symlink to the main
# driver's done/, collector source "poplar"); the 1-2 kb contigs also go to BAKTA_IN like the main driver's.
# QUEUE (appended by steal.py): run, ENA read_count, shock url, node id, md5. Polled every minute; up to JOBS runs in
# flight (downloading or waiting for a slot or assembling). Skipped: done, FAILED with 2 attempts, work/<run>/GIVEUP.
# Env: B TMPROOT JOBS THREADS MEM MH MM2 SLOT_DIR SLOT_FILE BAKTA_IN LOCK. Stop: touch $B/STOP.
# 2026-12-11 (Documents session; Andrew: "increase the megahit jobs on poplar now that the machine is undersubscribed"):
# - JOBS is re-read every minute from $B/jobs_max when that file holds a number, so it changes without a restart.
# - The lock ($LOCK, default $B/driver_loop.lock) is held by this loop only: runs are started with fd 9 closed, so a
#   stopped loop frees it at once, while its runs go on. (The pre-12-11 driver held driver.lock until its last run ended.)
# - Each run is started under setsid, in its own session, so stopping this loop's tmux session does not kill it.
set -uo pipefail
QUEUE=$1
: "${B:?}" "${MH:?}" "${MM2:?}"; JOBS=${JOBS:-4}; THREADS=${THREADS:-24}; MEM=${MEM:-200000000000}
BAKTA_IN=${BAKTA_IN:-}; SLOT_DIR=${SLOT_DIR:-}; SLOT_FILE=${SLOT_FILE:-$SLOT_DIR/cpu_slots}
mkdir -p "$B/work" "$B/active"
export B THREADS MEM MH MM2 BAKTA_IN SLOT_DIR SLOT_FILE
ev() { echo "[$(date '+%F %T')] $*" >> "$B/events.log"; }; export -f ev
LOCK=${LOCK:-$B/driver_loop.lock}
exec 9> "$LOCK"; flock -n 9 || { echo "another driver is running ($LOCK)"; exit 1; }

# CPU slots (2026-12-03, Documents session): our jobs on poplar may use at most 160 threads (~/Documents/CLAUDE.md), and
# the Bakta/DIAMOND run there already keeps ~75 busy. Downloads take most of a sample's time, so JOBS samples still
# download at once, but MEGAHIT and minimap2 (THREADS each) run in at most as many samples as $SLOT_FILE says (read at
# every wait, so it can be changed without a restart; drivers that share SLOT_DIR share the slots). The slot is a flock
# on fd 7, held by the sample's process and inherited by MEGAHIT and minimap2. SLOT_DIR unset: no limit beyond JOBS.
slot_take() {   # run
  local r=$1 i n waited=0
  [ -n "$SLOT_DIR" ] || return 0
  mkdir -p "$SLOT_DIR"
  while :; do
    n=$(cat "$SLOT_FILE" 2>/dev/null); [[ $n =~ ^[0-9]+$ ]] || n=3
    for ((i = 0; i < n; i++)); do
      exec 7> "$SLOT_DIR/slot.$i"
      if flock -n 7; then [ "$waited" -eq 1 ] && ev "SLOT $r"; return 0; fi
      exec 7>&-
    done
    [ "$waited" -eq 0 ] && { ev "WAIT_SLOT $r ($n slots busy)"; waited=1; }
    sleep "${SLOT_POLL:-60}"
  done
}
export -f slot_take

kb_one() {   # run nreads url node md5
  local r=$1 nreads=$2 url=$3 node=$4 md5=$5 w rc
  w=$B/work/$r
  [ -e "$B/done/$r/DONE" ] && return 0
  mkdir -p "$w"; cd "$w" || return 1
  if [ ! -e READS_OK ]; then
    until [ "$(df --output=avail -B1 "$B" | tail -1)" -gt 300000000000 ]; do sleep 600; done
    if curl -s -f --retry 5 --retry-delay 30 --connect-timeout 60 -m 21600 \
            -H @<(printf 'Authorization: OAuth %s\n' "$(cat ~/.kbase/token)") \
            -o reads.inter.fastq.gz.part "$url/node/$node?download_raw" &&
       [ "$(md5sum < reads.inter.fastq.gz.part | cut -d' ' -f1)" = "$md5" ]; then
      mv reads.inter.fastq.gz.part reads.inter.fastq.gz; touch READS_OK
      ev "READS $r ($(stat -c %s reads.inter.fastq.gz) B from KBase)"
    else
      rm -f reads.inter.fastq.gz.part; echo "attempt download KBase node $node" >> FAILED; ev "FAIL $r download"; return 1
    fi
  fi
  slot_take "$r"
  RUN=$r READS=$w/reads.inter.fastq.gz NREADS=$nreads W=$w DONE_PARENT=$B/done HOST=poplar MAPSH=$B/map_reads.sh \
    bash "$B/local_asm.sh"
  rc=$?
  [ -n "$SLOT_DIR" ] && exec 7>&-
  if [ $rc -ne 0 ]; then echo "attempt local_asm rc=$rc" >> FAILED; ev "FAIL $r local_asm rc=$rc"; return 1; fi
  if [ -n "$BAKTA_IN" ]; then
    cp "$B/done/$r/$r.1to2kb.fa" "$BAKTA_IN/.${r}_reasm1to2kb.fna" && mv "$BAKTA_IN/.${r}_reasm1to2kb.fna" "$BAKTA_IN/${r}_reasm1to2kb.fna"
  fi
  cd "$B"; rm -rf "$w"; ev "DONE $r"
}
export -f kb_one

jobs_now() { local j; j=$(cat "$B/jobs_max" 2>/dev/null); [[ $j =~ ^[0-9]+$ ]] && echo "$j" || echo "$JOBS"; }
ev "START kbsteal (KBase reads) loop $(hostname -s) jobs=$(jobs_now) threads=$THREADS queue=$QUEUE lock=$LOCK"
while [ ! -e "$B/STOP" ]; do
  for f in "$B"/active/*; do [ -e "$f" ] || continue; kill -0 "$(cat "$f")" 2> /dev/null || rm -f "$f"; done
  n=$(ls "$B/active" | wc -l); J=$(jobs_now)
  while IFS=$'\t' read -r r nreads url node md5; do
    [ "$n" -ge "$J" ] && break
    [ -n "$r" ] || continue
    { [ -e "$B/done/$r/DONE" ] || [ -e "$B/active/$r" ] || [ -e "$B/work/$r/GIVEUP" ]; } && continue
    [ -e "$B/work/$r/FAILED" ] && [ "$(grep -c ^attempt "$B/work/$r/FAILED")" -ge 2 ] && continue
    setsid bash -c 'kb_one "$@"' kb_one "$r" "$nreads" "$url" "$node" "$md5" < /dev/null 9>&- &
    echo $! > "$B/active/$r"; n=$(( n + 1 ))
  done < "$QUEUE"
  sleep 60
done
ev "kbsteal loop stopped (STOP); runs in flight finish on their own"
exec 9>&-   # free the loop lock now; the runs need no parent
wait
