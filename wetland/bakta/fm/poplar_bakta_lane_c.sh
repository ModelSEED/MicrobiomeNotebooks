#!/usr/bin/env bash
# Poplar Bakta lane C for the wetland Bakta run (2026-12-16 ~2:15 PM CST). Andrew: "yes, double poplar's bakta jobs".
# Lane C (2026-12-18 ~7:15 AM CST): copy of lane B with MARGIN 20, own folder/lock/temp, started because lane B (MARGIN 60, env-only) found nothing past its margin and poplar fell to ~17 running threads; Andrew: "increase poplar jobs until it reaches our thread limit".
# The main driver (run_bakta_assemblies.sh 6 16; running since 2026-11-29, its current xargs pass since 12-12) has a
# fixed 6-job limit, and restarting it would kill jobs 3+ days in. This lane runs up to 6 more on poplar beside it,
# with the FM/TF lanes' protocol:
#   pick from the far end of the unstarted list, at least MARGIN unstarted assemblies past the main driver's frontier
#   (the last assembly it is running, in its glob order), preferring > BIG_MB assemblies (the FM and TF lanes take
#   only <= 200 MB ones); claim atomically (runs/<asm>.FM_CLAIMED with noclobber, shared with the FM/TF lanes); run
#   Bakta into this lane's own folder; then hand off: DONE, MODE, HOST are written first, then one rename into
#   runs/<asm> (same NFS mount), only if the main driver hasn't started that assembly itself (else conflict/).
# Same Bakta env, DB, flags and MODE=coding as the main driver; temp files in their own folder on /scratch.
# A new start needs: running < jobs_max (live knob in $W, default 6), MemAvailable >= mem_min_gb (400), and our
# running threads (max of 5 samples) + threads <= thread_cap (210, the cap while the Bakta exception applies).
# Touch $W/PAUSE to stop new starts; $W/STOP to exit once running jobs are handed off.
# Run (poplar): tmux new -d -s wetland_bakta_c 'bash /scratch1/afreiburger/wetland_bakta_asm/lane_c/poplar_bakta_lane_c.sh'
# Dry run: bash poplar_bakta_lane_b.sh --pick   (prints what it would pick, changes nothing)
set -uo pipefail
B=/scratch1/afreiburger/wetland_bakta_asm; W=$B/lane_c
E=/scratch1/afreiburger/tools/bakta_1.11.4; DB=/scratch/afreiburger/bakta_db_6.0_full; TMP=/scratch/afreiburger/bakta_tmp_lanec
JOBS=${JOBS:-6}; THREADS=${THREADS:-16}; MARGIN=${MARGIN:-20}; BIG_MB=${BIG_MB:-200}; MEM_MIN_GB=${MEM_MIN_GB:-400}
CAP=${CAP:-210}; NICE=${NICE:-10}
MODE=coding; SKIP="--skip-trna --skip-tmrna --skip-rrna --skip-ncrna --skip-ncrna-region --skip-crispr"
export PATH=$E/bin:$PATH NUMPY_MADVISE_HUGEPAGE=0
mkdir -p "$W/runs" "$W/logs" "$W/conflict" "$W/failed" "$TMP"
ev() { echo "[$(date '+%F %T %Z')] $*" >> "$W/events.log"; }
knob() { local v; v=$(grep -o -m1 "[0-9][0-9]*" "$W/$1" 2>/dev/null | head -1); echo "${v:-$2}"; }

pick() {   # "asm bytes" of the next assembly for this lane, or nothing
  local i=0 fi=0 a f; local -a un=()
  cd "$B" || return 1
  for f in inputs/*.fna; do
    [ -e "$f" ] || continue; a=${f#inputs/}; a=${a%.fna}; i=$((i + 1))
    [ -e "runs/$a.tmp" ] && fi=$i   # the main driver is running it: its frontier, in the same glob order
    { [ -e "runs/$a/DONE" ] || [ -e "runs/$a.tmp" ] || [ -e "logs/$a.stdout" ] || [ -e "runs/$a.FM_CLAIMED" ] \
      || [ -e "runs/$a.FAILED" ] || [ -e "$W/failed/$a" ]; } && continue
    un+=("$i $a $(stat -c %s "$f")")
  done
  [ ${#un[@]} -gt 0 ] || return 0
  printf '%s\n' "${un[@]}" | awk -v fi="$fi" -v m="$MARGIN" -v big=$((BIG_MB * 1000000)) '
    $1 > fi { n++; if (n > m) { last = $2 " " $3; if ($3 > big) lastbig = $2 " " $3 } }
    END { if (lastbig != "") print lastbig; else if (last != "") print last }'
}
claim() {
  { [ -e "$B/runs/$1/DONE" ] || [ -e "$B/runs/$1.tmp" ] || [ -e "$B/logs/$1.stdout" ]; } && return 3
  ( set -o noclobber; echo "POPLAR_C $(date '+%F %T')" > "$B/runs/$1.FM_CLAIMED" ) 2>/dev/null
}
ours() {   # our running threads: max of 5 samples, 1 s apart
  local m=0 k c
  for k in 1 2 3 4 5; do c=$(ps -u "$(id -un)" -L -o stat= | grep -c '^R'); [ "$c" -gt "$m" ] && m=$c; sleep 1; done
  echo "$m"
}

one() {
  local a=$1 f=$B/inputs/$1.fna t0 rc secs out=$W/runs/$1
  rm -rf "$out" "$out.tmp" "$TMP/$a"; mkdir -p "$TMP/$a"; t0=$(date +%s)
  nice -n "$NICE" bakta --db "$DB" --output "$out.tmp" --prefix "$a" --keep-contig-headers --meta --translation-table 11 \
    --threads "$(knob threads "$THREADS")" --skip-plot $SKIP --tmp-dir "$TMP/$a" "$f" > "$W/logs/$a.stdout" 2>&1
  rc=$?; rm -rf "$TMP/$a"; secs=$(( $(date +%s) - t0 ))
  if [ $rc -ne 0 ] || [ ! -s "$out.tmp/$a.tsv" ] || [ ! -s "$out.tmp/$a.json" ]; then
    { echo "rc=$rc"; tail -5 "$W/logs/$a.stdout"; } > "$W/failed/$a"; rm -f "$B/runs/$a.FM_CLAIMED"
    ev "FAILED $a rc=$rc after ${secs}s (claim released; left to the main driver)"; return
  fi
  echo "$secs" > "$out.tmp/DONE"; echo "$MODE" > "$out.tmp/MODE"; echo poplar_laneC > "$out.tmp/HOST"
  if [ -e "$B/runs/$a" ] || [ -e "$B/runs/$a.tmp" ] || [ -e "$B/logs/$a.stdout" ]; then
    mv "$out.tmp" "$W/conflict/$a"; rm -f "$B/runs/$a.FM_CLAIMED"; ev "CONFLICT $a: the main driver started it; result in conflict/"; return
  fi
  cp "$W/logs/$a.stdout" "$B/logs/$a.laneb.stdout"
  if mv -T "$out.tmp" "$B/runs/$a"; then
    rm -f "$B/runs/$a.FM_CLAIMED"; echo "[$(date '+%F %T')] DONE $a ${secs}s host=poplar_laneC" >> "$B/bakta_asm.events"
    ev "DONE $a ${secs}s -> runs/$a"
  else
    ev "WARN $a: rename into runs/ failed; result stays in $out.tmp (claim kept)"
  fi
}

[ "${1:-}" = --pick ] && { pick; exit; }
exec 9> "$W/driver.lock"; flock -n 9 || { echo "another lane C driver is running"; exit 1; }
[ "$(bakta --version 2>&1 | tail -1)" = "bakta 1.11.4" ] || { ev "FAIL wrong bakta"; exit 1; }
for c in "$B"/runs/*.FM_CLAIMED; do   # our claims from an earlier driver: release unless that Bakta still runs
  [ -e "$c" ] && grep -q '^POPLAR_C' "$c" 2>/dev/null || continue; a=$(basename "$c" .FM_CLAIMED)
  if pgrep -u "$(id -un)" -f -- "--prefix $a " > /dev/null; then ev "WARN $a: Bakta from an earlier lane C driver still runs; claim kept (hand off by hand)"
  else rm -f "$c"; ev "released stale claim $a"; fi
done
ev "START lane C jobs=$(knob jobs_max "$JOBS") threads=$(knob threads "$THREADS") margin=$MARGIN big_mb=$BIG_MB mem_min_gb=$(knob mem_min_gb "$MEM_MIN_GB") thread_cap=$(knob thread_cap "$CAP")"
declare -A RUN=(); WAITED=""
while :; do
  for a in "${!RUN[@]}"; do kill -0 "${RUN[$a]}" 2>/dev/null || unset "RUN[$a]"; done
  [ -e "$W/STOP" ] && { ev "STOP file: exits after running jobs (${!RUN[*]})"; break; }
  if [ -e "$W/PAUSE" ] || [ "${#RUN[@]}" -ge "$(knob jobs_max "$JOBS")" ]; then sleep 60; continue; fi
  av=$(awk '/MemAvailable/ {printf "%d", $2 / 1048576}' /proc/meminfo); th=$(ours)
  mm=$(knob mem_min_gb "$MEM_MIN_GB"); cp_=$(knob thread_cap "$CAP"); t=$(knob threads "$THREADS")
  if [ "$av" -lt "$mm" ] || [ $((th + t)) -gt "$cp_" ]; then
    w="mem ${av} GB (min $mm), our running threads $th + $t > cap $cp_?"
    [ "$WAITED" = gate ] || ev "waiting: $w"; WAITED=gate; sleep 120; continue
  fi
  sel=$(pick) || { sleep 300; continue; }
  [ -n "$sel" ] || { [ "$WAITED" = pick ] || ev "no pick (nothing past the margin)"; WAITED=pick; sleep 900; continue; }
  read -r a s <<< "$sel"
  claim "$a" || { ev "claim refused for $a"; sleep 30; continue; }
  WAITED=""; ev "START $a ($((s / 1000000)) MB; MemAvailable $av GB; our running threads $th)"
  one "$a" & RUN[$a]=$!
  sleep 90
done
wait
ev "EXIT"
