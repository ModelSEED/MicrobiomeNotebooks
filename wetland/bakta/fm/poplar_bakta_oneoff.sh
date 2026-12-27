#!/usr/bin/env bash
# One-off poplar Bakta runner (2026-12-20 ~12:10 PM CST, Andrew: "given that poplar is so empty, maximize it's jobs right
# now"). Runs the named assemblies at once with lane B's protocol (claim runs/<asm>.FM_CLAIMED, run into lane_b/runs,
# hand off into runs/<asm> with DONE/MODE/HOST first), for unstarted assemblies the lanes' margin rule never picks.
# Run (poplar): tmux new -d -s wetland_bakta_oneoff 'bash .../lane_b/poplar_bakta_oneoff.sh ASM1 ASM2 ...'
set -uo pipefail
B=/scratch1/afreiburger/wetland_bakta_asm; W=$B/lane_b
E=/scratch1/afreiburger/tools/bakta_1.11.4; DB=/scratch/afreiburger/bakta_db_6.0_full; TMP=/scratch/afreiburger/bakta_tmp_laneb
THREADS=16; NICE=10; MODE=coding; SKIP="--skip-trna --skip-tmrna --skip-rrna --skip-ncrna --skip-ncrna-region --skip-crispr"
export PATH=$E/bin:$PATH NUMPY_MADVISE_HUGEPAGE=0
ev() { echo "[$(date '+%F %T %Z')] ONEOFF $*" >> "$W/events.log"; }
claim() {
  { [ -e "$B/runs/$1/DONE" ] || [ -e "$B/runs/$1.tmp" ] || [ -e "$B/logs/$1.stdout" ]; } && return 3
  ( set -o noclobber; echo "POPLAR_B $(date '+%F %T') oneoff" > "$B/runs/$1.FM_CLAIMED" ) 2>/dev/null
}
one() {
  local a=$1 f=$B/inputs/$1.fna t0 rc secs out=$W/runs/$1
  rm -rf "$out" "$out.tmp" "$TMP/$a"; mkdir -p "$TMP/$a"; t0=$(date +%s)
  nice -n "$NICE" bakta --db "$DB" --output "$out.tmp" --prefix "$a" --keep-contig-headers --meta --translation-table 11 \
    --threads "$THREADS" --skip-plot $SKIP --tmp-dir "$TMP/$a" "$f" > "$W/logs/$a.stdout" 2>&1
  rc=$?; rm -rf "$TMP/$a"; secs=$(( $(date +%s) - t0 ))
  if [ $rc -ne 0 ] || [ ! -s "$out.tmp/$a.tsv" ] || [ ! -s "$out.tmp/$a.json" ]; then
    { echo "rc=$rc"; tail -5 "$W/logs/$a.stdout"; } > "$W/failed/$a"; rm -f "$B/runs/$a.FM_CLAIMED"; ev "FAILED $a rc=$rc after ${secs}s"; return; fi
  echo "$secs" > "$out.tmp/DONE"; echo "$MODE" > "$out.tmp/MODE"; echo poplar_laneB > "$out.tmp/HOST"
  if [ -e "$B/runs/$a" ] || [ -e "$B/runs/$a.tmp" ] || [ -e "$B/logs/$a.stdout" ]; then
    mv "$out.tmp" "$W/conflict/$a"; rm -f "$B/runs/$a.FM_CLAIMED"; ev "CONFLICT $a: main driver has it; result in conflict/"; return; fi
  cp "$W/logs/$a.stdout" "$B/logs/$a.laneb.stdout"
  if mv -T "$out.tmp" "$B/runs/$a"; then
    rm -f "$B/runs/$a.FM_CLAIMED" "$B/runs/$a.FAILED"; echo "[$(date '+%F %T')] DONE $a ${secs}s host=poplar_laneB" >> "$B/bakta_asm.events"; ev "DONE $a ${secs}s"
  else ev "WARN $a: rename failed; result in $out.tmp"; fi
}
for a in "$@"; do
  if claim "$a"; then ev "START $a ($(( $(stat -c %s "$B/inputs/$a.fna") / 1000000 )) MB)"; one "$a" & sleep 20
  else ev "skip $a: already started, done or claimed"; fi
done
wait; ev "all done"
