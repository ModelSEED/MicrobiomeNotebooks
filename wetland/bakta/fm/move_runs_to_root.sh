#!/bin/bash
# Move FM's finished wetland Bakta result copies from /mnt/hot to FM's root NVMe (2026-12-16; Andrew first said warm,
# then ~12:00 PM CST: "i guess actually move to root"). poplar holds the main copies; these are FM's duplicates.
# Oldest first; only runs FM handed to poplar (DONE.fm present, no claim left). Each run is copied, verified with
# rsync --checksum (no differences), then removed from its old place. Runs the first (warm) mover already moved are
# brought over from /mnt/warm too, and a partial copy it left there is deleted. Stops below FLOOR_GB free on root.
SRC=/mnt/hot/wetland_bakta_fm/runs; CL=/mnt/hot/wetland_bakta_fm/claims; WARM=/mnt/warm/wetland_bakta_fm_runs
DST=/home/freiburger/wetland_bakta_fm_runs; FLOOR_GB=${FLOOR_GB:-300}; LOG=/mnt/hot/wetland_bakta_fm/move_to_root.log
log() { echo "[$(date '+%F %T %Z')] $*" >> "$LOG"; }
mv1() {   # $1 source dir, $2 name -> DST/name, verified; returns 0 if moved
  local d=$1 a=$2 diffs
  if rsync -a "$d/" "$DST/$a/" && diffs=$(rsync -a --checksum --dry-run --itemize-changes "$d/" "$DST/$a/") && [ -z "$diffs" ]; then
    rm -rf "$d"; return 0; fi
  log "FAIL $a (copy or verify from $d); left in place"; rm -rf "$DST/$a"; return 1
}
mkdir -p "$DST"; n=0
printf 'Finished runs are moved (oldest first, checksum-verified) to %s.\nA run lives in exactly one place. Log: %s\n' "$DST" "$LOG" > "$SRC/MOVED_TO_ROOT.txt"
rm -f "$SRC/MOVED_TO_WARM.txt"
log "start (floor $FLOOR_GB GB free on root)"
if [ -d "$WARM" ]; then
  for d in "$WARM"/*/; do
    [ -d "$d" ] || continue; a=$(basename "$d")
    if [ -e "$SRC/$a" ]; then rm -rf "$d"; log "removed partial warm copy $a (still on /mnt/hot)"
    else mv1 "$d" "$a" && { n=$((n + 1)); log "from warm: $a"; }; fi
  done
  rmdir "$WARM" 2>/dev/null && log "removed empty $WARM"
fi
while read -r _ a; do
  d=$SRC/$a
  [ -e "$d/DONE.fm" ] || continue; [ -e "$CL/$a" ] && continue
  free=$(df -BG --output=avail "$DST" | tail -1 | tr -dc 0-9)
  [ "$free" -ge $((FLOOR_GB + 2)) ] || { log "floor reached: $free GB free on root; stopping"; break; }
  mv1 "$d" "$a" && n=$((n + 1))
done < <(find "$SRC" -mindepth 1 -maxdepth 1 -type d ! -name '*.tmp' -printf '%T@ %f\n' | sort -n)
log "done: moved $n runs; /mnt/hot $(df -BG --output=avail $SRC | tail -1 | tr -dc 0-9) GB free, root $(df -BG --output=avail $DST | tail -1 | tr -dc 0-9) GB free"
