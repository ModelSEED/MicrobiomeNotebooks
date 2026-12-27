#!/usr/bin/env bash
# Copy the Bakta 6.0-full database (84 GB) from poplar to FM /mnt/hot so FM can take wetland Bakta jobs
# (Andrew, 2026-12-06 ~11:00 AM CST: "add bakta jobs to FM's queue and copy the bakta database to FM for this to proceed").
# Through the existing poplar ControlMaster. rsync checksums every transferred file; afterwards the file list and sizes
# are compared with poplar's and version.json is printed.
set -uo pipefail
SRC=/scratch/afreiburger/bakta_db_6.0_full
DST=/mnt/hot/bakta_db_6.0_full
log() { echo "[bakta-db $(date '+%F %T %Z')] $*"; }
mkdir -p "$DST"
for try in 1 2 3 4; do
  rsync -a --partial --partial-dir=.rsync-partial "poplar:$SRC/" "$DST/" && break
  log "rsync try $try failed; retrying in $((try*60)) s"; sleep $((try*60))
done
ssh poplar "cd $SRC && find . -type f -printf '%P %s\n' | LC_ALL=C sort" > "$DST.poplar.list"
(cd "$DST" && find . -type f -not -path './.rsync-partial/*' -printf '%P %s\n' | LC_ALL=C sort) > "$DST.fm.list"
if cmp -s "$DST.poplar.list" "$DST.fm.list"; then log "OK: $(wc -l < "$DST.fm.list") files, $(du -sh "$DST" | cut -f1)"; touch "$DST.COPIED"
else log "file list or sizes differ"; diff "$DST.poplar.list" "$DST.fm.list" | head; exit 1; fi
cat "$DST/version.json"
