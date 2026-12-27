#!/usr/bin/env bash
# Standard practice since 2026-11-29 (Andrew: "if dropping the read filtering to 1kb substantially improves the read
# mapping then make that standard practice for all of the read processing on all of the samples"):
# every wetland sample (781 runs, KBase narrative 261700) is re-assembled with a 1 kb contig floor and its reads are
# mapped to that assembly.
# Evidence (unbinned/threshold/, 4 pilot samples): the 1 kb re-assembly reproduces the KBase assembly exactly (contigs
# >= 2 kb 99.84-99.98% identical by bp, same counts), and the 1-2 kb contigs raise the reads on assembled contigs by
# 12-20 points (30.0->42.1, 29.1->41.4, 38.3->58.6, 59.6->73.9%).
#
# Per sample (host-local, JOBS samples in parallel; smallest first as listed):
#   1. reads from ENA, each file fetched as 16 parallel HTTP ranges, md5-checked
#   2. MEGAHIT 1.2.9, KBase app parameters (MEGAHIT defaults) except --min-contig-len 1000; resumes via --continue
#   3. minimap2 2.28 -x sr (primary alignments) of all reads -> reads per contig; reads_total = ENA read_count x 2
#   4. done/<run>/: <run>.min1000.fa.gz, <run>.1to2kb.fa (contigs < 2 kb = what KBase dropped), <run>.contig_reads.tsv,
#      <run>.reads_total, DONE. On poplar the 1-2 kb contigs also go straight to the Bakta inputs (coding mode).
#   Reads and MEGAHIT temp are deleted after each sample. The workstation collector (collect_reasm1k.sh) pulls done/,
#   checks reproduction against the KBase assembly and computes read shares per class.
# Config by env: B (work dir), TMPROOT, JOBS, THREADS, MEM (bytes), MH (megahit wrapper), MM2, BAKTA_IN (optional),
# NPART, PART_TRIES (downloads), SLOT_DIR + SLOT_FILE (optional CPU slots, see slot_take).
# Usage: B=... setsid nohup bash reasm1k_driver.sh LIST.tsv > B/driver.log 2>&1 < /dev/null &
#   LIST.tsv columns: run, read_count, base_count, fastq_ftp, fastq_bytes, fastq_md5 (no header)
set -uo pipefail
LIST=$1
: "${B:?}" "${MH:?}" "${MM2:?}"; TMPROOT=${TMPROOT:-$B/tmp}; JOBS=${JOBS:-2}; THREADS=${THREADS:-16}; MEM=${MEM:-100000000000}
BAKTA_IN=${BAKTA_IN:-}; NPART=${NPART:-16}; SLOT_DIR=${SLOT_DIR:-}; SLOT_FILE=${SLOT_FILE:-$SLOT_DIR/cpu_slots}
mkdir -p "$B/work" "$B/done" "$TMPROOT"
export B TMPROOT THREADS MEM MH MM2 BAKTA_IN NPART SLOT_DIR SLOT_FILE
ev() { echo "[$(date '+%F %T')] $*" >> "$B/events.log"; }; export -f ev
exec 9> "$B/driver.lock"; flock -n 9 || { echo "another driver is running"; exit 1; }

# part/pget (2026-12-03, Documents session). Since about 08:00 CST ENA has refused most new HTTPS connections from all of
# our hosts (poplar, FM, TF; FM even with none of its own open), and connections that do open often crawl at ~10 KB/s.
# The old part() gave a range 8 tries (~6 min), then pget threw away every finished range and the sample lost one of its
# two attempts. Now a range is retried until PART_TRIES tries in a row bring no new bytes (backoff up to 60 s; any new
# bytes reset the count), curl -f keeps HTTP error bodies out of the part files, a transfer under 20 KB/s for 2 min is
# dropped and resumed on a new connection, and an incomplete file keeps its finished ranges for the next pget. Only an
# md5 mismatch starts a file over. A parts dir records its NPART (dirs from before: 16) and is restarted under another.
# ENA also answers some files with "301 Moved Permanently" to <file>/, an empty directory listing (HTML, 200), and curl -L
# appended that page to the part file as data (seen 2026-12-03 for SRR5823773_2, SRR7151614_1/_2, SRR9617297_1/_2,
# SRR23247709_1 and SRR11595477_1; the first four samples also failed their downloads on 11-29; 6 of 70 pending files at
# 13:55 CST). Now redirects are not followed, the bytes of any response other than 206 Partial Content are cut off
# again, and such a file (or a 403/404/410/416) is given up at its first answer (pget's probe or any range's) instead of
# holding the sample for PART_TRIES tries per range.
PART_TRIES=${PART_TRIES:-40}; export PART_TRIES
part() {   # url partfile start end
  local url=$1 p=$2 s=$3 e=$4 want have code t=0 last=-1; want=$(( e - s + 1 ))
  while :; do
    have=$(stat -c %s "$p" 2>/dev/null || echo 0)
    [ "$have" -gt "$want" ] && { rm -f "$p"; have=0; last=0; }
    [ "$have" -eq "$want" ] && return 0
    [ "$have" -gt "$last" ] && { last=$have; t=0; }
    [ "$t" -ge "$PART_TRIES" ] && return 1
    sleep $(( t == 0 ? 1 : (t < 6 ? t * 10 : 60) ))
    t=$(( t + 1 ))
    code=$(curl -s -f --connect-timeout 60 --speed-limit 20000 --speed-time 120 --max-time 14400 -w '%{stderr}%{http_code}' \
                -r $(( s + have ))-"$e" "$url" 2>&1 >> "$p")
    [ "$code" = 206 ] || truncate -s "$have" "$p"   # only a 206 carries our bytes (see above: ENA's 301s)
    case $code in 3??|403|404|410|416) return 1;; esac   # not a file at ENA now: no use retrying
  done
}
pget() {   # url size md5 out
  local url=$1 size=$2 md5=$3 out=$4 i code
  for ((i = 0; i < 10; i++)); do   # a file ENA shows as a directory (301) or lacks (404) would hold the sample ~40 min a pget
    code=$(curl -s -o /dev/null --connect-timeout 60 -r 0-0 -w '%{http_code}' "$url"); [ "$code" != 000 ] && break; sleep 10
  done
  case $code in 3??|403|404|410|416) echo "[$(date '+%F %T')] pget: $url answers $code: not a file at ENA now" >&2; return 1;; esac
  [ "$(cat "$out.parts/npart" 2>/dev/null || echo 16)" = "$NPART" ] || rm -rf "$out.parts"
  mkdir -p "$out.parts"; echo "$NPART" > "$out.parts/npart"
  for ((i = 0; i < NPART; i++)); do
    echo "$url $out.parts/$i $(( size * i / NPART )) $(( size * (i + 1) / NPART - 1 ))"
  done | xargs -P "$NPART" -n 4 bash -c 'part "$@"' _
  for ((i = 0; i < NPART; i++)); do   # a range still short: keep the finished ones for the next pget
    [ "$(stat -c %s "$out.parts/$i" 2>/dev/null || echo 0)" -eq $(( size * (i + 1) / NPART - size * i / NPART )) ] || return 1
  done
  for ((i = 0; i < NPART; i++)); do cat "$out.parts/$i"; done > "$out"
  if [ "$(stat -c %s "$out")" -eq "$size" ] && [ "$(md5sum "$out" | cut -d' ' -f1)" = "$md5" ]; then rm -rf "$out.parts"; return 0; fi
  rm -rf "$out" "$out.parts"; return 1
}
export -f part pget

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

one() {
  local r=$1 nreads=$2 urls=$3 sizes=$4 md5s=$5 w d i f t0 rc need
  d=$B/done/$r; w=$B/work/$r
  [ -e "$d/DONE" ] && return 0
  [ -e "$w/FAILED" ] && [ "$(grep -c ^attempt "$w/FAILED")" -ge 2 ] && return 0
  mkdir -p "$w"; cd "$w" || return 1
  IFS=';' read -r -a U <<< "$urls"; IFS=';' read -r -a S <<< "$sizes"; IFS=';' read -r -a M <<< "$md5s"
  need=$(( S[0] + S[1] + 2 * (S[0] + S[1]) + 50000000000 ))   # reads + MEGAHIT temp (~2x gz) + margin
  until [ "$(df --output=avail -B1 "$B" | tail -1)" -gt "$need" ]; do sleep 600; done
  for i in 0 1; do
    f=$(basename "${U[$i]}")
    [ -e "$f.ok" ] && continue
    pget "https://${U[$i]}" "${S[$i]}" "${M[$i]}" "$f" || pget "https://${U[$i]}" "${S[$i]}" "${M[$i]}" "$f" ||
      { echo "attempt download $f" >> FAILED; ev "FAIL $r download $f"; return 1; }
    touch "$f.ok"
  done
  slot_take "$r"
  f1=$(basename "${U[0]}"); f2=$(basename "${U[1]}"); t0=$(date +%s)
  if [ -e megahit_out/options.json ] && [ ! -s megahit_out/final.contigs.fa ]; then
    ev "RESUME $r"; python3 "$MH" --continue -o megahit_out >> megahit.stdout 2>&1
  elif [ ! -s megahit_out/final.contigs.fa ]; then
    rm -rf megahit_out "$TMPROOT/$r"; mkdir -p "$TMPROOT/$r"
    python3 "$MH" -1 "$f1" -2 "$f2" --min-contig-len 1000 -t "$THREADS" -m "$MEM" -o megahit_out \
            --tmp-dir "$TMPROOT/$r" > megahit.stdout 2>&1
  fi
  rc=$?; rm -rf "$TMPROOT/$r"
  if [ $rc -ne 0 ] || [ ! -s megahit_out/final.contigs.fa ]; then
    { echo "attempt megahit rc=$rc"; tail -3 megahit.stdout; } >> FAILED; ev "FAIL $r megahit rc=$rc"; return 1
  fi
  ev "ASSEMBLED $r $(( $(date +%s) - t0 ))s"; t0=$(date +%s)
  "$MM2" -x sr --secondary=no -t "$THREADS" megahit_out/final.contigs.fa "$f1" "$f2" 2> map.log |
    awk -F'\t' '$13 == "tp:A:P" {c[$6]++} END {for (k in c) print k "\t" c[k]}' > contig_reads.tsv.tmp
  rc=${PIPESTATUS[0]}
  [ $rc -eq 0 ] || { echo "attempt map rc=$rc" >> FAILED; ev "FAIL $r map rc=$rc"; return 1; }
  [ -n "$SLOT_DIR" ] && exec 7>&-   # CPU work done: free the slot
  mkdir -p "$d.tmp"
  mv contig_reads.tsv.tmp "$d.tmp/$r.contig_reads.tsv"; echo $(( nreads * 2 )) > "$d.tmp/$r.reads_total"
  awk '/^>/ {keep = 0; if (match($0, /len=[0-9]+/)) keep = (substr($0, RSTART + 4, RLENGTH - 4) + 0 < 2000)} keep' \
      megahit_out/final.contigs.fa > "$d.tmp/$r.1to2kb.fa"
  gzip -c megahit_out/final.contigs.fa > "$d.tmp/$r.min1000.fa.gz"
  cp megahit_out/log "$d.tmp/$r.megahit.log" 2>/dev/null
  if [ -n "$BAKTA_IN" ]; then cp "$d.tmp/$r.1to2kb.fa" "$BAKTA_IN/.${r}_reasm1to2kb.fna" && mv "$BAKTA_IN/.${r}_reasm1to2kb.fna" "$BAKTA_IN/${r}_reasm1to2kb.fna"; fi
  rm -rf "$d"; mv "$d.tmp" "$d"; touch "$d/DONE"
  cd "$B"; rm -rf "$w"
  ev "DONE $r map $(( $(date +%s) - t0 ))s"
}
export -f one
ev "START $(hostname -s) jobs=$JOBS threads=$THREADS list=$LIST ($(wc -l < "$LIST") samples)"
for pass in 1 2; do   # pass 2 retries samples that failed once (a sample is given up after 2 failed attempts)
  awk -F'\t' '{print $1, $2, $4, $5, $6}' "$LIST" | xargs -P "$JOBS" -n 5 bash -c 'one "$@"' _
done
ev "ALL finished done=$(ls "$B"/done/*/DONE 2>/dev/null | wc -l)"
