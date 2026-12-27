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
#   UNASM_HANDOFF (optional: hand the reads to the unassembled-read GPU worker instead of deleting them), UNASM_MAXQ (4).
# Usage: B=... setsid nohup bash reasm1k_driver.sh LIST.tsv > B/driver.log 2>&1 < /dev/null &
#   LIST.tsv columns: run, read_count, base_count, fastq_ftp, fastq_bytes, fastq_md5 (no header)
set -uo pipefail
LIST=$1
: "${B:?}" "${MH:?}" "${MM2:?}"; TMPROOT=${TMPROOT:-$B/tmp}; JOBS=${JOBS:-2}; THREADS=${THREADS:-16}; MEM=${MEM:-100000000000}
BAKTA_IN=${BAKTA_IN:-}; NPART=${NPART:-16}
mkdir -p "$B/work" "$B/done" "$TMPROOT"
export B TMPROOT THREADS MEM MH MM2 BAKTA_IN NPART UNASM_HANDOFF UNASM_MAXQ
ev() { echo "[$(date '+%F %T')] $*" >> "$B/events.log"; }; export -f ev
exec 9> "$B/driver.lock"; flock -n 9 || { echo "another driver is running"; exit 1; }

part() {   # url partfile start end
  local url=$1 p=$2 s=$3 e=$4 want have t; want=$(( e - s + 1 ))
  for t in 1 2 3 4 5 6 7 8; do
    have=$(stat -c %s "$p" 2>/dev/null || echo 0)
    [ "$have" -eq "$want" ] && return 0
    [ "$have" -gt "$want" ] && { rm -f "$p"; have=0; }
    curl -s -L --max-time 14400 -r $(( s + have ))-"$e" "$url" >> "$p"; sleep $(( t * 10 ))
  done
  [ "$(stat -c %s "$p" 2>/dev/null || echo 0)" -eq "$want" ]
}
pget() {   # url size md5 out
  local url=$1 size=$2 md5=$3 out=$4 i
  mkdir -p "$out.parts"
  for ((i = 0; i < NPART; i++)); do
    echo "$url $out.parts/$i $(( size * i / NPART )) $(( size * (i + 1) / NPART - 1 ))"
  done | xargs -P "$NPART" -n 4 bash -c 'part "$@"' _
  for ((i = 0; i < NPART; i++)); do cat "$out.parts/$i"; done > "$out"
  if [ "$(stat -c %s "$out")" -eq "$size" ] && [ "$(md5sum "$out" | cut -d' ' -f1)" = "$md5" ]; then rm -rf "$out.parts"; return 0; fi
  rm -rf "$out" "$out.parts"; return 1
}
export -f part pget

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
  mkdir -p "$d.tmp"
  mv contig_reads.tsv.tmp "$d.tmp/$r.contig_reads.tsv"; echo $(( nreads * 2 )) > "$d.tmp/$r.reads_total"
  awk '/^>/ {keep = 0; if (match($0, /len=[0-9]+/)) keep = (substr($0, RSTART + 4, RLENGTH - 4) + 0 < 2000)} keep' \
      megahit_out/final.contigs.fa > "$d.tmp/$r.1to2kb.fa"
  gzip -c megahit_out/final.contigs.fa > "$d.tmp/$r.min1000.fa.gz"
  cp megahit_out/log "$d.tmp/$r.megahit.log" 2>/dev/null
  if [ -n "$BAKTA_IN" ]; then cp "$d.tmp/$r.1to2kb.fa" "$BAKTA_IN/.${r}_reasm1to2kb.fna" && mv "$BAKTA_IN/.${r}_reasm1to2kb.fna" "$BAKTA_IN/${r}_reasm1to2kb.fna"; fi
  rm -rf "$d"; mv "$d.tmp" "$d"; touch "$d/DONE"
  if [ -n "${UNASM_HANDOFF:-}" ]; then
    # 2026-12-02 (Andrew: hook the unassembled-read GPU cascade into this driver): instead of deleting the reads, hand
    # them with the 1 kb assembly to UNASM_HANDOFF/<run>/ (READY last) for prFBA/unassembled_campaign/
    # wetland_handoff_worker.py, which maps the run's unassembled pairs and then deletes them. If the queue already holds
    # UNASM_MAXQ runs or the disk is short, the reads are deleted as before (HANDOFF_SKIP; re-download later).
    q=$(ls -d "$UNASM_HANDOFF"/*/READY 2>/dev/null | wc -l)
    if [ "$q" -lt "${UNASM_MAXQ:-4}" ] && [ "$(df --output=avail -B1 "$UNASM_HANDOFF" | tail -1)" -gt $(( 3 * (S[0] + S[1]) + 100000000000 )) ]; then
      h="$UNASM_HANDOFF/$r"; rm -rf "$h" "$h.tmp"; mkdir -p "$h.tmp"
      if cp "$d/$r.min1000.fa.gz" "$h.tmp/" && mv "$w/$f1" "$w/$f2" "$h.tmp/" && mv "$h.tmp" "$h" && touch "$h/READY"; then
        ev "HANDOFF $r"
      else
        ev "HANDOFF_FAILED $r"; rm -rf "$h.tmp"
      fi
    else
      ev "HANDOFF_SKIP $r queue=$q"
    fi
  fi
  cd "$B"; rm -rf "$w"
  ev "DONE $r map $(( $(date +%s) - t0 ))s"
}
export -f one
ev "START $(hostname -s) jobs=$JOBS threads=$THREADS list=$LIST ($(wc -l < "$LIST") samples)"
for pass in 1 2; do   # pass 2 retries samples that failed once (a sample is given up after 2 failed attempts)
  awk -F'\t' '{print $1, $2, $4, $5, $6}' "$LIST" | xargs -P "$JOBS" -n 5 bash -c 'one "$@"' _
done
ev "ALL finished done=$(ls "$B"/done/*/DONE 2>/dev/null | wc -l)"
