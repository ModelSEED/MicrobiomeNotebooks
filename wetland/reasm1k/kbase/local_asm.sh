#!/usr/bin/env bash
# local_asm.sh: one wetland run taken back from the KBase queue (steal.py, 2026-12-03, Andrew: "have poplar keep pulling
# jobs from the KBase queue ... same for TF/FM, as CPU compute becomes available"). Assembles the run's KBase reads
# (interleaved, read_count = 2 x ENA reads) with MEGAHIT 1.2.9 --12, --min-contig-len 1000 (otherwise MEGAHIT defaults, as
# the KBase app and reasm1k_driver.sh run it) and writes DONE_PARENT/<run>/ in process.py's layout (collector source
# "kbase" on FM; TF's copy is pulled there by steal.py). Resumes MEGAHIT with --continue after an interruption.
# 2026-12-09 (Andrew: "put the whole pipeline through the gpus"): no CPU read mapping any more (map_reads.sh, minimap2).
# The read->contig counts come from the GPU worker's pass-0 mappings (gpu_contig_reads.py). The reads were checked by md5
# at download, and pass 0 checks pairs against ENA. local.json keeps "map_s": 0 for the tools that read it.
# Env: RUN READS NREADS (ENA read_count) W (work dir) DONE_PARENT THREADS MEM (bytes) MH HOST (MM2, MAPSH: ignored)
set -uo pipefail
: "${RUN:?}" "${READS:?}" "${NREADS:?}" "${W:?}" "${DONE_PARENT:?}" "${THREADS:?}" "${MEM:?}" "${MH:?}"
cd "$W" || exit 1
ev() { echo "[$(date '+%F %T %Z')] $RUN: $*" >> "$W/local.log"; }
t0=$(date +%s); mkdir -p mh_tmp
if [ -e megahit_out/options.json ] && [ ! -s megahit_out/final.contigs.fa ]; then
  ev "resume MEGAHIT"; python3 "$MH" --continue -o megahit_out >> megahit.stdout 2>&1
elif [ ! -s megahit_out/final.contigs.fa ]; then
  rm -rf megahit_out mh_tmp; mkdir -p mh_tmp   # fresh start
  ev "MEGAHIT start (t=$THREADS, m=$MEM)"
  python3 "$MH" --12 "$READS" --min-contig-len 1000 -t "$THREADS" -m "$MEM" -o megahit_out --tmp-dir mh_tmp > megahit.stdout 2>&1
fi
rc=$?; rm -rf mh_tmp
if [ $rc -ne 0 ] || [ ! -s megahit_out/final.contigs.fa ]; then ev "FAIL megahit rc=$rc"; exit 2; fi
ta=$(( $(date +%s) - t0 )); ev "ASSEMBLED in ${ta}s"
tm=0
D="$DONE_PARENT/$RUN"; rm -rf "$D.tmp"; mkdir -p "$D.tmp"
echo $(( NREADS * 2 )) > "$D.tmp/$RUN.reads_total"
awk '/^>/ {keep = 0; if (match($0, /len=[0-9]+/)) keep = (substr($0, RSTART + 4, RLENGTH - 4) + 0 < 2000)} keep' \
    megahit_out/final.contigs.fa > "$D.tmp/$RUN.1to2kb.fa"
gzip -c megahit_out/final.contigs.fa > "$D.tmp/$RUN.min1000.fa.gz"
cp megahit_out/log "$D.tmp/$RUN.megahit.log" 2>/dev/null
n=$(grep -c '^>' megahit_out/final.contigs.fa); n12=$(grep -c '^>' "$D.tmp/$RUN.1to2kb.fa")
printf '{"host": "%s", "source": "KBase reads, local MEGAHIT --12 (steal.py)", "contigs": %s, "contigs_1to2kb": %s, "assemble_s": %s, "map_s": %s, "threads": %s}\n' \
    "${HOST:-?}" "$n" "$n12" "$ta" "$tm" "$THREADS" > "$D.tmp/$RUN.local.json"
rm -rf "$D"; mv "$D.tmp" "$D"; touch "$D/DONE"
ev "DONE: $n contigs ($n12 1-2 kb), assemble ${ta}s (no CPU mapping: counts come from the GPU)"
rm -rf megahit_out "$READS"
