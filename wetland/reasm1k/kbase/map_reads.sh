#!/bin/bash
# Map a KBase interleaved paired-end FASTQ (gz) to a 1 kb assembly exactly as reasm1k_driver.sh does with ENA's two files:
# minimap2 2.28 -x sr --secondary=no, primary alignments counted per contig. The interleaved file is split into mate 1 and
# mate 2 streams (records alternate: 8 lines per pair); the FASTQ line count goes to OUT.lines (checked by process.py).
# Usage: map_reads.sh ASM.fa READS.inter.fastq.gz OUT.tsv THREADS
set -o pipefail
ASM=$1 R=$2 OUT=$3 T=${4:-12}
MM2=${MM2:-/home/freiburger/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2}
"$MM2" -x sr --secondary=no -t "$T" "$ASM" \
    <(gzip -dc "$R" | tee >(wc -l > "$OUT.lines") | paste - - - - - - - - | cut -f1-4 | tr '\t' '\n') \
    <(gzip -dc "$R" | paste - - - - - - - - | cut -f5-8 | tr '\t' '\n') 2> "$OUT.map.log" |
  awk -F'\t' '$13 == "tp:A:P" {c[$6]++} END {for (k in c) print k "\t" c[k]}' > "$OUT.tmp"
rc=${PIPESTATUS[0]}
sleep 2   # let the wc -l process substitution finish writing
[ "$rc" -eq 0 ] && mv "$OUT.tmp" "$OUT"
exit "$rc"
