#!/usr/bin/env bash
# Test (Andrew, 2026-11-30): can the 1-2.5 kb contigs be assembled from the reads the KBase assembly does not explain,
# without re-assembling every read? Two arms per sample, run side by side on the same host with the same threads:
#   A (current method): MEGAHIT 1.2.9 on all reads, --min-contig-len 1000
#   B (shortcut): minimap2 -x sr of all reads to the KBase assembly (>= 2 kb contigs) -> keep every pair in which at
#     least one mate is unmapped (so pairs spanning a contig end keep their link) -> MEGAHIT on those reads, same params
# Each step is timed with /usr/bin/time -v. Evaluation: evaluate.py.
# Usage: bash run_test.sh RUN THREADS   (reads in $W/RUN/; KBase assembly in ~/gtdbtk_kbase/assemblies)
set -uo pipefail
R=$1; T=${2:-12}
W=$HOME/gtdbtk_kbase/shortcut_test; D=$W/$R; cd "$D" || exit 1
MH=$HOME/Documents/metag_env/megahit/MEGAHIT-1.2.9-Linux-x86_64-static/bin/megahit
MM2=$HOME/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2
PY=$HOME/Documents/py_venv/bin/python; HERE=$(dirname "$(readlink -f "$0")")
KB=$(ls "$HOME"/gtdbtk_kbase/assemblies/${R}_*.fna)
ev() { echo "[$(date '+%F %T')] $R $*" >> "$W/events.log"; }
armA() {
  rm -rf A; /usr/bin/time -v -o A.time python3 "$MH" -1 ${R}_1.fastq.gz -2 ${R}_2.fastq.gz --min-contig-len 1000 \
      -t "$T" -m 60000000000 -o A --tmp-dir "$D" > A.stdout 2>&1 && ev "A done" || ev "A FAILED"
}
armB() {
  /usr/bin/time -v -o B_map.time "$MM2" -x sr --secondary=no -t "$T" "$KB" ${R}_1.fastq.gz ${R}_2.fastq.gz 2> B_map.log |
    awk -F'\t' '$13 == "tp:A:P" {print $1}' > B_mapped_names.txt
  /usr/bin/time -v -o B_filter.time "$PY" -I "$HERE/filter_pairs.py" B_mapped_names.txt ${R}_1.fastq.gz ${R}_2.fastq.gz B_1.fq.gz B_2.fq.gz > B_filter.json
  rm -rf B; /usr/bin/time -v -o B_megahit.time python3 "$MH" -1 B_1.fq.gz -2 B_2.fq.gz --min-contig-len 1000 \
      -t "$T" -m 60000000000 -o B --tmp-dir "$D" > B.stdout 2>&1 && ev "B done" || ev "B FAILED"
}
ev "start threads=$T"
ARMS=${ARMS:-AB}   # ARMS=B reruns only the shortcut arm
case "$ARMS" in *A*) armA & ;; esac; case "$ARMS" in *B*) armB & ;; esac; wait
ev "both arms finished"
