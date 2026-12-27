#!/usr/bin/env bash
# gpu_counts_loop.sh (poplar, tmux gpu_counts): per-contig GPU read counts for every finished wetland GPU run on poplar
# (2026-12-09 ~1:40 PM CST, Andrew: "yes, start the tiny job on poplar to enable work done there without unnecessary
# copying of files to FM"). Runs gpu_contig_reads.py on each out/runs/<run>/ that has a manifest.json (finished) and no
# current-format out/<run>.contig_reads.gpu.json yet; 2 lanes, 1 thread each, nice 19. Rescans every 30 min so runs
# finishing later are counted too. FM pulls out/ (gpu_counts_sync on FM). Stop: touch $G/STOP_GPU_COUNTS
set -uo pipefail
G=/scratch1/afreiburger/wetland_reasm1k/gpu_counts; R=/scratch1/afreiburger/unasm_wetland/out/runs
PY=/scratch1/afreiburger/venvs/gpusw/bin/python; LANES=${LANES:-2}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 G R PY
one() {
  r=$1; read rc bc <<<"$(awk -F'\t' -v r="$r" '$1==r {print $2, $3}' "$G/ena777.tsv")"
  [ -n "$rc" ] || { echo "[$(date '+%F %T %Z')] SKIP $r: not in ena777.tsv"; return; }
  t0=$(date +%s)
  if nice -n 19 "$PY" -I "$G/gpu_contig_reads.py" --rundir "$R/$r" --read-count "$rc" --base-count "$bc" \
       --out "$G/out/$r.contig_reads.gpu" > "$G/logs/$r.log" 2>&1; then
    echo "[$(date '+%F %T %Z')] OK $r $(( $(date +%s) - t0 )) s $(grep -o '"rule": "[a-z_0-9]*"\|"counted_vs_pass0": [0-9.]*' "$G/out/$r.contig_reads.gpu.json" | tr '\n' ' ')"
  else
    echo "[$(date '+%F %T %Z')] FAIL $r (see logs/$r.log)"
  fi
}
export -f one
mkdir -p "$G/out" "$G/logs"
while [ ! -e "$G/STOP_GPU_COUNTS" ]; do
  todo=$(for m in "$R"/*/*.manifest.json; do
           r=$(basename "$(dirname "$m")"); j="$G/out/$r.contig_reads.gpu.json"
           { [ -e "$j" ] && grep -q '"rule": "loose_c30_i80"' "$j"; } || [ -e "$G/logs/$r.failed" ] || echo "$r"
         done)
  n=$(echo "$todo" | grep -c .)
  echo "[$(date '+%F %T %Z')] pass: $n runs to count"
  [ "$n" -gt 0 ] && echo "$todo" | xargs -P "$LANES" -I{} bash -c 'one {}'
  for i in $(seq 180); do [ -e "$G/STOP_GPU_COUNTS" ] && break; sleep 10; done
done
echo "[$(date '+%F %T %Z')] STOP_GPU_COUNTS present, exiting"
