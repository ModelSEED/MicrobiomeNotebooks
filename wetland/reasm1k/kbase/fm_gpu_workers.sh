#!/bin/bash
# fm_gpu_workers.sh N: (re)launch N wetland GPU workers on FM's RTX 5070 Ti, each with --gpu-share N.
# Andrew 2026-12-09 ~10:10 PM CST: "pin the index in ram" + "try 2 concurrent workers". Each worker's CuPy pool is
# capped at 0.9 x card / N (share 2: 7.2 GiB each + ~0.2 GiB context, 15.1 of 15.9 GiB); read batches size themselves
# to it and an out-of-memory batch is split and retried (gpusw 0bfe041). The 65 GB species index is staged once in
# /dev/shm/gpusw and page-locked by every worker (gpusw seedmap, 2026-12-09), so N workers do not multiply its RAM.
# Units: unasm-wetland-fm (log worker_fm.log), unasm-wetland-fm2.. (worker_fmN.log); same handoff/out dirs (mkdir locks).
# MemoryMax 170G: a worker that re-stages the index (reboot, or after a reaper drop) is charged the 65 GB copy itself.
# Run only at a run boundary (reload_at_boundary.py --mode cmd:...): stopping a worker mid-run loses the run's work.
# Back to one worker: fm_gpu_workers.sh 1
set -u
N=${1:-2}
PY=/home/freiburger/Documents/py_venv/bin/python
W=/home/freiburger/Documents/prFBA/unassembled_campaign/wetland_handoff_worker.py
H=/mnt/hot/unasm_wetland_fm
DB=/home/freiburger/Documents/unassembled_nt_lca/wetland
for u in unasm-wetland-fm unasm-wetland-fm2 unasm-wetland-fm3 unasm-wetland-fm4; do
  systemctl --user stop "$u" 2>/dev/null; systemctl --user reset-failed "$u" 2>/dev/null
done
for i in $(seq 1 "$N"); do
  u=unasm-wetland-fm; log=$H/worker_fm.log
  if [ "$i" -gt 1 ]; then u=unasm-wetland-fm$i; log=$H/worker_fm$i.log; fi
  systemd-run --user --unit "$u" \
    --description "Wetland GPU worker $i of $N on FM's 5070 Ti (--gpu-share $N; species index staged + page-locked in /dev/shm/gpusw); Andrew 2026-12-09: pin the index, try 2 concurrent workers; fed by wetland-fm-gpu-feed" \
    -p CollectMode=inactive-or-failed -p MemoryMax=170G -p WorkingDirectory=/home/freiburger/Documents/prFBA \
    -p StandardOutput=append:"$log" -p StandardError=append:"$log" \
    -E OMP_NUM_THREADS=4 -E OPENBLAS_NUM_THREADS=4 -E MKL_NUM_THREADS=4 -E HOME=/home/freiburger \
    "$PY" -u "$W" --handoff "$H/handoff" --dataset-db "$DB/db_dataset" --mags-by-run "$DB/meta/mags_by_run.json" \
    --out "$H/out" --gpu-share "$N" --lean
  [ "$i" -lt "$N" ] && sleep 30   # let the first worker claim its run before the next one scans
done
echo "[$(date '+%F %T %Z')] fm_gpu_workers.sh: launched $N worker(s) at --gpu-share $N"
