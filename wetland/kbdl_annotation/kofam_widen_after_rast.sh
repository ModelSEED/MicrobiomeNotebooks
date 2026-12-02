#!/usr/bin/env bash
# When the RAST_API sweep has finished, restart the KOFAMSCAN sweep with all 10 KBDLGenomeAnnotation slots (it starts
# with 6 so that RAST keeps 4). The sweep resumes from its ledger; in-flight jobs are kept. Token on stdin.
# Usage (poplar): setsid nohup bash kofam_widen_after_rast.sh < token > /scratch/afreiburger/wetland_kbdl_build/kofam_widen.log 2>&1 &
set -uo pipefail
W=/scratch/afreiburger/wetland_kbdl_build; D=/scratch/afreiburger/wetland_kbdl_build_code/kbdl_annotation
PY=/scratch1/afreiburger/emilykin/processed/.snakemake_envs/8c703f8abdc13cdc1ef374a2bcf37f14_/bin/python3
TOKEN=$(cat)
until grep -q "DONE" "$W/rast_events.log" 2>/dev/null; do sleep 600; done
pid=$(cat "$W/kofam.lock"); kill "$pid"; sleep 30
echo "$TOKEN" | (cd "$D" && "$PY" -I kbdl_annotation_sweep.py --tool KOFAMSCAN --name kofam --max-in-flight 10)
echo "[$(date '+%F %T')] RAST done; KOFAMSCAN restarted with 10 in flight (old pid $pid)"
