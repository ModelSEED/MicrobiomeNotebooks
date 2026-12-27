#!/bin/bash
# One-off validation for the TF Bakta lane (2026-12-16): the lane's own validate() found no FM reference because FM's
# finished runs had moved to ~/wetland_bakta_fm_runs. Re-annotates $1 (an FM-finished assembly, input $2) on TF with the
# lane's own run_on_tf (12 threads) and compares TF's .tsv with FM's, comment lines aside; writes VALIDATED or
# VALIDATION_FAILED in the lane's W, which the running lane driver waits on before any hand-off to poplar.
set -uo pipefail
L=$(dirname "$0")/tf_bakta_lane.sh
W=/home/freiburger/wetland_bakta_tf; R=/home/andrew/tf_runs/wetland_bakta
TE=/home/andrew/venvs/bakta_1.11.4; TDB=/home/andrew/db/bakta_db_6.0_full
THREADS=12; NICE=5; MEM=60G; SKIP="--skip-trna --skip-tmrna --skip-rrna --skip-ncrna --skip-ncrna-region --skip-crispr"
eval "$(sed -n '/^T() /p; /^ev() /p; /^knob() /p' "$L")"
eval "$(sed -n '/^run_on_tf() /,/^}$/p' "$L")"
a=$1; f=$2; ref=/home/freiburger/wetland_bakta_fm_runs/$a/$a.tsv
cp "$ref" "$W/val_$a.fm.tsv" || exit 1
ev "VALIDATION START $a ($(( $(stat -c %s "$f") / 1000000 )) MB; FM reference $ref)"
run_on_tf "$a" "$f" || { ev "VALIDATION: TF run failed for $a"; touch "$W/VALIDATION_FAILED"; exit 1; }
rsync -a "TF:$R/runs/$a/$a.tsv" "$W/val_$a.tf.tsv"
n=$(grep -vc '^#' "$W/val_$a.tf.tsv")
if cmp -s <(grep -v '^#' "$W/val_$a.tf.tsv") <(grep -v '^#' "$W/val_$a.fm.tsv"); then
  echo "$a identical $n rows" > "$W/VALIDATED"; ev "VALIDATED: $a .tsv identical to FM's ($n rows)"
else
  touch "$W/VALIDATION_FAILED"; ev "VALIDATION_FAILED: $a .tsv differs from FM's ($(diff <(grep -v '^#' "$W/val_$a.tf.tsv") <(grep -v '^#' "$W/val_$a.fm.tsv") | grep -c '^[<>]') lines differ of $n)"
fi
T "mv $R/runs/$a $R/runs/validation_$a"
