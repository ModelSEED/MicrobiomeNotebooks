#!/usr/bin/env bash
# fast_one.sh <asm> [threads]: one wetland assembly with the patched Bakta (fastio/bakta: GenBank/EMBL step indexed instead of quadratic;
# 2026-12-22). Same command line as run_bakta_assemblies.sh. Output in fastio/runs/<asm> (DONE = seconds). TEST=1: no hand-off.
# Hand-off: into runs/<asm> when the main driver isn't working on it; otherwise it stays in fastio/runs (swapped in by fast_swap.sh).
set -uo pipefail
a=$1; TH=${2:-16}; B=/scratch1/afreiburger/wetland_bakta_asm; O=$B/fastio; E=/scratch1/afreiburger/tools/bakta_1.11.4
DB=/scratch/afreiburger/bakta_db_6.0_full; TMP=/scratch/afreiburger/bakta_tmp_asm/fast_$a; export PATH=$E/bin:$PATH PYTHONPATH=$O
ev() { echo "[$(date '+%F %T %Z')] $*" >> $O/events.log; }
mkdir -p $O/runs $O/logs; [ -e $O/runs/$a/DONE ] && exit 0
exec 9> $O/logs/$a.lock; flock -n 9 || { echo "$a already running"; exit 1; }
rm -rf $O/runs/$a.tmp $TMP; mkdir -p $TMP; t0=$(date +%s); ev "START $a threads=$TH"
nice -n 10 $E/bin/python3.11 $E/bin/bakta.real --db $DB --output $O/runs/$a.tmp --prefix $a --keep-contig-headers --meta --translation-table 11 \
  --threads $TH --skip-plot --skip-trna --skip-tmrna --skip-rrna --skip-ncrna --skip-ncrna-region --skip-crispr --tmp-dir $TMP $B/inputs/$a.fna > $O/logs/$a.stdout 2>&1
rc=$?; rm -rf $TMP; s=$(( $(date +%s) - t0 ))
if [ $rc -ne 0 ] || [ ! -s $O/runs/$a.tmp/$a.tsv ] || [ ! -s $O/runs/$a.tmp/$a.json ]; then ev "FAILED $a rc=$rc after ${s}s"; exit 2; fi
mv $O/runs/$a.tmp $O/runs/$a; echo $s > $O/runs/$a/DONE; echo coding > $O/runs/$a/MODE; echo poplar_fastio > $O/runs/$a/HOST; ev "DONE $a ${s}s"
[ "${TEST:-0}" = 1 ] && exit 0
if [ ! -e $B/runs/$a ] && [ ! -e $B/runs/$a.tmp ]; then
  mv $O/runs/$a $B/runs/$a && rm -f $B/runs/$a.FM_CLAIMED $B/runs/$a.FAILED; ev "HANDED OFF $a -> runs/$a"
  echo "[$(date '+%F %T')] DONE $a ${s}s host=poplar_fastio" >> $B/bakta_asm.events
else ev "$a kept in fastio/runs: the main driver still works on it"; fi
