#!/usr/bin/env bash
# % of reads mapping back to the accepted below-floor assemblies (bowtie2 2.3.0 from env_bt2, the CONCOCT app's
# mapper, default end-to-end, interleaved pairs as -1/-2). 2 threads, nice 10 (FM's 48-thread budget). 2026-11-29.
set -euo pipefail
cd "$(dirname "$0")"
E=$HOME/Documents/metag_env/mamba_root/envs/env_bt2/bin
C=../../hybrid/cache/reads
for x in "NASQAN2011_239 276048_176_1" "NASQAN2016_060 276048_352_1"; do
  set -- $x
  [ -s map_$1.bt2.log ] && grep -q "overall alignment" map_$1.bt2.log && continue
  nice -n 10 $E/bowtie2-build -q --threads 2 $1.v1.fa idx_$1 > /dev/null
  mkfifo -m 600 r1_$1 r2_$1 || true
  zcat $C/$2.inter.fastq.gz | paste - - - - - - - - | tee >(cut -f 1-4 | tr '\t' '\n' > r1_$1) | cut -f 5-8 | tr '\t' '\n' > r2_$1 &
  nice -n 10 $E/bowtie2 -p 2 -x idx_$1 -1 r1_$1 -2 r2_$1 -S /dev/null 2> map_$1.bt2.log
  wait
  rm -f r1_$1 r2_$1 idx_$1.*
done
echo done
