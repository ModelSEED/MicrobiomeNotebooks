#!/bin/bash
# SRR5823773 from NCBI SRA (2026-12-21): ENA's mate-2 file is truncated (HTTPS twice + FTP: 1,053,622,272 of 1,317,601,641 bytes,
# md5 mismatch; poplar failed on it since 12-03). fasterq-dump both mates, check the pair count against ENA's read_count
# (14,870,865), interleave into reads.inter.fastq.gz (the --12 input of local_asm.sh), then start rerun.py, which skips staging.
set -euo pipefail
S=$HOME/opt/sratoolkit_dl/sratoolkit.3.4.1-ubuntu64/bin; D=/mnt/warm/wetland_rerun/SRR5823773; N=/mnt/warm/wetland_rerun/ncbi_SRR5823773
L=$HOME/gtdbtk_kbase/reasm1k_rerun/rerun.log; ev() { echo "[$(date '+%F %T %Z')] SRR5823773: $*" >> $L; }
mkdir -p $N && cd $N
ev "NCBI SRA: prefetch + fasterq-dump"
$S/prefetch -O $N SRR5823773 --max-size 50G
$S/fasterq-dump --split-files -e 8 -t $N/tmp -O $N $N/SRR5823773
n1=$(( $(wc -l < SRR5823773_1.fastq) / 4 )); n2=$(( $(wc -l < SRR5823773_2.fastq) / 4 ))
if [ "$n1" != 14870865 ] || [ "$n2" != 14870865 ]; then ev "NCBI pair counts $n1/$n2 != 14870865: stopping"; exit 3; fi
paste <(paste - - - - < SRR5823773_1.fastq) <(paste - - - - < SRR5823773_2.fastq) \
  | awk -F'\t' 'NF!=8{exit 3} {print $1"\n"$2"\n"$3"\n"$4"\n"$5"\n"$6"\n"$7"\n"$8}' | gzip -1 > $D/reads.inter.fastq.gz
touch $D/reads.inter.fastq.gz.ok; rm -f $D/SRR5823773_*.fastq.gz*
ev "NCBI reads ok ($n1 pairs, = ENA read_count); interleaved; starting rerun.py"
rm -rf $N
exec /home/freiburger/Documents/py_venv/bin/python -I $HOME/gtdbtk_kbase/reasm1k_rerun/rerun.py SRR5823773
