#!/bin/bash
# wait for the FTP retry of SRR5823773 mate 2 (unit wetland-rerun-ena-mate2), then, if its md5 matches ENA's, start the assembly
D=/mnt/warm/wetland_rerun/SRR5823773; L=~/gtdbtk_kbase/reasm1k_rerun/rerun.log
while systemctl --user is-active -q wetland-rerun-ena-mate2; do sleep 60; done
m=$(md5sum $D/SRR5823773_2.ftp.fastq.gz | cut -c1-32)
if [ "$m" = c08ffe5932e338f4a8a78c30bf9f3b08 ]; then
  mv $D/SRR5823773_2.ftp.fastq.gz $D/SRR5823773_2.fastq.gz
  echo "[$(date '+%F %T %Z')] SRR5823773: mate 2 over FTP md5 ok; starting rerun.py" >> $L
  exec /home/freiburger/Documents/py_venv/bin/python -I ~/gtdbtk_kbase/reasm1k_rerun/rerun.py SRR5823773
else
  echo "[$(date '+%F %T %Z')] SRR5823773: mate 2 over FTP md5 MISMATCH too ($m, $(stat -c %s $D/SRR5823773_2.ftp.fastq.gz) bytes vs 1317601641): ENA's copy is likely bad; try NCBI SRA" >> $L
fi
