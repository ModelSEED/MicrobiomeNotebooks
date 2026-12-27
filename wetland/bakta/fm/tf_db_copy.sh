#!/bin/bash
# Copy the Bakta 6.0 full DB FM -> TF for the TF lane (2026-12-16). Two streams: psc.dmnd goes in unit
# wetland-bakta-tf-dbcopy2; this one does everything else (resuming partial files with --append-verify), waits for
# stream 2, then makes one full rsync pass (copies anything missing or different) and writes the COPIED marker.
S=/mnt/hot/bakta_db_6.0_full/; D=TF:db/bakta_db_6.0_full/; Z="--compress --compress-choice=zstd --compress-level=1"
rsync -a --partial --append-verify $Z --exclude psc.dmnd "$S" "$D" || exit 1
while systemctl --user is-active -q wetland-bakta-tf-dbcopy2; do sleep 30; done
rsync -a --partial $Z "$S" "$D" || exit 1
ssh -o BatchMode=yes TF "date > db/bakta_db_6.0_full.COPIED"
