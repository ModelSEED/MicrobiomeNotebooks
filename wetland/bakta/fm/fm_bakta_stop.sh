#!/usr/bin/env bash
# Stop the FM Bakta helper (fm_bakta_driver.sh) and every Bakta job it started, and release their claims on poplar
# (2026-12-06, CST). Used by the Monday 2026-12-07 15:00 CST timer before FM's PSU swap, or by hand.
# Killed jobs leave no result; their assemblies go back to the pool (poplar's driver or FM after the reboot).
W=${W:-/mnt/hot/wetland_bakta_fm}
B=/scratch1/afreiburger/wetland_bakta_asm
touch "$W/STOP"
systemctl --user stop wetland-bakta-fm.service 2>/dev/null
for u in $(systemctl --user list-units --type=scope --no-legend 'wbfm-*' | awk '{print $1}'); do systemctl --user stop "$u"; done
for c in "$W"/claims/*; do
  [ -e "$c" ] || continue; a=$(basename "$c")
  [ -e "$W/runs/$a/DONE.fm" ] && continue           # finished on FM but not yet handed off: keep the claim
  rm -rf "$W/runs/$a.tmp" "$W/tmp/$a"
  ssh -o BatchMode=yes -o ConnectTimeout=20 poplar "rm -f $B/runs/$a.FM_CLAIMED" && rm -f "$c"
  echo "[$(date '+%F %T %Z')] stop: released $a" >> "$W/events.log"
done
rm -f "$W/STOP"
