#!/bin/bash
# One-shot: drain an FM Bakta lane at a run boundary (STOP: no new picks; running jobs finish and are handed off), then
# start its (still loaded) unit again so it runs the current driver file. $1 = unit, $2 = its W.
U=$1; W=$2
touch "$W/STOP"; echo "[$(date '+%F %T %Z')] relaunch: STOP set; waiting for $U to drain" >> "$W/events.log"
while systemctl --user is-active -q "$U"; do sleep 30; done
rm -f "$W/STOP"
systemctl --user start "$U"; rc=$?
echo "[$(date '+%F %T %Z')] relaunch: systemctl start $U -> rc $rc, now $(systemctl --user is-active "$U")" >> "$W/events.log"
