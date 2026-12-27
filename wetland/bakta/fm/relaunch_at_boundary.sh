#!/bin/bash
# One-shot (2026-12-16): drain the running FM Bakta driver at a run boundary (STOP: no new picks; it waits for its
# running jobs and their hand-off to poplar, then exits), then relaunch wetland-bakta-fm with the knob-reading driver.
W=/mnt/hot/wetland_bakta_fm
touch $W/STOP
echo "[$(date '+%F %T %Z')] relaunch: STOP set; waiting for the running driver to drain" >> $W/events.log
while systemctl --user is-active -q wetland-bakta-fm; do sleep 30; done
rm -f $W/STOP
systemctl --user reset-failed wetland-bakta-fm 2>/dev/null
systemd-run --user --unit wetland-bakta-fm --description "/bin/bash /home/freiburger/Documents/MicrobiomeNotebooks/wetland/bakta/fm/fm_bakta_driver.sh" \
  -p WorkingDirectory=/home/freiburger/Documents/MicrobiomeNotebooks/wetland/bakta/fm --setenv=PATH="/home/freiburger/.local/bin:/home/freiburger/bin:/home/freiburger/.grok/bin:/home/freiburger/.local/bin:/home/freiburger/Documents/py_venv/bin:/home/freiburger/.local/bin:/home/freiburger/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/snap/bin:/home/freiburger/opt/marvinsuite/bin" --setenv=HOME=/home/freiburger /bin/bash /home/freiburger/Documents/MicrobiomeNotebooks/wetland/bakta/fm/fm_bakta_driver.sh
echo "[$(date '+%F %T %Z')] relaunch: wetland-bakta-fm started again (rc $?)" >> $W/events.log
