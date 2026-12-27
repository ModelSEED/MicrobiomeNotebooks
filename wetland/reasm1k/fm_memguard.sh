#!/bin/bash
# fm_memguard.sh -- runs ON FM (2026-12-02): protects FM from memory exhaustion while the wetland MEGAHIT slots share it with the
# codiffusion chains (whose steps cannot checkpoint) at the memory fill Andrew asked for (220-240 GB used of 251 GB).
# Same design as TF's mem_guard.sh v2: under pressure it PAUSES the newest running megahit_core (SIGSTOP) instead of killing it. A stopped
# process uses no CPU and the kernel can swap its pages out (swap 60 GB), which frees RAM for the chains; nothing is lost and no FAILED
# attempt is written (a kill would burn one of the sample's two attempts).
#   pause : MemAvailable < PAUSE_GB for 3 polls (15 s apart)      resume: MemAvailable >= RESUME_GB for 3 polls (newest-paused first)
# MemAvailable counts reclaimable page cache, so it is the honest "can still be allocated" number; at 235 GB used it is about 16 GB.
# v2 (10:20 PM CST): also watches memory PRESSURE (PSI of the user@1000 cgroup, the number systemd-oomd uses; it kills at 50 % for 20 s). MemAvailable alone
# misses it: at 22:10 FM showed 77 GB available while the kernel was swapping out the chains (PSI 7 %), because another session's memory-mapped indices
# (~50 GB) are hot file pages. Pause when PSI "full" avg10 >= PSI_PAUSE (20 %) for 3 polls; resume only when it is back under PSI_RESUME (10 %).
PAUSE_GB=${PAUSE_GB:-6}; RESUME_GB=${RESUME_GB:-18}; PSI_PAUSE=${PSI_PAUSE:-20}; PSI_RESUME=${PSI_RESUME:-10}
PSI=/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/memory.pressure
psi_full() { awk '/^full/ {sub("avg10=", "", $2); printf "%d", $2 + 0.5}' "$PSI" 2>/dev/null || echo 0; }
LOG=$HOME/gtdbtk_kbase/reasm1k_work/memguard.log; STK=$HOME/gtdbtk_kbase/reasm1k_work/.memguard_paused
: > "$STK"; low=0; high=0
echo "[$(date '+%F %T')] guard v2 started (pause: MemAvailable < ${PAUSE_GB} GB or PSI full >= ${PSI_PAUSE}% x3; resume: >= ${RESUME_GB} GB and PSI < ${PSI_RESUME}% x3)" >> "$LOG"
while true; do
  a=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo); psi=$(psi_full); psi=${psi:-0}
  if [ "$a" -lt "$PAUSE_GB" ] || [ "$psi" -ge "$PSI_PAUSE" ]; then low=$((low + 1)); else low=0; fi
  if [ "$a" -ge "$RESUME_GB" ] && [ "$psi" -lt "$PSI_RESUME" ]; then high=$((high + 1)); else high=0; fi
  if [ "$low" -ge 3 ]; then
    for p in $(pgrep -f "[m]egahit_core" | sort -rn); do
      st=$(ps -o stat= -p "$p" | cut -c1); [ "$st" = "T" ] && continue
      kill -STOP "$p" && echo "$p" >> "$STK" && echo "[$(date '+%F %T')] MemAvailable ${a} GB, PSI ${psi}%: paused megahit_core $p (swappable; resumes at >= ${RESUME_GB} GB and PSI < ${PSI_RESUME}%)" >> "$LOG"; break
    done
    low=0; sleep 45
  elif [ "$high" -ge 3 ] && [ -s "$STK" ]; then
    p=$(tail -n 1 "$STK"); sed -i '$d' "$STK"
    kill -CONT "$p" 2>/dev/null && echo "[$(date '+%F %T')] MemAvailable ${a} GB, PSI ${psi}%: resumed megahit_core $p" >> "$LOG"
    high=0; sleep 45
  fi
  sleep 15
done
