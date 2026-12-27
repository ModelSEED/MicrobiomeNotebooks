#!/usr/bin/env bash
# TF Bakta lane for the wetland Bakta run (2026-12-16, CST). Andrew, ~11:40 AM CST: "maximally utilize FM and TF,
# including putting a bakta lane there with local files/support. start this new job load immediately".
#
# Runs ON FM (only FM holds the poplar ControlMaster) and drives Bakta jobs ON TF, which has its own copies of the
# env (~/venvs/bakta_1.11.4, built with micromamba from the same exact package spec as FM's and poplar's) and of the
# DB (~/db/bakta_db_6.0_full, rsynced from FM's /mnt/hot copy). Same protocol as fm_bakta_driver.sh:
#   pick from the far end of poplar's unstarted list (never within MARGIN of poplar's frontier), claim atomically on
#   poplar (runs/<asm>.FM_CLAIMED, shared with the FM lanes), send the input to TF, run Bakta there as a transient
#   service wbtf-<asm> (detached: survives ssh drops; writes its exit code to runs/<asm>.rc), copy the result back to
#   FM, then hand it to poplar (runs/<asm>.fmcopy -> runs/<asm>, then DONE, MODE, HOST=TF last). TF keeps its copy;
#   FM's transit copy is removed after a good hand-off. A failure is left to poplar (claim released).
# Validation: the lane's first job re-annotates an assembly FM already finished; TF's .tsv must equal FM's (comment
# lines aside). Until VALIDATED exists no TF result is handed to poplar (they wait in FM's transit folder); on a
# mismatch VALIDATION_FAILED is written and nothing is handed off.
# Memory: like the FM lanes, a job starts only if TF would keep MEM_FLOOR_GB free with every running wbtf-* job and
# the new one at their projected peaks (v2 below). Live knobs in $W: jobs_max, threads, peak_base_gb,
# peak_gb_per_100mb, mem_floor_gb, min_disk_gb (TF home).
# Touch $W/PAUSE to stop new starts; $W/STOP to stop picking and exit once running jobs are handed off.
# v2 (2026-12-16 ~2 PM CST): memory is projected per job from its input size, like the FM lanes (peak ~ 13 GB +
# 0.16 GB/MB, revised in v3 below; jobs already writing outputs are past their peaks), sized for the next assembly before claiming it; and a
# restarted driver adopts claimed jobs whose TF unit is still running or finished, instead of releasing them.
set -uo pipefail
W=${W:-/home/freiburger/wetland_bakta_tf}                 # FM side: events, claims, transit
R=/home/andrew/tf_runs/wetland_bakta                       # TF side
B=/scratch1/afreiburger/wetland_bakta_asm                  # poplar
TE=/home/andrew/venvs/bakta_1.11.4; TDB=/home/andrew/db/bakta_db_6.0_full
LOCAL_IN=$HOME/gtdbtk_kbase/assemblies; FMRUNS=/home/freiburger/wetland_bakta_fm_runs   # FM finished runs (moved off /mnt/hot 12-16)
JOBS=${JOBS:-3}; THREADS=${THREADS:-8}; MEM_FLOOR_GB=${MEM_FLOOR_GB:-12}; MIN_DISK_GB=${MIN_DISK_GB:-100}   # 12-21: THREADS 12 -> 8 for the TF 90% cap
# Memory model v3 (2026-12-16 ~2:05 PM CST, after Andrew asked what the 40 GB per job was based on): the earlier numbers
# were cgroup MemoryPeak, which counts page cache (the 46 GB psc.dmnd and 42 GB bakta.db read through each job's
# cgroup; reclaimable, and shared between jobs). Anonymous memory is what can run a machine out: the DIAMOND child
# peaks at ~8.6-10.4 GB (FM, 12 threads) and the Bakta Python process at ~0.04 GB per MB of input (poplar VmHWM:
# 141 MB -> 5.3 GB, 693 -> 27.9, 1053 -> 42.3, 1487 -> 57.4, 1772 -> 73.5 GB). Estimate: 12 GB + 0.05 GB/MB; running
# jobs are counted by their anon memory (memory.stat), not MemoryCurrent/MemoryPeak.
# v4 (2026-12-16 ~2:20 PM CST, Andrew: "TF is at 15% cpu again. why is it not stacked with jobs"): most of a Bakta job is
# single-threaded Python; only its DIAMOND searches use the 12 threads. TF's env now has a DIAMOND gate (bin/diamond is
# diamond_gate.sh, the binary is bin/diamond.real): at most diamond_slots (file in $R, default 2) searches at once. So
# memory is projected as each job's Python part (py_base_gb + 0.05 GB/MB, minus its anon memory outside DIAMOND) plus
# one fixed DIAMOND reserve for the slots (diamond_slots x diamond_gb, minus what running searches already hold), and
# jobs_max is 7.
JOBS=5; PY_BASE_GB=${PY_BASE_GB:-2}; PEAK_GB_PER_100MB=${PEAK_GB_PER_100MB:-5}; DIAMOND_GB=${DIAMOND_GB:-11}
MARGIN=${MARGIN:-60}; MAX_MB=${MAX_MB:-200}; NICE=${NICE:-5}; MEM=${MEM:-60G}
MODE=coding; SKIP="--skip-trna --skip-tmrna --skip-rrna --skip-ncrna --skip-ncrna-region --skip-crispr"
P() { ssh -o BatchMode=yes -o ConnectTimeout=20 poplar "$@"; }
T() { ssh -o BatchMode=yes -o ConnectTimeout=20 -o ServerAliveInterval=15 TF "$@"; }
mkdir -p "$W"/{runs,inputs,claims,failed,conflict}
ev() { echo "[$(date '+%F %T %Z')] $*" >> "$W/events.log"; }
knob() { local v; v=$(grep -o -m1 "[0-9][0-9]*" "$W/$1" 2>/dev/null | head -1); echo "${v:-$2}"; }
exec 9> "$W/driver.lock"; flock -n 9 || { echo "another TF lane driver is running"; exit 1; }

release() { rm -f "$W/claims/$1"; P "rm -f $B/runs/$1.FM_CLAIMED" || ev "WARN could not remove poplar claim for $1"; }

py_est() { echo $(( $(knob py_base_gb "$PY_BASE_GB") + ($(knob peak_gb_per_100mb "$PEAK_GB_PER_100MB") * $1 + 99) / 100 )); }
tf_room() {   # $1 = new job's Python estimate (GB) -> "<projected free GB on TF> <free GB in TF home> <running wbtf units>
              #   <TF load1 (integer)> <TF logical threads> <DIAMOND searches running> <diamond_slots>"
  local out av dk sl x a d i f e py rem=0 dsum=0 n=0 rd
  out=$(T "echo \$(awk '/MemAvailable/ {printf \"%d\", \$2/1048576}' /proc/meminfo) \$(df -BG --output=avail ~ | tail -1 | tr -dc 0-9) \$(grep -o -m1 '[0-9][0-9]*' $R/diamond_slots 2>/dev/null || echo 2) \$(cut -d' ' -f1 /proc/loadavg) \$(nproc --all) \$(pgrep -c -x diamond.real)
     for u in \$(systemctl --user list-units --no-legend --plain 'wbtf-*' | awk '{print \$1}'); do
       x=\${u#wbtf-}; x=\${x%.service}; cg=/sys/fs/cgroup\$(systemctl --user show -p ControlGroup --value \$u)
       a=\$(awk '\$1 == \"anon\" {print \$2}' \$cg/memory.stat 2>/dev/null); d=0
       for p in \$(cat \$cg/cgroup.procs 2>/dev/null); do case \$(cat /proc/\$p/comm 2>/dev/null) in diamond*)
         d=\$((d + \$(awk '/RssAnon/ {print \$2}' /proc/\$p/status 2>/dev/null || echo 0) * 1024));; esac; done
       i=\$(stat -c %s $R/inputs/\$x.fna 2>/dev/null || echo 0); f=0; [ -s $R/runs/\$x.tmp/\$x.tsv ] && f=1
       echo \$x \${a:-0} \$d \$i \$f
     done") || return 1
  read -r av dk sl ld np dr <<< "$(head -n 1 <<< "$out")"
  [ -n "${sl:-}" ] || return 1
  while read -r x a d i f; do
    [ -n "${x:-}" ] || continue; n=$((n + 1)); dsum=$((dsum + d))
    [ "$f" = 1 ] && continue                                   # writing outputs: past its peaks
    py=$(( (a - d) / 1073741824 ))
    if [ "$i" -gt 0 ]; then e=$(py_est $((i / 1000000))); else e=$(py_est "$MAX_MB"); fi
    [ $((e - py)) -gt 0 ] && rem=$((rem + e - py))
  done <<< "$(tail -n +2 <<< "$out")"
  rd=$(( sl * $(knob diamond_gb "$DIAMOND_GB") - dsum / 1073741824 )); [ $rd -lt 0 ] && rd=0
  echo "$((av - rem - rd - $1)) $dk $n ${ld%.*} ${np:-0} ${dr:-0} $sl"
}

# Live pick knobs (2026-12-17, Documents session; Andrew: "the cpu load is falling again on TF and FM"): $W/margin and
# $W/max_mb override MARGIN and MAX_MB each pick; with $W/smallest_first = 1 the smallest candidate beyond the margin is
# taken instead of the farthest one. Bakta is memory-bound on FM/TF (~0.04 GB of Python per MB of input, mostly one
# core), so small inputs give about twice the CPU per GB there; poplar's lane B (> 200 MB, far end) takes the big ones.
pick() {   # print "asm bytes" of the next assembly, or nothing (same rule as the FM lanes)
  local list n mg mx
  mg=$(knob margin "$MARGIN"); mx=$(knob max_mb "$MAX_MB")
  list=$(P "cd $B && for f in inputs/*.fna; do a=\$(basename \$f .fna); [ -e runs/\$a/DONE ] && continue
          [ -e runs/\$a.tmp ] && continue; [ -e logs/\$a.stdout ] && continue; [ -e runs/\$a.FM_CLAIMED ] && continue
          [ -e runs/\$a.FAILED ] && continue; echo \"\$a \$(stat -c %s \$f)\"; done") || return 1
  n=$(printf '%s\n' "$list" | grep -c .)
  [ "$n" -gt "$mg" ] || { ev "no pick: $n unstarted on poplar <= margin $mg"; return 0; }
  printf '%s\n' "$list" | tail -n $((n - mg)) | while read -r a s; do
    [ -e "$W/failed/$a" ] && continue; [ -e "$W/claims/$a" ] && continue
    if [ "$s" -le $((mx * 1000000)) ]; then echo "$a $s"; fi
  done | if [ "$(knob smallest_first 0)" = 1 ]; then sort -k2,2n | awk 'NR == 1'; else tail -n 1; fi
}

claim() {
  P "cd $B && { [ -e runs/$1/DONE ] || [ -e runs/$1.tmp ] || [ -e logs/$1.stdout ]; } && exit 3
     set -o noclobber; echo \"TF \$(date '+%F %T')\" > runs/$1.FM_CLAIMED" || return 1
  touch "$W/claims/$1"
}

input_for() {   # FM-local path of the input, checked against poplar's size
  local a=$1 s=$2 f=$LOCAL_IN/$1.fna
  if [ -e "$f" ] && [ "$(stat -c %s "$f")" = "$s" ]; then echo "$f"; return 0; fi
  f=$W/inputs/$a.fna
  [ -e "$f" ] && [ "$(stat -c %s "$f")" = "$s" ] && { echo "$f"; return 0; }
  rsync -a "poplar:$B/inputs/$a.fna" "$f" >/dev/null 2>&1 && [ "$(stat -c %s "$f")" = "$s" ] && { echo "$f"; return 0; }
  return 1
}

tf_launch() {   # $1 asm, $2 FM-local input: send the input and start Bakta on TF as a detached unit
  local a=$1 f=$2 th u
  th=$(knob threads "$THREADS"); u="wbtf-${a//[^A-Za-z0-9_-]/_}"
  rsync -a "$f" "TF:$R/inputs/$a.fna" || return 1
  T "rm -rf $R/runs/$a.tmp $R/tmp/$a $R/runs/$a.rc; mkdir -p $R/tmp/$a; date +%s > $R/runs/$a.t0; systemctl --user reset-failed $u 2>/dev/null
     systemd-run --user -q --unit $u -p MemoryMax=$MEM -p MemorySwapMax=0 --description 'wetland Bakta TF lane: $a' \
       /bin/bash -c 'nice -n $NICE env PATH=$TE/bin:\$PATH bakta --db $TDB --output $R/runs/$a.tmp --prefix $a \
         --keep-contig-headers --meta --translation-table 11 --threads $th --skip-plot $SKIP --tmp-dir $R/tmp/$a \
         $R/inputs/$a.fna > $R/logs/$a.stdout 2>&1; echo \$? > $R/runs/$a.rc; rm -rf $R/tmp/$a'"
}

tf_wait() {   # $1 asm: wait for its TF unit; returns 0 when TF has a complete result in $R/runs/<asm>
  local a=$1 u="wbtf-${1//[^A-Za-z0-9_-]/_}" st rc
  while :; do   # poll; ssh failures just wait
    st=$(T "if [ -e $R/runs/$a.rc ]; then cat $R/runs/$a.rc; elif systemctl --user is-active -q $u; then echo running; else echo gone; fi") || { sleep 60; continue; }
    case $st in
      running) sleep 60 ;;
      gone) sleep 5; st=$(T "cat $R/runs/$a.rc 2>/dev/null; true") || continue;   # a missing rc is not an ssh failure (12-20 fix)
            [ -n "$st" ] || { ev "TF unit $u ended without rc"; return 1; }
            rc=$st; break ;;
      *) rc=$st; break ;;
    esac
  done
  [ "$rc" = 0 ] && T "{ [ -s $R/runs/$a.tmp/$a.tsv ] && [ -s $R/runs/$a.tmp/$a.json ] && mv $R/runs/$a.tmp $R/runs/$a; } || [ -s $R/runs/$a/$a.tsv ]" || {
    T "tail -5 $R/logs/$a.stdout" > "$W/failed/$a" 2>&1; echo "rc=$rc" >> "$W/failed/$a"; return 1; }
}

run_on_tf() { tf_launch "$1" "$2" && tf_wait "$1"; }

validate() {   # re-annotate an assembly FM finished; TF's tsv must equal FM's (comment lines aside)
  local a s f
  a=$(ls -d $FMRUNS/*/ 2>/dev/null | while read -r d; do x=$(basename "$d"); [ -e "$d/DONE.fm" ] && [ -e "$LOCAL_IN/$x.fna" ] &&
        echo "$(stat -c %s "$LOCAL_IN/$x.fna") $x"; done | sort -n | head -1 | cut -d' ' -f2)
  [ -n "$a" ] || { ev "VALIDATION: no FM reference found"; return; }
  cp "$FMRUNS/$a/$a.tsv" "$W/val_$a.fm.tsv" || { ev "VALIDATION: cannot copy FM reference for $a"; return; }   # the warm mover may relocate FM runs
  ev "VALIDATION START $a (FM reference $FMRUNS/$a, copied to $W/val_$a.fm.tsv)"
  if ! run_on_tf "$a" "$LOCAL_IN/$a.fna"; then ev "VALIDATION: TF run failed for $a"; touch "$W/VALIDATION_FAILED"; return; fi
  rsync -a "TF:$R/runs/$a/$a.tsv" "$W/val_$a.tf.tsv"
  if cmp -s <(grep -v '^#' "$W/val_$a.tf.tsv") <(grep -v '^#' "$W/val_$a.fm.tsv"); then
    echo "$a identical $(grep -vc '^#' "$W/val_$a.tf.tsv") rows" > "$W/VALIDATED"; ev "VALIDATED: $a .tsv identical to FM's ($(grep -vc '^#' "$W/val_$a.tf.tsv") rows)"
  else
    touch "$W/VALIDATION_FAILED"; ev "VALIDATION_FAILED: $a .tsv differs from FM's ($(diff <(grep -v '^#' "$W/val_$a.tf.tsv") <(grep -v '^#' "$W/val_$a.fm.tsv") | grep -c '^[<>]') lines)"
  fi
  T "mv $R/runs/$a $R/runs/validation_$a"
}

finish() {   # $1 asm, $2 start epoch: copy the TF result to FM, wait for validation, hand it to poplar
  local a=$1 t0=$2 secs out=$W/runs/$1 st="" ok=0
  secs=$(( $(date +%s) - t0 ))
  rm -rf "$out"; rsync -a "TF:$R/runs/$a/" "$out/" || { ev "WARN $a: copy from TF failed; claim kept"; return; }
  until [ -e "$W/VALIDATED" ]; do
    [ -e "$W/VALIDATION_FAILED" ] && { ev "HOLD $a: validation failed; result kept in $out, claim kept"; return; }
    sleep 120
  done
  until [ -n "$st" ]; do
    st=$(P "cd $B && if [ -e runs/$a ] || [ -e runs/$a.tmp ] || [ -e logs/$a.stdout ]; then echo started; else echo free; fi")
    [ -n "$st" ] || sleep 300
  done
  if [ "$st" = started ]; then mv "$out" "$W/conflict/$a"; ev "CONFLICT $a: poplar has it; TF result in conflict/"; release "$a"; return; fi
  for try in 1 2 3 4; do
    rsync -a "$out/" "poplar:$B/runs/$a.fmcopy/" && T "cat $R/logs/$a.stdout" | P "cat > $B/logs/$a.tf.stdout" && ok=1 && break
    sleep $((try * 60))
  done
  [ $ok = 1 ] || { ev "WARN $a: copy to poplar failed; result stays in $out (claim kept)"; return; }
  if P "cd $B && [ ! -e runs/$a ] && mv runs/$a.fmcopy runs/$a && echo $secs > runs/$a/DONE && echo $MODE > runs/$a/MODE \
        && echo TF > runs/$a/HOST && rm -f runs/$a.FM_CLAIMED \
        && echo \"[\$(date '+%F %T')] DONE $a ${secs}s host=TF\" >> bakta_asm.events"; then
    rm -f "$W/claims/$a"; rm -rf "$out"; T "rm -f $R/inputs/$a.fna $R/runs/$a.t0"; ev "DONE $a ${secs}s -> poplar runs/$a"
  else
    ev "WARN $a: hand-off on poplar refused; result in $out, poplar copy in runs/$a.fmcopy"
  fi
}

one() {
  local a=$1 s=$2 f t0
  f=$(input_for "$a" "$s") || { ev "FAILED_TF $a: input not available"; touch "$W/failed/$a"; release "$a"; return; }
  t0=$(date +%s); ev "START $a ($((s / 1000000)) MB, ~$(py_est $((s / 1000000))) GB Python est. + a DIAMOND slot, $(knob threads "$THREADS") threads on TF)"
  if ! { tf_launch "$a" "$f" && tf_wait "$a"; }; then ev "FAILED_TF $a after $(( $(date +%s) - t0 ))s (left to poplar)"; release "$a"; return; fi
  finish "$a" "$t0"
}

resume() {   # $1 asm claimed by an earlier driver: its TF unit is running or ended
  local a=$1 u="wbtf-${1//[^A-Za-z0-9_-]/_}" t0
  t0=$(T "cat $R/runs/$a.t0 2>/dev/null || date -d \"\$(systemctl --user show -p ExecMainStartTimestamp --value $u)\" +%s 2>/dev/null")
  [[ ${t0:-} =~ ^[0-9]+$ ]] || t0=$(date +%s)
  ev "ADOPT $a (started on TF $(date -d @"$t0" '+%F %T %Z'))"
  tf_wait "$a" || { ev "FAILED_TF $a (adopted; left to poplar)"; release "$a"; return; }
  finish "$a" "$t0"
}

ev "START TF lane driver v4 jobs=$(knob jobs_max $JOBS) threads=$(knob threads $THREADS) py_base_gb=$(knob py_base_gb $PY_BASE_GB) diamond_gb=$(knob diamond_gb $DIAMOND_GB) mem_floor_gb=$(knob mem_floor_gb $MEM_FLOOR_GB) env=$TE db=$TDB"
fbytes() { find "$1" -type f -printf '%s\n' | awk '{s += $1} END {printf "%d", s}'; }
FMDB=$(fbytes /mnt/hot/bakta_db_6.0_full)   # DB ready on TF = copy finished and the same bytes in regular files
until T "[ -e $TE.ok ] && [ -e $TDB.COPIED ] && [ \$(find $TDB -type f -printf '%s\n' | awk '{s += \$1} END {printf \"%d\", s}') = $FMDB ]"; do
  [ -e "$W/STOP" ] && exit 0; sleep 120
done
v=$(T "$TE/bin/bakta --version 2>&1 | tail -1"); [ "$v" = "bakta 1.11.4" ] || { ev "FAIL TF env: $v"; exit 1; }
ev "TF env and DB ready ($v)"
declare -A RUN=(); LASTK=""
for c in "$W"/claims/*; do   # claims from an earlier driver: adopt the job if TF has it running or finished, else release
  [ -e "$c" ] || continue; a=$(basename "$c"); u="wbtf-${a//[^A-Za-z0-9_-]/_}"
  st=$(T "if systemctl --user is-active -q $u || [ -e $R/runs/$a.rc ] || [ -d $R/runs/$a ]; then echo tf; else echo none; fi")
  if [ "$st" = tf ]; then resume "$a" & RUN[$a]=$!
  elif [ "$st" = none ]; then release "$a"; ev "released stale claim $a"
  else ev "WARN could not ask TF about claim $a; left as is"; fi
done
[ -e "$W/VALIDATED" ] || [ -e "$W/VALIDATION_FAILED" ] || { validate & RUN[__validation]=$!; }
while :; do
  for a in "${!RUN[@]}"; do kill -0 "${RUN[$a]}" 2>/dev/null || unset "RUN[$a]"; done
  [ -e "$W/STOP" ] && { ev "STOP file: driver exits after running jobs (${!RUN[*]})"; break; }
  [ -e "$W/VALIDATION_FAILED" ] && { sleep 300; continue; }
  J=$(knob jobs_max "$JOBS"); MF=$(knob mem_floor_gb "$MEM_FLOOR_GB"); MD=$(knob min_disk_gb "$MIN_DISK_GB")
  K="jobs_max=$J threads=$(knob threads "$THREADS") py_base_gb=$(knob py_base_gb $PY_BASE_GB) peak_gb_per_100mb=$(knob peak_gb_per_100mb $PEAK_GB_PER_100MB) diamond_gb=$(knob diamond_gb $DIAMOND_GB) mem_floor_gb=$MF min_disk_gb=$MD"
  [ "$K" = "$LASTK" ] || { [ -z "$LASTK" ] || ev "knobs: $K"; LASTK=$K; }
  if [ -e "$W/PAUSE" ] || [ "${#RUN[@]}" -ge "$J" ]; then sleep 60; continue; fi
  sel=$(pick) || { ev "poplar unreachable; waiting"; sleep 300; continue; }
  [ -n "$sel" ] || { sleep 900; continue; }
  read -r a s <<< "$sel"
  need=$(py_est $((s / 1000000)))
  read -r room tdisk tn tld tnp tdr tsl <<< "$(tf_room "$need")"
  [ -n "${tn:-}" ] || { sleep 120; continue; }
  # 2026-12-21 (Andrew, ~/.claude/CLAUDE.md "TF: use at most 90% of its CPU threads"; TF is also his desktop): start only if
  # TF's busy threads (load1, all projects) + this job's Python thread + the DIAMOND threads its queued jobs can still add
  # (free DIAMOND slots, at most one per job not yet searching, x threads) stay <= cpu_pct (default 90) % of nproc --all.
  th=$(knob threads "$THREADS"); cap=$(( ${tnp:-0} * $(knob cpu_pct 90) / 100 ))
  fd=$(( ${tsl:-2} - ${tdr:-0} )); [ $fd -lt 0 ] && fd=0; q=$(( ${tn:-0} - ${tdr:-0} + 1 )); [ $q -lt 0 ] && q=0; [ $q -lt $fd ] && fd=$q
  cpu=$(( ${tld:-0} + 1 + fd * th ))
  if [ "${tnp:-0}" -le 0 ] || [ "$cpu" -gt "$cap" ]; then
    [ "${WAITCPU:-}" = "$a $cpu" ] || ev "TF CPU: $a would bring TF to ~$cpu busy threads (load1 ${tld:-?} + 1 + $fd DIAMOND x $th) > cap $cap ($(knob cpu_pct 90)% of ${tnp:-?}); waiting"; WAITCPU="$a $cpu"
    sleep 120; continue
  fi
  if [ "$room" -lt "$MF" ] || [ "$tdisk" -lt "$MD" ]; then
    [ "${WAITMEM:-}" = "$a" ] || ev "TF room: $a needs ~$need GB; projected free $room GB (floor $MF), disk $tdisk GB; waiting"; WAITMEM=$a
    sleep 120; continue
  fi
  claim "$a" || { ev "claim refused for $a"; sleep 30; continue; }
  one "$a" "$s" & RUN[$a]=$!
  sleep 60
done
wait
