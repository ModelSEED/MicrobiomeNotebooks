#!/usr/bin/env bash
# FM helper for the wetland Bakta run on poplar (2026-12-06, CST). Andrew, ~11:00 AM CST: "add bakta jobs to FM's queue
# and copy the bakta database to FM for this to proceed"; ~11:10 AM CST he approved the Bakta env on FM
# (salterns_rollout_local/envs/bakta_1.11.4, built from poplar's env package list: bakta 1.11.4, AMRFinderPlus 4.0.23,
# DIAMOND 2.2.9) and the plan below.
#
# poplar's driver (/scratch1/afreiburger/wetland_bakta_asm/run_bakta_assemblies.sh) works through inputs/*.fna in
# glob (alphabetical) order and skips any assembly whose runs/<asm>/DONE exists when it reaches it. This helper takes
# assemblies from the far END of poplar's unstarted list and never within MARGIN of poplar's frontier, runs Bakta with
# poplar's exact command (MODE=coding flags, --meta, table 11, --keep-contig-headers, --skip-plot), and copies the
# result into poplar's runs/<asm>/ with DONE, MODE and HOST=FM, in that order, so poplar's driver and everything
# downstream sees a normal finished run. A claim marker runs/<asm>.FM_CLAIMED on poplar shows what FM holds (poplar's
# driver does not read it). If poplar has started an assembly by the time FM finishes, poplar's result wins and FM's
# copy stays on FM (CONFLICT in the events). A failure on FM is left to poplar (claim released, nothing written there).
#
# All poplar access goes through the existing ControlMaster (BatchMode: no new ANL login); while poplar is unreachable
# the helper waits. Touch $W/PAUSE to stop new starts (running jobs finish); fm_bakta_stop.sh stops everything and
# releases the claims. Jobs: JOBS x THREADS, each in its own scope with MemoryMax; a new job starts only while
# MemAvailable >= MIN_AVAIL_GIB. Inputs above MAX_MB are left to poplar (Bakta's RSS reached 55-72 GB on poplar's
# big assemblies).
# Live knobs (2026-12-16, Andrew: "TF and FM are very undersubscribed and should be more heavily utilized"): the
# files $W/jobs_max, $W/min_avail_gib and $W/min_disk_gb, if present, override JOBS, MIN_AVAIL_GIB and MIN_DISK_GB
# each loop, so concurrency changes need no restart. New starts also stop while $W's drive has < MIN_DISK_GB free
# (FM keeps a copy of every result, ~0.84 GB each, on /mnt/hot, which other projects use too).
set -uo pipefail
W=${W:-/mnt/hot/wetland_bakta_fm}
B=/scratch1/afreiburger/wetland_bakta_asm
E=$HOME/Documents/salterns_rollout_local/envs/bakta_1.11.4
DB=/mnt/hot/bakta_db_6.0_full
LOCAL_IN=$HOME/gtdbtk_kbase/assemblies
JOBS=${JOBS:-2}; THREADS=${THREADS:-16}; MEM=${MEM:-90G}; MIN_AVAIL_GIB=${MIN_AVAIL_GIB:-100}
MARGIN=${MARGIN:-60}; MAX_MB=${MAX_MB:-200}; NICE=${NICE:-5}; MIN_DISK_GB=${MIN_DISK_GB:-100}
MODE=coding; SKIP="--skip-trna --skip-tmrna --skip-rrna --skip-ncrna --skip-ncrna-region --skip-crispr"
P() { ssh -o BatchMode=yes -o ConnectTimeout=20 poplar "$@"; }
mkdir -p "$W"/{runs,logs,inputs,tmp,claims,failed,conflict}
ev() { echo "[$(date '+%F %T %Z')] $*" >> "$W/events.log"; }
avail() { awk '/MemAvailable/ {printf "%d", $2 / 1048576}' /proc/meminfo; }
dfree() { df -BG --output=avail "$W" | tail -1 | tr -dc 0-9; }
knob() { local v; v=$(grep -o -m1 "[0-9][0-9]*" "$W/$1" 2>/dev/null | head -1); echo "${v:-$2}"; }   # $W/<name> overrides default $2
# Projected memory (2026-12-16, revised 1:10 PM CST): a Bakta job's peak grows with its input (measured: 92 MB -> 26.7 GB,
# 103 -> 21.5, 116 -> 26.5, 184 -> 39.9), estimated as PEAK_BASE_GB + PEAK_GB_PER_100MB * MB / 100. Every running Bakta scope
# on FM (all lanes: wbfm-*) may still grow to max(its estimate, its peak so far), except jobs already writing their outputs
# (<prefix>.tsv exists), which are past their peaks. A new job starts only if MEM_FLOOR_GB (Andrew's 20 GB on FM) would
# still be free with all of that plus the new job's own estimate.
# Memory model v3 (2026-12-16 ~2:05 PM CST, after Andrew asked what the 40 GB per job was based on): the earlier numbers
# were cgroup MemoryPeak, which counts page cache (the 46 GB psc.dmnd and 42 GB bakta.db read through each job's
# cgroup; reclaimable, and shared between jobs). Anonymous memory is what can run a machine out: the DIAMOND child
# peaks at ~8.6-10.4 GB (FM, 12 threads) and the Bakta Python process at ~0.04 GB per MB of input (poplar VmHWM:
# 141 MB -> 5.3 GB, 693 -> 27.9, 1053 -> 42.3, 1487 -> 57.4, 1772 -> 73.5 GB). Estimate: 12 GB + 0.05 GB/MB; running
# jobs are counted by their anon memory (memory.stat), not MemoryCurrent/MemoryPeak.
PEAK_BASE_GB=${PEAK_BASE_GB:-12}; PEAK_GB_PER_100MB=${PEAK_GB_PER_100MB:-5}; MEM_FLOOR_GB=${MEM_FLOOR_GB:-20}
est_gb() { echo $(( $(knob peak_base_gb "$PEAK_BASE_GB") + ($(knob peak_gb_per_100mb "$PEAK_GB_PER_100MB") * $1 + 99) / 100 )); }
job_info() {   # scope -> "input output_dir prefix" of its bakta command
  local cg p r
  cg=$(systemctl --user show -p ControlGroup --value "$1" 2>/dev/null)
  for p in $(cat "/sys/fs/cgroup$cg/cgroup.procs" 2>/dev/null); do
    r=$(tr '\0' '\n' < "/proc/$p/cmdline" 2>/dev/null | awk 'q == "--output" {o = $0} q == "--prefix" {x = $0} {q = $0; l = $0}
         END {if (o != "") print l, o, x}')
    [ -n "$r" ] && { echo "$r"; return; }
  done
}
mem_room() {   # $1 = the new job's estimated peak; prints GB left at the projected peak
  local rem=0 u cur inp out pre e t cg
  for u in $(systemctl --user list-units --no-legend --plain "wbfm-*" 2>/dev/null | awk '{print $1}'); do
    cg=$(systemctl --user show -p ControlGroup --value "$u" 2>/dev/null)
    cur=$(awk '$1 == "anon" {print $2}' "/sys/fs/cgroup$cg/memory.stat" 2>/dev/null); [[ $cur =~ ^[0-9]+$ ]] || cur=0
    cur=$((cur / 1073741824))
    read -r inp out pre <<< "$(job_info "$u")"
    [ -n "${out:-}" ] && [ -s "$out/$pre.tsv" ] && continue            # writing outputs: past its peaks
    if [ -n "${inp:-}" ] && [ -e "$inp" ]; then e=$(est_gb $(( $(stat -c %s "$inp") / 1000000 ))); else e=$(est_gb "$MAX_MB"); fi
    t=$((e - cur)); [ $t -gt 0 ] && rem=$((rem + t))
  done
  echo $(( $(avail) - rem - $1 ))
}
exec 9> "$W/driver.lock"; flock -n 9 || { echo "another FM driver is running"; exit 1; }
[ "$("$E/bin/bakta" --version 2>&1 | tail -1)" = "bakta 1.11.4" ] || { ev "FAIL wrong bakta"; exit 1; }

release() {   # $1 asm: drop FM's claim here and on poplar
  rm -f "$W/claims/$1"; P "rm -f $B/runs/$1.FM_CLAIMED" || ev "WARN could not remove poplar claim for $1"
}

# a claim left by an earlier stop (no FM result): release it, so the assembly can be chosen again
for c in "$W"/claims/*; do
  [ -e "$c" ] || continue; a=$(basename "$c")
  [ -e "$W/runs/$a/DONE.fm" ] || { rm -rf "$W/runs/$a.tmp" "$W/tmp/$a"; release "$a"; ev "released stale claim $a"; }
done

# Live pick knobs (2026-12-17, Documents session; Andrew: "the cpu load is falling again on TF and FM"): $W/margin and
# $W/max_mb override MARGIN and MAX_MB each pick; with $W/smallest_first = 1 the smallest candidate beyond the margin is
# taken instead of the farthest one. Bakta is memory-bound on FM/TF (~0.04 GB of Python per MB of input, mostly one
# core), so small inputs give about twice the CPU per GB there; poplar's lane B (> 200 MB, far end) takes the big ones.
pick() {   # print "asm bytes" of the next assembly for FM, or nothing
  local list n mg mx
  mg=$(knob margin "$MARGIN"); mx=$(knob max_mb "$MAX_MB")
  list=$(P "cd $B && for f in inputs/*.fna; do a=\$(basename \$f .fna); [ -e runs/\$a/DONE ] && continue
          [ -e runs/\$a.tmp ] && continue; [ -e logs/\$a.stdout ] && continue; [ -e runs/\$a.FM_CLAIMED ] && continue
          [ -e runs/\$a.FAILED ] && continue; echo \"\$a \$(stat -c %s \$f)\"; done") || return 1
  local n; n=$(printf '%s\n' "$list" | grep -c .)
  [ "$n" -gt "$mg" ] || { ev "no pick: $n unstarted on poplar <= margin $mg"; return 0; }
  # candidates: beyond the margin, not failed on FM, not above MAX_MB; the last one (farthest from poplar's frontier)
  printf '%s\n' "$list" | tail -n $((n - mg)) | while read -r a s; do
    [ -e "$W/failed/$a" ] && continue; [ -e "$W/claims/$a" ] && continue
    if [ "$s" -le $((mx * 1000000)) ]; then echo "$a $s"; fi   # if, not &&: under pipefail a trailing big input would fail pick (12-06)
  done | if [ "$(knob smallest_first 0)" = 1 ]; then sort -k2,2n | awk 'NR == 1'; else tail -n 1; fi
}

claim() {   # atomic claim on poplar; refuses if poplar has started or finished it meanwhile
  P "cd $B && { [ -e runs/$1/DONE ] || [ -e runs/$1.tmp ] || [ -e logs/$1.stdout ]; } && exit 3
     set -o noclobber; echo \"FM \$(date '+%F %T')\" > runs/$1.FM_CLAIMED" || return 1
  touch "$W/claims/$1"
}

input_for() {   # local path of the input, checked against poplar's size; fetched from poplar if FM lacks it
  local a=$1 s=$2 f=$LOCAL_IN/$1.fna
  if [ -e "$f" ] && [ "$(stat -c %s "$f")" = "$s" ]; then echo "$f"; return 0; fi
  f=$W/inputs/$a.fna
  [ -e "$f" ] && [ "$(stat -c %s "$f")" = "$s" ] && { echo "$f"; return 0; }
  rsync -a "poplar:$B/inputs/$a.fna" "$f" >/dev/null 2>&1 && [ "$(stat -c %s "$f")" = "$s" ] && { echo "$f"; return 0; }
  return 1
}

one() {   # run Bakta on FM, then hand the result to poplar
  local a=$1 s=$2 f out=$W/runs/$1 t0 rc secs
  f=$(input_for "$a" "$s") || { ev "FAILED_FM $a: input not available"; touch "$W/failed/$a"; release "$a"; return; }
  rm -rf "$out" "$out.tmp" "$W/tmp/$a"; mkdir -p "$W/tmp/$a"; t0=$(date +%s)
  ev "START $a ($((s / 1000000)) MB)"
  systemd-run --user --scope -q --unit "wbfm-${a//[^A-Za-z0-9_-]/_}" -p MemoryMax="$MEM" -p MemorySwapMax=0 \
    nice -n "$NICE" env PATH="$E/bin:$PATH" bakta --db "$DB" --output "$out.tmp" --prefix "$a" --keep-contig-headers \
    --meta --translation-table 11 --threads "$THREADS" --skip-plot $SKIP --tmp-dir "$W/tmp/$a" "$f" \
    > "$W/logs/$a.stdout" 2>&1
  rc=$?; rm -rf "$W/tmp/$a"; secs=$(( $(date +%s) - t0 ))
  if ! { [ $rc -eq 0 ] && [ -s "$out.tmp/$a.tsv" ] && [ -s "$out.tmp/$a.json" ]; }; then
    { echo "rc=$rc after ${secs}s"; tail -5 "$W/logs/$a.stdout"; } > "$W/failed/$a"
    ev "FAILED_FM $a rc=$rc ${secs}s (left to poplar)"; rm -rf "$out.tmp"; release "$a"; return
  fi
  mv "$out.tmp" "$out" && echo "$secs" > "$out/DONE.fm"
  # hand-off: only if poplar has not started it; copy, then DONE/MODE/HOST last, as poplar's driver writes them
  local st=""
  until [ -n "$st" ]; do   # wait while poplar is unreachable
    st=$(P "cd $B && if [ -e runs/$a ] || [ -e runs/$a.tmp ] || [ -e logs/$a.stdout ]; then echo started; else echo free; fi")
    [ -n "$st" ] || sleep 300
  done
  if [ "$st" = started ]; then
    mv "$out" "$W/conflict/$a"; ev "CONFLICT $a: poplar has started or finished it; FM result kept in conflict/"
    release "$a"; return
  fi
  local ok=0
  for try in 1 2 3 4; do
    rsync -a --exclude DONE.fm "$out/" "poplar:$B/runs/$a.fmcopy/" && rsync -a "$W/logs/$a.stdout" "poplar:$B/logs/$a.fm.stdout" \
      && ok=1 && break
    sleep $((try * 60))
  done
  [ $ok = 1 ] || { ev "WARN $a: copy to poplar failed; result stays in $out (claim kept)"; return; }
  if P "cd $B && [ ! -e runs/$a ] && mv runs/$a.fmcopy runs/$a && echo $secs > runs/$a/DONE && echo $MODE > runs/$a/MODE \
        && echo FM > runs/$a/HOST && rm -f runs/$a.FM_CLAIMED \
        && echo \"[\$(date '+%F %T')] DONE $a ${secs}s host=FM\" >> bakta_asm.events"; then
    rm -f "$W/claims/$a"; ev "DONE $a ${secs}s -> poplar runs/$a"
  else
    ev "WARN $a: hand-off on poplar refused (runs/$a appeared?); FM result in $out, poplar copy in runs/$a.fmcopy"
  fi
}

ev "START driver jobs=$(knob jobs_max $JOBS) threads=$THREADS mem=$MEM margin=$MARGIN max_mb=$MAX_MB nice=$NICE db=$DB min_avail_gib=$(knob min_avail_gib $MIN_AVAIL_GIB) min_disk_gb=$(knob min_disk_gb $MIN_DISK_GB) peak_base_gb=$(knob peak_base_gb $PEAK_BASE_GB) peak_gb_per_100mb=$(knob peak_gb_per_100mb $PEAK_GB_PER_100MB) mem_floor_gb=$(knob mem_floor_gb $MEM_FLOOR_GB) W=$W"
until [ -e "$DB.COPIED" ]; do sleep 120; done
declare -A RUN=(); LASTK=""
while :; do
  for a in "${!RUN[@]}"; do kill -0 "${RUN[$a]}" 2>/dev/null || unset "RUN[$a]"; done
  if [ -e "$W/STOP" ]; then ev "STOP file: driver exits (running jobs: ${!RUN[*]})"; break; fi
  J=$(knob jobs_max "$JOBS"); MA=$(knob min_avail_gib "$MIN_AVAIL_GIB"); MD=$(knob min_disk_gb "$MIN_DISK_GB")
  MF=$(knob mem_floor_gb "$MEM_FLOOR_GB")
  K="jobs_max=$J min_avail_gib=$MA min_disk_gb=$MD peak_base_gb=$(knob peak_base_gb $PEAK_BASE_GB) peak_gb_per_100mb=$(knob peak_gb_per_100mb $PEAK_GB_PER_100MB) mem_floor_gb=$MF"; [ "$K" = "$LASTK" ] || { [ -z "$LASTK" ] || ev "knobs: $K"; LASTK=$K; }
  DF=$(dfree); if [ -n "$DF" ] && [ "$DF" -lt "$MD" ]; then
    [ -e "$W/.disk_floor" ] || { ev "DISK floor: $DF GB free < $MD GB on $W; no new starts"; touch "$W/.disk_floor"; }
    sleep 300; continue
  elif [ -e "$W/.disk_floor" ]; then rm -f "$W/.disk_floor"; ev "DISK ok again: $DF GB free"; fi
  if [ -e "$W/PAUSE" ] || [ "${#RUN[@]}" -ge "$J" ] || [ "$(avail)" -lt "$MA" ]; then sleep 60; continue; fi
  sel=$(pick) || { ev "poplar unreachable; waiting"; sleep 300; continue; }
  [ -n "$sel" ] || { sleep 900; continue; }
  read -r a s <<< "$sel"
  need=$(est_gb $((s / 1000000))); room=$(mem_room "$need")
  if [ "$room" -lt "$MF" ]; then
    [ "${WAITMEM:-}" = "$a" ] || ev "memory: $a needs ~$need GB; projected free would be $room GB < $MF; waiting"; WAITMEM=$a; sleep 120; continue
  fi
  claim "$a" || { ev "claim refused for $a"; sleep 30; continue; }
  one "$a" "$s" & RUN[$a]=$!
  sleep 30
done
wait
