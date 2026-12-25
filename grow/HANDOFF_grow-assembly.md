# Handoff: GROW assembly / binning (written 2026-11-29, ~2 PM CST)

This note is for the session that continues this work from the "MicrobiomeNotebooks-grow" Remote Control server, so approval prompts reach the user's app. The two watchers are systemd user scopes: they keep running whether or not any Claude session is open. Nothing here needs to be restarted to take over.

## Read first

| file | what |
|---|---|
| `assembly_binning_2026/BRIEF.md` | the original brief |
| `assembly_binning_2026/README.md` | per-sample driver (ws 276048): design, History (newest last), below-floor exception |
| `multisample_binning_2026/README.md` | sitecov driver (ws 277632): site multi-sample coverage + 8 co-assemblies, History |
| `hybrid/README.md` | hybrid local/KBase mode: what runs where, gate, FM/TF/poplar rules, no duplicates, TF binners, pilots |
| memory `grow-mucc-data-inventory.md` | the condensed rules and decisions (auto-loaded via MEMORY.md) |

## State (2026-11-29, 2 PM CST)

**Per-sample (`assembly_binning_2026/`, ws 276048).** It is done: 131 samples ran assembly → binners → DAS Tool → extract → CheckM → GTDB-Tk (2,202 MAGs), and the tables are in `assembly_binning_2026/gtdbtk/`. The one exception is the two below-floor samples (user decision 2026-11-29, see the README section "Below-floor assemblies"):
- **NASQAN2011_239:** its assembly `276048/676/1` (3.01 Mbp) was accepted under a 1 Mbp per-sample floor (`FLOOR_EXCEPTIONS` in `pipeline.py`).
- **NASQAN2016_060:** `276048/1539/1` (9.31 Mbp), accepted the same way.
- **Their chain:**
  - CONCOCT: done for both.
  - MaxBin2: on FM (060) and TF (239).
  - MetaBAT2: on FM (239) and KBase (060).
  - DAS Tool, extract and CheckM then run locally; their pilots have already passed, so these run without the one-at-a-time limit.
- **Their GTDB-Tk:** task `gtdbtk:BELOW_FLOOR`, a separate small batch.
  - It starts once both samples' CheckM is collected, and never alongside another GTDB-Tk run.
  - Output: `~/gtdbtk_kbase/grow_assembly_2026_belowfloor/` (scope `gtdbtk-grow-assembly-belowfloor`), with summaries copied to `assembly_binning_2026/gtdbtk_belowfloor/`.
  - When it finishes, the driver writes `assembly_binning_2026/below_floor_mags.tsv`, which tags each of those MAGs `below_floor_assembly=True`. A sample may yield zero MAGs (then the task ends `empty`).
  - ETA: this evening or tonight.
- **Update 2026-11-30, 6:47 AM CST:** done. It had stalled on a stale salterns ledger path (salterns moved to `~/Documents/salterns`); fixed in `pipeline.py`. 4 MAGs (1 from 239, 3 from 060), listed in the README section and `below_floor_mags.tsv`. Per-sample is complete.

**Sitecov (`multisample_binning_2026/`, ws 277632).** Merge, co-assembly, MetaBAT2 and CONCOCT are done (74 each).
- **MaxBin2:** 14 live, 59 pending.
  - FM pilot: NASQAN2015_150.
  - TF re-pilot: NASQAN2016_159, after the 11-29 TF `python` fix.
  - KBase extreme: 12 jobs.
  - Once each pilot is `done`, FM and TF fan out.
- **NASQAN2011_239.sitecov:** unblocked 11-29; its MetaBAT2 was submitted.
- **Next stages:** DAS Tool / extract / CheckM (73 pending) follow MaxBin2. Extract and CheckM have not passed a sitecov pilot yet, so the first one of each runs alone. Then come the two GTDB-Tk batches, 'sitecov' and 'coassembly' (scope `gtdbtk-grow-sitecov`, one at a time).
- **ETA, rough:** MaxBin2 for 73 units at ~12–15 concurrent; KBase MaxBin2 has run a median of 13 h per-sample and 25 h sitecov. That puts MaxBin2 finishing around Dec 2–4, the local stages within a day after, then GTDB-Tk.
- **Comparison:** `multisample_binning_2026/compare.py` writes `comparison/` and can run any time. Since 11-29 it flags the below-floor samples (`below_floor_assembly` column) and leaves them out of the pooled distributions.

**deadrun metaSPAdes pilot (B, done 11-29).** GTDB-Tk on the 11 superseded metaSPAdes MAGs is in `assembly_binning_2026/work/superseded_metaspades/gtdbtk_deadrun_metaspades/`. The comparison with the 13 MEGAHIT MAGs is in `.../comparison/README.md`: 8 genomes are shared, 3 are only in metaSPAdes and 5 only in MEGAHIT. The KBase copies `metaSPAdes_pilot.*` were not touched.

**poplar:** idle (no runs in `/scratch1/afreiburger/grow_hybrid_stage/runs/` or `/scratch/afreiburger/grow_hybrid/runs/`). All assemblies are done.

**Update 2026-12-02, 6:50 AM CST: sitecov is complete too.** All 75 units are through CheckM, and both GTDB-Tk batches are done (sitecov 929 MAGs, co-assembly 215), with summaries in `multisample_binning_2026/gtdbtk/`. The final `compare.py` run is in `comparison/`, and its results are in the README History. The watchers still run but have nothing left to do; whether to stop them is the user's decision.

**Update 2026-12-03:** both watchers are gone (they ended with FM's Dec 2 shutdown and reboots) and there is nothing left for them to do, so do not restart them. The 3,350 new MAGs (2,206 per-sample + 929 sitecov + 215 co-assembly) were dereplicated with skani 0.3.2 into 2,211 genomes at 99% ANI and 1,559 species at 95%: `multisample_binning_2026/comparison/mag_clusters_skani.tsv`.

## Watchers

| driver | scope | python PID (2026-11-29) | log |
|---|---|---|---|
| per-sample | `grow-assembly-watch-20261130t124722z` (since 11-30) | `pgrep` as below, cwd `assembly_binning_2026` | `assembly_binning_2026/watch.log` |
| sitecov | `grow-sitecov-watch-20261129t193951z` | `pgrep -f '[p]ipeline.py watch'` with cwd `multisample_binning_2026` | `multisample_binning_2026/watch.log` |

- Each cycle is 30 min (`watch --through gtdbtk --interval 1800`).
- Older `grow-*-watch-*` scopes may still be active. They hold only adopted local workers (`hw.py` processes and their children: MaxBin2, scp to TF), never a second `pipeline.py`. Leave them; they end when their workers end.
- Status without touching anything: `~/Documents/py_venv/bin/python pipeline.py status` in either driver dir. Never run `advance` while a watcher is up; the ledger lock refuses it anyway.
- **Restart** (to load code changes). Only by PID, only while the watcher sleeps, and check the cwd first:
  ```bash
  cd ~/Documents/MicrobiomeNotebooks/grow
  for p in $(pgrep -f "[p]ipeline.py watch"); do c=$(readlink /proc/$p/cwd); echo $p $c $(cat /proc/$p/comm) $(cat /proc/$p/wchan); done
  # kill only a python PID whose cwd is grow/assembly_binning_2026 or grow/multisample_binning_2026 and wchan is hrtimer_nanosleep
  D=multisample_binning_2026; N=grow-sitecov-watch    # or assembly_binning_2026 / grow-assembly-watch
  U=$N-$(date -u +%Y%m%dt%H%M%Sz); (cd $D && setsid nohup systemd-run --user --scope --unit=$U -p OOMPolicy=continue \
     -p ManagedOOMPreference=avoid ~/Documents/py_venv/bin/python -u pipeline.py watch --through gtdbtk --interval 1800 \
     >> watch.log 2>&1 < /dev/null &)
  ```
- To edit a ledger, stop that watcher first (as above), hold `ledger.json.lock` (flock), back up to `ledger.pre_<what>_<date>.json`, write atomically, then restart.

## Rules

**Never:**
- Use any interpreter but `~/Documents/py_venv/bin/python` (python3 on poplar is fine for its runner).
- Print the KBase token (`~/.kbase/token`), copy it to TF, or write it to a file on poplar. poplar gets it on stdin into an environment variable. Don't touch `/scratch/afreiburger/kbase_token.txt`.
- Edit the metag-hybrid Snakefile, config or envs.
- Write the import ledger, or stop other watchers (salterns, import).
- Use self-matching `pkill -f` / `pgrep -f` patterns (use the `[x]` bracket trick and check PIDs).

**Routing:**
- **Routes:** assemblies go FM (≤ 16 GB gz, one at a time, watchdog 120 GB RSS / 20 GB MemAvailable floor), then poplar (≤ 5 jobs / 160 threads, nice 10), then KBase. Binners go FM share, then TF (MaxBin2 / CONCOCT incl. mapping; FM only ships reads), then KBase (extreme / bigmem as the fallback queue). A queued KBase job is taken over (cancel + EE2-confirmed) when a local route frees.
- **FM:** ≤ 48 threads / 160 GB for our steps, ≥ 100 GB free disk, and no new FM step while any GTDB-Tk scope is active (`hybrid/gate.py` `GTDBTK_SCOPES`). TF: ≤ 20 threads / 50 GB, nice 10, no token. Shares: per-sample 36 / 120, sitecov 12 / 40; each borrows the other's idle share only while the other reports nothing waiting.
- **Small residual (11-29):** a driver with fewer than 10 heavy (assemble / binner) tasks left reports nothing waiting (glue `SMALL_RESIDUAL`). Sitecov's KBase caps drop to 3/6/6 only while per-sample has ≥ 10 such tasks (`PS_BUSY_MIN`). Otherwise sitecov uses the totals 12/20/15 minus per-sample's live jobs.

**No duplicated work (user-confirmed 11-25):**
- Each task has one live attempt across KBase / FM / TF / poplar.
- A local start needs EE2 to confirm the cancel. Nothing is submitted to KBase while a local attempt is live or pending push.
- A dedup sweep runs every cycle, plus a pre-push check (first validated version wins; the other is recorded `superseded`). `hybrid/dup_audit.py` (exit 0 = clean) can be run any time.

**Pilots:**
- The first local step of each stage runs alone until one is `done` (`hybrid_pilot_ok` in the ledger).
- A failed pilot holds only its own route: FM `<stage>`, TF `<stage>@TF`, poplar `assemble@poplar`. KBase always stays open for binners (fixed 11-29).
- To release a hold after fixing the cause, set `"pilot_cleared": true` on the failed attempt (watcher stopped) and remove `hybrid_held.<stage>`.

**GTDB-Tk:** 2.8.0 / R232 local (`~/gtdbtk_kbase/env.sh`). Never two runs at once: the scopes are `gtdbtk-grow-assembly`, `-assembly-belowfloor`, `-grow-sitecov`, `-grow-metaspades` and `gtdbtk-salterns-reassembly`, and the drivers check these plus any classify_wf or pplacer process. MemoryMax 170G, MemAvailable ≥ 150 GB to start.

**Priorities:** wetland is highest and GROW lowest (memory `project-priority-order.md`). renice / SCHED_IDLE is one-way here (no sudo), so confirm first.

**Reporting:** times in CST; record user decisions as user-confirmed (date) in `hybrid/README.md`, both driver READMEs (History) and the memory file. No commits unless asked. GROW code was committed on 11-29 as 367521d5 (local, not pushed); edits after 1:20 PM CST are uncommitted (below-floor, small residual, compare.py, manifest notes).

## In flight / to watch

1. **Sitecov MaxBin2 pilots:**
   - FM pilot NASQAN2015_150: once it is `done`, FM fans out.
   - TF re-pilot NASQAN2016_159: once it is `done`, `maxbin@TF` is set and TF fans out. If it fails again, look at `work/hybrid/maxbin/<unit>/attempt*/worker.log` and `maxbin.log`.
   - The same applies to per-sample's TF MaxBin2 for NASQAN2011_239.
2. ~~Below-floor samples~~: done 11-30 (4 MAGs; README updated).
3. **Sitecov extract / CheckM pilots** (first one of each runs alone), then the sitecov and co-assembly GTDB-Tk batches.
4. **Final comparison:** `compare.py` once sitecov CheckM is collected; the co-assembly vs sitecov union.

## Open decisions (none blocking)

- Whether the below-floor samples' MAGs (if any) are pushed into the same KBase MAG sets or kept separate. Currently they are tagged, not separated, in KBase.
- The redbuttecreek_0086.sitecov CONCOCT TF failure (11-28: rc 1 before any mapping output; TF deleted its run dir). It was retried on FM and completed; the cause is unknown. TF run dirs are removed after copy-back, so a failure's logs exist only if they made it into `result.tar`.
