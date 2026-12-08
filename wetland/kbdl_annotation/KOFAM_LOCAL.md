# KOFAMSCAN on poplar (KBDL) + FM + TF (local pyhmmer)

Started 2026-12-08 at Andrew's request ("restart it if it is dead ... queue this work to Poplar, FM, and TF to accelerate
the effort").

## Why
- **KBDL is slow.** It runs KofamScan single-threaded, one MAG per job, with at most 10 jobs at a time. That is about 18
  min of fixed cost per MAG plus about 0.75 s per gene, so roughly 120 MAGs a day.
- **The KBDL sweep had stopped.** RAST finished on 2026-12-04 at 23:19, and `kofam_widen_after_rast.sh` then stopped the
  KOFAMSCAN sweep. Its restart died at once with an empty token (AssertionError). The sweep was restarted on 2026-12-08
  at 07:51 with 10 in flight.
- **KBase is no alternative.** It has no KofamScan app. `kb_DRAM` takes 24-45 min per MAG, one MAG at a time, and calls
  its own Prodigal genes rather than the KBDL Bakta genes.

## How
| piece | where | what |
|---|---|---|
| `kbdl_annotation_sweep.py` | poplar | KBDL sweep; submits only `pending` rows, in MAG-name order |
| `kofam_local_ledger.py` | poplar | `claim` moves whole species clusters (largest first) to state `local`. It never claims the first 50 pending rows by name (the sweep's next jobs). `mark-done` sets `local` -> `local_done` |
| `export_proteins.py` | poplar | per MAG `<feature id>\t<protein>` from `GET /objects/{genome}/content`, in KBDL's gene order |
| `kofam_local.py` | FM, TF | pyhmmer 0.12.1 (HMMER 3.4) on batches of about 150k proteins, kept within species clusters; identical proteins are searched once |
| `kofam_dispatch.py` | FM | every 15 min: pulls TF results, pushes all results to poplar `kofam_local_results/`, runs `mark-done`, and tops each host's backlog up to FM 800 / TF 500 MAGs |
| `compare_kofam.py` | any | compares local results with KBDL results, MAG by MAG |

**Exactness.** The local runner reproduces KofamScan 1.3.0 as follows:
- every `*.hmm` in `profiles/2025-11-03`;
- `hmmsearch -T 0` reporting;
- full or best-domain score according to `score_type`, rounded to 1 decimal as in tblout, and `*` when the score is at
  least the threshold;
- hits per gene in descending score;
- KBUtilLib's KO + FUNCTION terms (`ko_function_map.tsv`), with KBDL's fan-out to genes that share a protein hash.

Bit scores don't depend on the other sequences in the search, so batching changes no call.

**Validation (2026-12-08).** On 30 random MAGs KBDL had already finished (89,078 genes), 29 were byte-identical. The 30th
differed only in the order of tied-score KOs, which KofamScan's own sort leaves arbitrary. Both sides had 38,167 KO
terms.

## Where things are
- **poplar:** `/scratch/afreiburger/wetland_kbdl_build/`, containing:
  - `kofam_ledger.sqlite`: states `done` (KBDL), `local`, `local_done`;
  - `kofam_results/`: KBDL results;
  - `kofam_local_results/`: local results, with a `<mag>.prov.json` per MAG;
  - `kofam_local/`: proteins, clusters and claim lists.
- **FM:** `/mnt/hot/wetland_kofam_local/`. systemd user units `wetland-kofam-fm` (16 threads, nice 5) and
  `wetland-kofam-dispatch`; logs in `logs/`.
- **TF:** `~/tf_runs/wetland_kofam/` (venv `~/venvs/kofam`), 8 threads, nice 5, `logs/worker_TF.log`.
- **Stop:** `touch STOP_FM` / `STOP_TF` (each worker finishes its batch, then exits), `touch STOP_DISPATCH` (FM work
  dir). Claimed but unfinished MAGs stay `local`. To return them to KBDL, set those rows back to `pending`.
- **Final set:** `kofam_results/` plus `kofam_local_results/`. The 49 MAGs without a verified KBDL genome are excluded,
  as in the KBDL sweep.
