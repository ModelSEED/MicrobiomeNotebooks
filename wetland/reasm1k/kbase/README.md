# Wetland 1 kb re-assembly: KBase route, work stealing, GPU hand-off (2026-12-03 to 2026-12-21)

| Script | What it does |
|---|---|
| `submit.py`, `claim_and_submit.py`, `precheck_reads.py` | queue the runs as KBase MEGAHIT jobs (ledger `jobs.json`) |
| `process.py` | polls KBase, downloads finished assemblies |
| `steal.py`, `local_asm.sh`, `kbsteal_driver.sh` | take queued runs back to FM, TF or poplar and assemble them there |
| `gpu_ready.py`, `fm_gpu_workers.sh` | send collected runs to the GPU read-classification workers (prFBA `unassembled_campaign/`) |
| `gpu_contig_reads.py`, `gpu_counts_loop.sh`, `gpu_counts_sync.py` | read counts per contig from the GPU mappings |
| `gpu_map_compare.py`, `gpu_map_ties.py`, `gpu_contig_reads_strict.py` | GPU against minimap2 count checks |
| `../collect_reasm1k.sh` | collects finished runs, checks them against the KBase assembly, feeds Bakta |
| `../fm_*guard.sh`, `../wetland_renice.sh`, `../fm_autoscale.sh`, `../poplar/` | host guards and autoscalers |
| `../rerun_20261220/` | the two disk-damaged runs and the two with a truncated ENA mate |

Result: 777 of 777 runs re-assembled and classified. The scripts carry this lab's paths and hosts. The KBase token is read
from `~/.kbase/token` and is never stored here. Runs missing from `jobs.json` are not published by `gpu_ready.py`; add them to
poplar's `kbase_ready.tsv` by hand.
