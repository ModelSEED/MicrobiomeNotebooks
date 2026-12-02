# Wetland MAG Scope Report

Updated 2 December 2026 · first edition 24 November 2026 (Claude Docs report https://claude.ai/artifact/Y56z6pBeSM1M8DWg9DqpSR). The MAG numbers are unchanged since census run 4; this edition adds the assembly route (1 kb re-assembly, whole-assembly annotation) and the status of the running jobs. Methods are in `METHODS.md`.

The census holds **13,164 MAGs** from 713 of the 781 imported peatland, wetland and permafrost metagenomes, collected at 85 sites in 16 countries. CheckM2 rates 4,304 of them high quality and 7,011 medium.

**6,658 MAGs (50.6%)** fall in a GTDB R232 species. Matching against the novel-genome database `novel_all_representatives` places **1,192 more (9.1%)** in species already recovered by other metagenome studies. That leaves **5,314 (40.4%)** with no species-level match anywhere.

## Scope

The census covers every MAG recovered from the 781 runs imported into KBase. The other 619 runs in the sample metadata were left out on purpose.

| Stage | Count | Notes |
| --- | --- | --- |
| Runs in the sample metadata | 1,400 | Peatlands 884, Wetlands 423, Permafrost regions 93; 17 countries |
| Imported into KBase (narrative 261700) | 781 | Paired-end read libraries |
| Assembled (MEGAHIT) | 781 | 770 in June; the 11 that had failed were re-assembled on 2026-11-15/16 |
| Assemblies that yielded MAGs | 713 | 68 assemblies gave no bin passing DAS Tool |
| MAGs (narrative 272312) | 13,164 | 12,859 from the first pass + 305 from the 11 re-assemblies (run 4) |
| BioProjects with MAGs | 379 |  |

**Runs left out (619):**

- **612 runs whose BioSample already has MAGs in SPIRE v1.** They were skipped at import so as not to re-derive MAGs SPIRE has already published. Their SPIRE MAGs are partly visible to the census through the novel-genome database (see below).
- **7 runs with no INSDC accession** (BioProject "This study"; Hainan, Guangdong and Liaoning sites), which cannot be fetched.

**Admission rule for a MAG:** a DAS Tool consensus bin with single-copy-gene completeness of at least 50% and contamination below 10%. A quality tier is then assigned by CheckM2, below.

## Processing pipeline

Every MAG went through the same pipeline: assembly and binning in KBase, then taxonomy, quality and a skani census, then annotation. Since 2026-11-29 a second route works on whole assemblies, so the sequence and reads the MAGs miss are processed too (next section).

![Processing pipeline](Wetland_MAG_Scope_Report_figures/pipeline.png)

*processing pipeline · top: MAG route (complete); bottom: assembly route (running; unbinned-contig step not started)*

- **Where each step runs:** steps 1–4 run as KBase apps. GTDB-Tk runs on the local workstation and CheckM2, the census searches, DRAM2 and Bakta run on poplar; results are written back to KBase or KBDL.
- **Annotation:** DRAM2 and Bakta annotate the coding and non-coding genes of the 1,206 representatives, and TRANSYT annotated the transporters of 1,202 of them through KBDL (the other 4 lack a KBDL genome). KBDL built 13,115 of the 13,164 MAGs with Bakta gene calls; 49 wait on a fix for a Bakta edge case. KBDL stores no CDS functions yet.
- **Run 4:** the 11 libraries whose first assembly failed were re-assembled and pushed through every step. That added 305 MAGs on 2026-11-24.

## Quality

CheckM2 puts **4,304 MAGs (32.7%) in the high tier** and 11,315 (86.0%) at medium or better. Median completeness is 87.2% and median contamination 2.4%.

| Estimator | High (>90% / <5%) | Medium (≥50% / <10%) | Low |
| --- | --- | --- | --- |
| CheckM2 1.1.0 (`--allmodels`, model CheckM2 chose) | 4,304 | 7,011 | 1,849 |
| CheckM v1 (KBase kb\_Msuite) | 3,920 | 7,003 | 2,241 |
| DAS Tool single-copy genes (the admission filter) | 4,329 | 8,835 | 0 |

- **Tiers** are completeness / contamination thresholds in the MIMAG style. rRNA and tRNA are not yet required: Bakta and DRAM2 have called them for all 1,206 representatives, and KBDL for 13,115 of the 13,164 MAGs.
- **CheckM2 is the census estimate.** It used its specific (neural network) model for 2,244 MAGs and the general model for 10,920.
- **CheckM v1 under-rates reduced genomes.** Of 489 CPR (Patescibacteriota) MAGs, 18.2% pass >70% / <10% under CheckM v1 against 78.5% under CheckM2. For 149 DPANN archaea the figures are 42.3% and 68.5%.
- **Typical MAG:** 2.9 Mb in 259 contigs (medians).
- **In KBase:** CheckM v1 is stored on every MAG object. CheckM2 is saved as the report `CheckM2_all_MAGs_report_20261124` (272312/20991/1).

## Beyond the MAGs: assemblies and reads

The MAGs hold only part of each sample. In the 4 pilot samples the KBase contigs in MAGs carry 12–38% of the reads.
The rest of the assembled reads sit on unbinned contigs, and many reads are on no contig at all.

**Contig floor.** The KBase MEGAHIT app kept only contigs of at least 2 kb, and binning used contigs of at least
2.5 kb. A test of three floors (2.5, 2 and 1 kb) on the 4 pilots led to the 1 kb floor becoming the standard
(decision 2026-11-29):

| Sample | Reads on contigs, 2 kb floor | 1 kb floor | ≥ 2 kb contigs reproducing KBase |
| --- | --- | --- | --- |
| SRR19116067 (permafrost) | 29.1% | 41.4% | 99.91% |
| SRR14626311 (wetland) | 38.3% | 58.6% | 99.98% |
| SRR8556606 (wetland) | 59.6% | 73.9% | 99.84% |
| SRR11594395 (peatland) | 30.0% | 42.1% | 99.94% |

- **Re-assembly is exact.** A 1 kb re-assembly reproduces the KBase assembly exactly, so the MAGs are unchanged. Of
  the first 213 samples, 210 reproduce it at ≥ 99% of bases; the 3 exceptions are tiny assemblies under 1 Mbp.
- **Short contigs can be placed.** On fragments cut from MAGs, 1–2 kb pieces are assigned to their species about as
  precisely as long contigs (95–96%), and 76% of them are assigned correctly.
- **Their genes are weaker.** On 1–2 kb contigs 74% of genes run off a contig end, which Bakta does not call, and
  72% of the genes Bakta does call are hypothetical. An edge-tolerant gene pass recovers the missing genes: +32% on
  the first pilot, with 69% annotated.
- **A shortcut was rejected.** Assembling only the reads the KBase contigs leave unexplained captured the same
  reads, but saved only 21–35% of CPU. It would also have broken the exact match with KBase (decision 2026-12-01).
- **Non-coding genes are deferred.** Bakta runs in coding mode on the whole assemblies, because the non-coding
  searches took 82% of its run time. tRNA, rRNA and ncRNA will be called in a later pass.

## Status of the running jobs (2 December 2026, 1:55 PM CST)

| Job | Where | Progress | Estimated finish |
| --- | --- | --- | --- |
| 1 kb re-assembly + read mapping | poplar (5 jobs), workstation (2), TF (1) | 213 of 781 samples; 1,259 of 13,205 Gbp of reads (9.5%) | late December |
| Bakta, coding mode | poplar (6 jobs) | 277 of 781 KBase assemblies (100 of them in full mode); 1–2 kb contig sets queued | January |
| Edge-tolerant gene pass | poplar (3 jobs) | 217 samples; keeps pace with the re-assembly | a day after the re-assembly |
| Unbinned-contig pipeline | — | designed (`unbinned/DESIGN.md`), not started | after the above |

- **Rates.** Samples run smallest first, so progress is measured in Gbp of reads. The re-assembly averages about
  17 Gbp/h across the three hosts. Poplar is heavily loaded by other users (load about 420 on 336 cores).
- **Read downloads.** ENA occasionally drops a transfer: 32 attempts have failed so far. Each sample gets a
  second attempt, and a final sweep will retry what remains.

## Geographic sampling

The MAGs come from 85 sites in 16 countries, but a few sites dominate. One Swedish peatland site supplies 3,885 MAGs (29.5%), and the USA, Sweden and China together supply 87.8%.

![Sampling sites](Wetland_MAG_Scope_Report_figures/sampling_sites_map.png)

*Sample_metadata_wetland_only.csv coordinates + census/outputs/mag_census.tsv · 85 sites (coordinates within 2 km merged) · land: Natural Earth 1:110m*

- **By continent:** North America 5,565 MAGs, Europe 5,240, Asia 2,217, South America 131, Oceania 6 and Africa 5. The tropics and the southern hemisphere are barely represented.
- **By habitat:** 54 wetland, 23 peatland and 8 permafrost sites. Each site is drawn in the habitat of most of its runs; 2 sites mix habitats.
- **Sites** are the metadata's sampling coordinates, merged when within 2 km of each other.

## What the novel-genome database added

Matching against `novel_all_representatives` gave a species-level match to **1,192 MAGs that GTDB R232 does not place in a species**, raising the share of MAGs in a known species from 50.6% to 59.6%.

The database holds 78,132 genomes: 74,005 SPIRE and MGnify MAGs from other metagenome studies, and 4,127 AllTheBacteria / BV-BRC isolates.

- **The rule is the same as GTDB's:** skani ANI ≥ 95% with alignment fraction ≥ 50%, from a brute-force search of every MAG.
- **The matches are environmental MAGs, not isolates.** 1,183 of the 1,192 go to SPIRE MAGs and 9 to MGnify MAGs. The isolate database `novel_hq_v2` matched 4 MAGs and no de novo cluster.
- **Most of it recovers the runs we skipped.** 861 of the 1,183 SPIRE matches (72.8%) are SPIRE MAGs from the BioSamples of the 612 runs left out at import. The census therefore still sees those samples' organisms where it shares them.
- **At the cluster level,** 515 of the 4,290 de novo species clusters (12.0%) have a member, nearly always the centroid, in the database.
- **It also corroborates R232.** 1,645 MAGs match both: a GTDB R232 species and a novel-database genome.
- **Near misses:** another 1,517 de novo MAGs hit the database below the species rule: 183 at ≥ 95% ANI but alignment fraction < 50%, 544 at 90–95%, 676 at 85–90% and 114 below 85%.
- **R232 vs the handoff's r220:** r220 gives a species to only 3,168 MAGs against R232's 6,658 (3,543 R232-only, 53 r220-only).

![Identification by habitat](Wetland_MAG_Scope_Report_figures/novel_database_by_habitat.png)

*census/outputs/mag_census.tsv · 13,164 MAGs, census run 4 (2026-11-24)*

Wetlands gain least from the novel database: 316 of 5,534 MAGs (5.7%), against 834 of 6,980 peatland MAGs (11.9%). Wetland MAGs are also the least characterised overall, with 52.2% matching nothing at species level.

## Sources

The MAG numbers come from these files and objects as of 24 November 2026 (census run 4); the assembly-route numbers as of 2 December 2026.

- **Census tables** ([wetland/census](https://github.com/ModelSEED/MicrobiomeNotebooks/tree/main/wetland/census), branch `main`): `outputs/mag_census.tsv` (one row per MAG), `outputs/clusters.tsv`, `outputs/headline.json`, `outputs/run4_vs_run3.json`. They are built by `census.py` and `census_run4.py`.
- **Scope:** `census/DATA_SCOPE.md` and `wetland/db_membership/mag_database_membership.csv` (the SPIRE BioSample rule and the SPIRE MAG ids of the 612 skipped runs). Coordinates and habitats come from `wetland/Sample_metadata_wetland_only.csv`.
- **KBase:** narrative 261700 holds the reads and assemblies; narrative 272312 holds the binning and the 13,164 MAGs. Its reports are `GTDBTk_R232_local_report_20261121` (272312/20981/1), `CheckM_all_MAGs_report_20261123` (272312/20990/1) and `CheckM2_all_MAGs_report_20261124` (272312/20991/1).
- **Novel-database matches:** a brute-force skani 0.3.1 search of every MAG (`census/run_census_rescan.sh`, `census/run_census_compute_run4.sh`). The same search was repeated through KBDL (`wetland/kbdl_build/skani_sweep/`), and 19,126 of its 19,131 pairs are identical.
- **Assembly route:** `METHODS.md` (methods and decisions), `unbinned/threshold/` (threshold test),
  `reasm1k/` (re-assembly drivers, per-host sample lists, `results/`), `reasm1k/shortcut_test/results/` (shortcut
  test), `bakta/run_bakta_assemblies.sh` and `reasm1k/edge_genes.py` (annotation).
