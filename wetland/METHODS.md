# Wetland metagenomes: methods

Methods for the wetland, peatland and permafrost metagenome set. The set is 781 paired-end runs, KBase narrative
261700, and 13,164 MAGs, narrative 272312. The MAG census, its quality and taxonomy are summarised in
`Wetland_MAG_Scope_Report.md`. This document covers how the samples are processed at the metagenome level:
assembly, read mapping and gene annotation. Each section explains why the choice was made.

Started 2026-11-29. Status lines are dated; times are US Central.

## 1. Assembly

### 1.1 KBase assemblies (2 kb floor)

All 781 runs were assembled in KBase with the MEGAHIT app. The app ran MEGAHIT 1.2.9 with its default k-list
(21–141 in steps of 10, min-count 2) and `min_contig_length = 2000`; this is recorded in each assembly's provenance.
These assemblies therefore hold no contig shorter than 2,000 bp. Every assembly's shortest contig is 2,000–2,285 bp.

Binning (narrative 272312: MetaBAT2, MaxBin2 and CONCOCT, reconciled by DAS Tool) used only contigs of at least
2,500 bp. All 4,086,693 contigs of the 13,164 MAG FASTA files are ≥ 2,500 bp.

### 1.2 Standard practice: re-assembly with a 1 kb floor

Since 2026-11-29, every sample is re-assembled with the KBase app's parameters except `--min-contig-len 1000`, and
all read processing uses this 1 kb assembly. The driver is `reasm1k/reasm1k_driver.sh`; the evidence is in section 2.

- **Why a re-assembly.** MEGAHIT drops short contigs only at the final output step. The KBase assemblies did not keep
  the intermediate files, so the 1–2 kb contigs cannot be recovered from them.
- **The KBase assembly is contained in the 1 kb assembly.** MEGAHIT runs deterministically here: on every sample
  checked, the 1 kb assembly's contigs of at least 2 kb were the KBase assembly's contigs. The counts were identical,
  and 99.84–100% of the bases were identical (section 2.1). The 1 kb assembly is the KBase assembly plus the 1–2 kb
  contigs.
- **The MAGs do not change.** Binning used contigs of at least 2.5 kb, and those are reproduced exactly.
- **Check per sample.** `unbinned/reassembly/compare_reassembly.py` compares each 1 kb assembly with the KBase
  assembly, by exact sequence (either strand) and by alignment (minimap2 asm5). It flags a sample if less than 99% of
  the ≥ 2 kb bases reproduce. Results are in `reasm1k/results/reassembly_summary.json`.
- **Where it runs.** Poplar takes 502 samples, the workstation 224 and TF 51; the 4 pilot samples were done by hand.
  Each host's list is in `reasm1k/reasm1k_list_*.tsv`. Reads are downloaded from ENA in 16 parallel byte ranges per
  file and checked by md5. They are deleted once the sample is finished. `reasm1k/collect_reasm1k.sh` collects
  results on the workstation.

### 1.3 Shortcut tested and rejected: assembling only the unexplained reads

Tested 2026-12-01 (`reasm1k/shortcut_test/`) on SRR19116067 and SRR8556606. The shortcut maps all reads to the KBase
assembly, keeps every pair with at least one unmapped mate, and assembles only those pairs with the same MEGAHIT
parameters. It was compared with the full re-assembly on the same host and thread count.

| | SRR19116067 | SRR8556606 |
|---|---|---|
| Read pairs assembled by the shortcut | 71% | 38% |
| CPU time, shortcut vs full | 79% | 65% |
| Read gain over KBase, shortcut as share of full | 104% | 105% |
| Full method's 1–2 kb sequence reproduced | 76% of bp | 75% of bp |

- **What worked.** The shortcut captured as many reads as the full re-assembly, and no contig duplicated KBase.
- **Why it was rejected.** It saved little CPU even with a small input. MEGAHIT's cost is driven by distinct k-mers
  from low-coverage reads, and those stay in the input. In the finished samples a median of only 18% of reads lie on
  KBase contigs, so the projected overall saving was 10–20%, about 3–5 days.
- **What it would cost.** The 1 kb assembly would no longer be an exact superset of the KBase assembly, and the
  samples would be processed by two different methods.
- **Decision (Andrew, 2026-12-01).** "The shortcut does not seem worth it"; the full re-assembly is kept.

## 2. Contig-length threshold: why 1 kb

The test compared three floors: 2.5 kb (the binning floor), 2 kb (the KBase floor) and 1 kb. It is in
`unbinned/threshold_*.py` and `unbinned/reassembly/`, with outputs in `unbinned/threshold/`.

### 2.1 Reads captured

Four pilot samples were re-assembled with a 1 kb floor: SRR19116067 (permafrost), SRR14626311 and SRR8556606
(wetland), and SRR11594395 (peatland). All reads were mapped to each assembly with minimap2 2.28 `-x sr`, counting
primary alignments only.

| Sample | Reads on contigs at the 2 kb floor | At the 1 kb floor | ≥ 2 kb contigs reproducing KBase |
|---|---|---|---|
| SRR19116067 | 29.1% | 41.4% | 99.91% |
| SRR14626311 | 38.3% | 58.6% | 99.98% |
| SRR8556606 | 59.6% | 73.9% | 99.84% |
| SRR11594395 | 30.0% | 42.1% | 99.94% |

The 1 kb floor raises the reads on assembled contigs by 12–20 points, a relative gain of 24–53%. In the 1 kb
assemblies the 1–2 kb contigs hold 35–43% of the bases. Their read depth is 0.30–0.87 times that of the MAG contigs.

### 2.2 Species assignment

`unbinned/threshold_assign.py` aligns contigs to all 13,164 MAGs with minimap2 2.28 `asm20`. A contig is assigned
to a species cluster when a hit has ≥ 95% identity over ≥ 50% of the contig, and no hit from another cluster scores
within 0.01 of it.

- **Ground truth.** On fragments cut from MAGs, with the source MAG excluded, the correct species is found for 76% of
  1–2 kb fragments, 78% of 2–2.5 kb fragments and 81% of fragments of at least 2.5 kb. Precision is 95–96% in every
  band, so a short contig is about as reliably assigned as a long one.
- **Real unbinned contigs** of the four pilot samples:

  | Band | Match a MAG species | Same-sample match (abundance may merge) |
  |---|---|---|
  | 1–2 kb | 16% | 3.0% |
  | 2–2.5 kb | 20% | 5.6% |
  | ≥ 2.5 kb | 21% | 3.0% |

### 2.3 Genes and functions

`unbinned/threshold_genes.py` pools the four pilot samples, using Bakta 1.11.4 in full mode.

| Class | Share of bp | Bakta CDS vs open-ended gene calls | Genes at a contig edge | Hypothetical | With KO |
|---|---|---|---|---|---|
| MAG contigs | 21% | 93% | 19% | 38% | 3.7% |
| Unbinned ≥ 2.5 kb | 32% | 90% | 28% | 50% | 2.7% |
| 2.0–2.5 kb | 9% | 81% | 55% | 61% | 1.6% |
| 1–2 kb | 38% | 71% | 74% | 72% | 1.0% |

- **New functions.** 403 KOs, 235 EC numbers and 369 COGs appear only in the 1–2 kb band, absent from every contig
  of at least 2.5 kb in the same sample. A random set of ≥ 2.5 kb contigs with the same total bp adds about 1,789 KOs.
  So short contigs repeat known functions more than they add new ones.
- **rRNA.** The 1–2 kb contigs carry 154 of the 297 16S rRNA genes found. Assemblies tend to break around rRNA
  operons.

### 2.4 Decision

The 1 kb floor is the standard for all read processing (Andrew, 2026-11-29). It captures substantially more reads,
it leaves the KBase assembly and the MAGs unchanged, and short contigs can be assigned to species with the same
precision as long ones.

Its cost is weaker gene calls on short contigs (section 3.2), and the edge-tolerant pass (section 3.3) addresses that.

## 3. Gene annotation of the assemblies

### 3.1 Bakta, coding mode

Bakta 1.11.4 runs on poplar (`bakta/run_bakta_assemblies.sh`) with DB 6.0-full and the flags `--meta`,
`--translation-table 11` and `--keep-contig-headers`. Its inputs are the 781 KBase assemblies (≥ 2 kb) and each
sample's 1–2 kb contigs (`<run>_reasm1to2kb.fna`).

Since 2026-11-29 it runs in coding mode, with `--skip-trna --skip-tmrna --skip-rrna --skip-ncrna
--skip-ncrna-region --skip-crispr`.

- **Why.** On a 64 Mbp assembly the non-coding searches took 4.3 of 5.2 hours (82%): tRNAscan-SE 43% and Infernal
  ncRNA 26%. Coding mode brings the projected whole-set run from about 3.5 months to about 3 weeks.
- **What is deferred.** tRNA, tmRNA, rRNA, ncRNA and CRISPR calls are deferred to a later pass on the same contigs.
- **Side effect.** In coding mode Bakta cannot drop CDS that overlap RNA genes. A few spurious CDS remain until the
  non-coding calls are merged in.
- **Full annotation kept.** The 100 assemblies finished before the switch have it; a `runs/<asm>/MODE` file marks
  coding mode.

**Slow GenBank export, fixed (2026-12-22).** Bakta 1.11.4 needed days for the largest assemblies, almost all of it in one
step after the genes were annotated: writing the GenBank and EMBL files.

- **Problem.** For every contig, `build_biopython_sequence_list` (`bakta/io/insdc.py`) searched the complete list of
  genes for those on that contig. The work grows with contigs × genes, on one thread. For one genome this is
  negligible. The 1–2 kb set of SRR11241200 has 1,280,957 contigs and 1,833,928 genes, so 2.3 × 10¹² comparisons, and
  the step took 6.6 days.
- **Extent.** Over the 1,545 assemblies finished by 2026-12-22, the step's time follows contigs × genes (log–log slope
  0.98, R² 0.96; about 0.22 µs per pair). It took 164 of the 265 job-days of Bakta run time (62%), and more than a day
  in 33 assemblies.
- **Fix.** The genes are indexed by contig once, and each contig then looks up its own. The work grows with
  contigs + genes. Bakta's authors made the same change in version 1.12.0 (issue #397). We applied it to 1.11.4 rather
  than upgrade, because 1.12 also changes how genes at contig ends are called, and the other assemblies were annotated
  with 1.11.4.
- **Effect.** Repeating the step on five finished assemblies took 17 s to 7 min instead of 13 min to 6.6 days (46 to
  1,337 times faster). SRR11241200 went from 6.6 days to 7 min.
- **Results are unchanged.** The files from the fixed version match the stored ones on 7 of 7 assemblies compared,
  apart from dates and run times: two full runs (11 file types) and five re-exports (GenBank, EMBL, GFF3, TSV and
  both gene sequence files), among them SRR11241200, the slowest. No finished assembly needs to be redone.
- **Use.** The last 13 assemblies, all large 1–2 kb sets, were annotated with the fixed version in 4.7 to 8.9 hours each.
  Three finished sets in their size range (1.4–2.8 GB) had taken 4.6 to 6.9 days without it. All 1,558 assemblies were
  done on 2026-12-23.

Patch, timings, checks and figure script: `bakta/insdc_fix/`.

### 3.2 Why Bakta misses genes on short contigs

Bakta calls genes on linear contigs with pyrodigal set to `closed=True` (`bakta/features/cds.py`). Pyrodigal then
allows no gene to run off a contig end, so a gene cut by the end of the contig is not called at all.

The shorter the contig, the larger the share of its genes that touch an end. On the 1–2 kb contigs of the pilots,
74% of the genes found by an open-ended call are edge-partial. Bakta's closed mode recovers only 71% of the genes
that an open-ended call finds.

### 3.3 Edge-tolerant gene pass (1–2 kb contigs)

`reasm1k/edge_genes.py`, driven by `reasm1k/edge_driver.sh`, runs on poplar beside the Bakta queue, on the same
1–2 kb inputs. It does not wait for Bakta.

1. **Gene calls.** It uses pyrodigal 3.7.1, Bakta's own copy, in metagenome mode with `mask=True`, the same settings
   as Bakta. It runs twice:
   - `closed=True` reproduces Bakta's calls. On SRR19116067 the result is identical to Bakta's CDS for 82,391 of
     82,392.
   - `closed=False` lets genes run off either end of the contig.
2. **Edge genes kept.** A gene from the `closed=False` run is kept if all four conditions hold:
   - it is partial at a contig end;
   - it is at least 60 amino acids long (shorter fragments are too short to annotate reliably);
   - it is not on the same strand and frame as any closed-mode gene (such a gene is Bakta's shorter, internal call of
     the same gene);
   - it overlaps no other closed-mode gene by more than 50% of the shorter of the two.

   A kept edge gene therefore never duplicates a Bakta CDS; on the pilot, 0 of 26,590 did. Proteins are translated
   with the table each gene was predicted with, as Bakta does in meta mode.
3. **Annotation.** It uses DIAMOND 2.2.9 blastp against Bakta's `psc.dmnd` (UniRef90 seeds), with identity ≥ 50%
   and query coverage ≥ 80%.
   - **Subject coverage is not required.** Bakta requires 80%, but an edge gene is a fragment of its protein and
     cannot cover most of a longer subject. The subject coverage is reported for each gene.
   - **Tiers follow Bakta.** At ≥ 90% identity (PSC) a gene takes the UniRef90 entry's gene, product, EC, COG, KO
     and GO from `bakta.db`. At 50–90% (PSCC) it takes the UniRef50 cluster's product only, with no
     cross-references. Otherwise it is a hypothetical protein.
4. **Outputs.** Per sample, `edge_runs/<run>_reasm1to2kb/`: `*.edge_genes.tsv` (with `partial_5` and `partial_3`
   flags in gene orientation), `*.edge_genes.faa` and `*.edge_summary.json`.

**Pilot (SRR19116067, 60,069 contigs of 1–2 kb).** The pass adds 26,590 edge genes to Bakta's 82,392 CDS, 32% more.
Of these, 12.6% reach the PSC tier, 56.7% the PSCC tier, and 30.7% stay hypothetical. It took 15 minutes at 16
threads.

**Using the edge genes.** They should be treated as gene fragments:

- they count toward gene and function presence;
- their partial flags must be kept when models are built;
- DIAMOND hits without subject-coverage support are weaker evidence than Bakta's PSC calls.

The edge pass covers only the 1–2 kb contigs. Edge genes also occur on longer contigs: Bakta calls 81% of the
open-ended genes on 2–2.5 kb contigs and 90% on unbinned contigs of at least 2.5 kb. The pass can be extended to them
if needed.

### 3.4 MAG annotation (for reference)

The 1,206 representatives were annotated with DRAM2 and with full-mode Bakta, coding and non-coding genes
(`dram2/`, `bakta/`). TRANSYT annotated transporters for 1,202 of them through KBDL (`transyt/`). KBDL holds
structural Bakta gene calls for 13,115 of the 13,164 MAGs.

## 4. Abundance

Abundance comes from read mapping: reads per contig, from minimap2 `-x sr` with primary alignments only, against the
1 kb assembly. It does not come from MEGAHIT's `multi=` k-mer coverage.

- **Why not k-mer coverage.** `multi=` is measured at the k where each contig was finished. Short contigs are often
  finished at a smaller k, so the measure is biased between contig lengths. On SRR19116067 it gave MAGs 50% of the
  assembled abundance, while the reads gave them 42% of the mapped reads.
- **Denominator.** Shares are of all reads in the sample (ENA read count × 2), so unassembled reads are counted too.
  Results per sample are in `reasm1k/results/reassembly_reads.json`.
- **Unbinned contigs.** Their abundance follows the same-sample rule in `unbinned/DESIGN.md`. A contig's abundance can
  merge only into a MAG from the same sample, so each sample's total is preserved.

## 5. Software and hosts

| Step | Software | Host |
|---|---|---|
| Assembly | MEGAHIT 1.2.9 (KBase app; local static build) | KBase; poplar, workstation, TF |
| Read mapping, contig matching | minimap2 2.28 | all |
| Gene annotation | Bakta 1.11.4 (GenBank-export fix of 1.12.0 backported for the last 13 assemblies, §3.1), DB 6.0-full; pyrodigal 3.7.1; DIAMOND 2.2.9 | poplar, workstation, TF |
| Species clusters | skani 0.3.1 (census run 4) | poplar, workstation |

## Status (2026-11-29)

- **1 kb re-assembly:** running on all three hosts. 4 pilots and 1 smoke-test sample are done; 776 samples remain.
- **Bakta coding mode:** running, 6 jobs. 100 of the 781 KBase assemblies are done, all in full mode.
- **Edge-tolerant pass:** running, 3 jobs, started on the pilots.
