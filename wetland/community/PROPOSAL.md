# Wetland community models: proposal (2 December 2026)

**Status.** No wetland community has been built or simulated yet. The only modelling step on the books is the prGEM
for unique unbinned contigs in `unbinned/DESIGN.md`. This proposal adapts the two community pipelines that already
run on this workstation to the wetland set:

- **codiffusion_bioreactor:** a methanogenic H2/CO2 reactor, 14 days.
- **EmilyKin `community_modeling/`:** a denitrifying EBPR reactor, 75 days.

It keeps what worked in those projects and avoids what cost them the most rounds.

## What the earlier projects teach

| Lesson | Evidence | Consequence for wetlands |
|---|---|---|
| Members built from 16S → reference "synthetic genomes" were often mis-anchored | EmilyKin: a Planctomycetota genome stood in for Ca. Competibacter; R13 swaps in MAGs | Use our MAGs; synthetic genomes only for unique unbinned contigs |
| MSBuilder reads RAST role names only | codiffusion: 243 of 411 members lost most enzymes to non-RAST text | Annotate members with RAST (KBDL/KBase), and map Bakta/DRAM2 KO/EC and TRANSYT reactions explicitly as evidence, never as free text |
| Uncurated templates leak energy; 8 rebuilds (v7 → v7h) | `leak_repair.py`, `energy_leak_check_*`, `atp_route_curation/` | Start from the curated templates `ModelSEEDTemplates-codif-curated` 51d7303, pinned; gate every member (ATP-from-nothing, EmilyKin's 65 energetics probes) |
| Methane was 0 until ferredoxin/F420 duplicates were bridged | `methanogen_curation.py`, gene-gated rxn42401, CH4 exchange | Reuse it as is: methanogens (Methanoflorens and others; 1,082 archaeal MAGs) are central in peat |
| Members gapfilled alone on a rich medium over-fill (10,368 added reactions on one day) | `gapfill_syntrophic.py`, `prune_community_gapfills.py` | ATP-safe gapfill per member on a habitat medium, then community-aware gapfill against what neighbours excrete |
| Members below ~0.1% wreck LP conditioning (κ ~ 3e8) | `filter_abundance_tail.py` | Keep members ≥ 0.1% of the sample's MAG reads; at most ~200 members per community |
| Abundance-fixed biomass makes growth shares "validate" trivially | both projects | Report fluxes as FVA intervals; validate on functions, not on growth shares |
| One fixed-ratio biomass with O2-obligate members kills anoxic growth | EmilyKin: every member failed at 0 O2 | Anoxic scenarios use an O2-free biomass variant, and obligate aerobes drop out of anoxic layers |
| Media came from reactor recipes and measured uptakes | both | No such data here: use habitat scenarios (below) and report intervals |
| Element closure and boundary Gibbs budget are essential | `sim_constraints.py`: CH4 ceiling 2,865 → 7.59 | Apply them in every LP |
| Gurobi returns false zeros and false infeasibility on big LPs | `solver_setup.py` `check_zero_max` | Reuse the solver setup; keep communities small |

## Design

### 1. Members: MAG species, with per-sample abundance

- **Species set.** The 6,198 census species clusters, of which 4,240 have a MAG > 70% complete / < 10%
  contaminated. Phase 1 uses the 1,206 annotated representatives (high quality, seen in ≥ 2 samples). Phase 2 adds
  the best MAG of each remaining quality cluster.
- **Abundance.** Reads per MAG come from the 1 kb re-assembly mapping (`reasm1k/`, running): reads on a MAG's
  contigs over the sample's reads. A species' share is that of its MAG in the sample.
  - A sample's members are the species with ≥ 0.1% of the sample's MAG-assigned reads.
  - Unbinned contigs join under the same-sample rule (`unbinned/DESIGN.md`): merged into a same-sample MAG of the
    same species, or kept as a synthetic genome (prGEM).
- **Coverage note.** The MAGs carry 12–38% of reads in the pilots. A MAG-only community models that fraction, so
  the unbinned-contig step matters for the rest.

### 2. Member models

- **Annotation.** RAST via KBDL or KBase for MSBuilder. Bakta/DRAM2 KO and EC are mapped to ModelSEED reactions
  through the ModelSEED KO/EC tables as a second evidence layer. TRANSYT's ModelSEED transport reactions (median
  92 per MAG, `transyt/results/`) are added as gene-supported transporters.
- **Templates.** `ModelSEEDTemplates-codif-curated` at commit 51d7303, read by `git show`; never switch the
  checkout. Templates are assigned per member (archaea, Gram+, Gram−) from GTDB R232 taxonomy.
- **Gapfilling.** MSATPCorrection, then MSGapfill on each habitat medium, then `gapfill_syntrophic.py`. It uses
  EmilyKin's gapfill blacklist (gene-less DNRA, nitrogenase).
- **Curation.** `methanogen_curation.py` (rxn42401 only with the hdr/mvh genes, CH4 exchange) and `leak_repair.py`.
- **Gating.** Each member must pass `atp_tests/` and the EmilyKin `energetics10.py` probes, or it is quarantined.
- **Probabilities.** prFBA reaction probabilities are kept in `notes` and used as gapfill costs. They are not
  constraints, as in codiffusion.
- **Cost.** About 1,206 models, built once and cached. EmilyKin needed about 60 GB for 262 members, so the build runs
  in batches on poplar.

### 3. Community per sample

- **Assembly.** `mscommunity.build_from_species_models`, with a shared e0 pool and biomass weighted by abundance.
  Abundance-proportional flux caps follow EmilyKin `ek_member_caps.py`.
- **Cycles.** `commcycles.orient_community` and `energy_from_nothing` (with `boundary_ions`) remove cross-member
  cycles.
- **Scale.** Communities are built for the 713 samples with MAGs: about 50–200 members and 50–200k reactions each.

### 4. Environment: habitat scenarios instead of measured media

The metadata carry only habitat, coordinates and sequencing fields (`Sample_metadata_wetland_only.csv`). Each
community is therefore run under a small, fixed set of scenarios:

| Scenario | Electron donors (open) | Acceptors | Applies to |
|---|---|---|---|
| Oxic surface | sugars, cellulose oligomers, organic acids | O2 | all habitats |
| Anoxic, denitrifying | as above + H2 | NO3−/NO2− | wetlands, fens |
| Anoxic, Fe/humic-reducing | as above | Fe(III), quinone-type humics | peat |
| Anoxic, sulfate-reducing | as above | SO4²− | wetlands |
| Methanogenic | fermentation products, H2/CO2, acetate, methanol/methylamines | none (CO2) | all; permafrost thaw |

- **Limits.** Uptake limits come from literature porewater ranges per habitat, held loose and reported as
  sensitivity.
- **Exports.** EmilyKin's export policy applies: no H2 or reduced C1–C2 export unless the scenario opens it.
- **Metadata.** BioSample attributes (depth, pH, temperature, moisture) will be harvested from NCBI first. Where
  present, they select or tighten the scenario.

### 5. Simulations and validation

- **Simulations.** Steady state only, as in both projects: pFBA, FVA at 90% of maximum growth, and the minimum and
  maximum of key fluxes. Those fluxes are CH4, CO2, N2O/N2, H2S, acetate and H2. Element closure and the Gibbs budget
  apply in every LP.
- **No direct per-sample flux data, so validate on what is measured:**
  - **Pathway partition vs genes.** Acetoclastic, hydrogenotrophic and methylotrophic methane in the model, against
    each sample's read-based gene abundance. Those genes are mcrA, mtaB/mttB, cdhA and fwd, from the planned read
    survey, as in salterns.
  - **Cross-habitat contrasts.** Peatland vs wetland vs permafrost CH4 potential, against published site flux ranges
    where the BioProject reports them.
  - **Known physiology.** Methanoflorens and Methanothrix are methanogens, and Acidobacteriota are aerobic
    heterotrophs. Each member's predicted role is checked against its genus.
- **Acceptance suite** (EmilyKin pattern), before any scaling:
  - no energy from nothing;
  - growth > 0 in at least one scenario;
  - methanogens make CH4 only when the hdr/mvh genes exist;
  - FVA intervals reported, never single vertices.

### 6. Compute

- **Member builds:** poplar, in batches.
- **Community runs:** TF and the workstation (13 GB per 270k-reaction community; 0.5–3 h per scenario in
  codiffusion).
- **Scale.** 713 samples × 5 scenarios ≈ 3,600 runs: weeks on CPU. MSCommunity `batched_lp.py` (GPU PDHG) is the
  route to scale. It is untested in either project, so it is tried on the pilot first.

## Phases

| Phase | Work | Gate |
|---|---|---|
| 0 | Harvest BioSample attributes; write habitat media; pin templates | media reviewed |
| 1 | Member models for the 1,206 representatives (RAST + KO/EC + TRANSYT; ATP-safe gapfill; curation; gating) | ≥ 90% of members pass gating |
| 2 | Pilot communities: the 4 re-assembled pilot samples (SRR19116067, SRR14626311, SRR8556606, SRR11594395) under all scenarios | acceptance suite passes; CH4 partition consistent with genes |
| 3 | All 713 samples (after `reasm1k/` finishes, late December) | per-sample QC |
| 4 | Unbinned-contig prGEMs join their sample's community (same-sample rule) | total abundance preserved per sample |

**Dependencies.** Phase 1 can start now. Phases 2–3 need per-sample abundance from `reasm1k/`: the pilots are ready,
and all samples will be by late December. Phase 4 needs the unbinned-contig pipeline.

**Decisions needed.**
1. **Member set for phase 1:** the 1,206 representatives, or all 4,240 quality clusters?
2. **Annotation route:** RAST through KBDL (new runs), or KO/EC mapping only?
3. **Scenario list and medium bounds** (section 4).
4. **Whether to try `batched_lp` (GPU)** before scaling.

Sources for the lessons: the codiffusion_bioreactor and EmilyKin repositories and their memory notes (file paths
above).
