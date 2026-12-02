Hi Chris,

I'm running KOFAMSCAN and RAST_API through KBDLGenomeAnnotation on poplar for the 13,115 wetland MAGs that have a
KBDL genome. Both work; thank you. One request on KOFAMSCAN.

**KOFAMSCAN runs on one CPU.** `genome_annotation.py` builds `KofamscanUtils(profiles_path=..., profile_set=...,
ontology_dictionary=...)` and calls `annotator.annotate(gene_to_sequence)` with no `threads` argument (around
line 1103). `KofamscanUtils.annotate()` defaults to `threads=1`, which it passes to `exec_annotation --cpu`.

**What that costs.** A 900-gene MAG takes about 29 minutes and a 3,700-gene MAG about 64 minutes. With the
KBDLGenomeAnnotation cap of 10, the whole set needs roughly 40 days. KofamScan's hmmsearch parallelises well, so 8 CPUs
per job would bring it to about a week.

**Possible fixes**, whichever suits KBDL:
1. A `threads` (or `cpu`) parameter on KBDLGenomeAnnotationParams, passed through to `annotate(..., threads=...)`.
2. A deployment setting such as `KBDL_KOFAMSCAN_THREADS`.
3. A higher KBDLGenomeAnnotation cap. This helps less, because each job still uses one CPU.

Two smaller observations, for when you have time:
- **TRANSYT_LOCAL's TC field.** The output holds the word "transporter" for every gene, never a TC number. The
  reactions (MSRXN, TRANSYT_RXN) and compounds are fine.
- **The 49 Bakta-edge MAGs are still waiting.** These are the 49 wetland MAGs with no verified KBDL genome; their
  KOFAMSCAN, RAST and TRANSYT runs wait on that fix.

Thanks,
Andrew
