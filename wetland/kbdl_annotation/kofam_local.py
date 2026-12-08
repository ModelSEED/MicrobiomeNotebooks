#!/usr/bin/env python3
"""Local KOfam annotation of wetland MAGs on FM / TF, reproducing KBDL's KOFAMSCAN results exactly
(2026-12-08; per Andrew: "queue this work to Poplar, FM, and TF to accelerate the effort").

KBDL (poplar) runs KofamScan 1.3.0 + HMMER 3.4 single-threaded on one MAG at a time: about 18 min of fixed cost per MAG
(27,360 hmmsearch processes) plus ~0.75 s per gene. This script gives the same calls with pyhmmer (HMMER 3.4) on batches of
MAGs, with identical protein sequences searched once.

What it reproduces (KofamScan 1.3.0 executor/parser/detail-tsv formatter; KBUtilLib KofamscanUtils; KBDL
genome_annotation._merge_row):
  * profiles: every *.hmm in profiles/2025-11-03/ (27,360), searched like `hmmsearch --cpu=1 -T 0 --tblout`.
    Bit scores do not depend on the other sequences in the search, and -T 0 reports by score, not E-value, so batching
    MAGs together changes no call.
  * score: the full-sequence score, or the best-1-domain score when the KO's score_type is "domain", as tblout prints it
    (one decimal); significant ("*") when a threshold exists and score >= threshold. Hits per gene in descending score.
  * result per MAG: {feature id: {} or {"KOFAMSCAN": {"KO": [...], "FUNCTION": [...]}}} over all Genome features in
    order; KO = the bare id, FUNCTION = ko_function_map.tsv's composed string when it has one. Genes with an identical
    protein (same sha256) each receive the terms of all of them, as KBDL fans rows out by sequence hash.
Input: PROTEINS/<mag>.tsv.gz from export_proteins.py ("<feature id>\t<protein>" in feature order).
Output: OUT/<mag>.json (same JSON as kbdl_annotation_sweep.py writes) and OUT/<mag>.prov.json.

Usage: kofam_local.py --profiles DIR --proteins DIR --mags QUEUE --out DIR [--cpus N] [--batch-genes 150000] [--stop-file F]
  QUEUE: "<mag>[\t<species cluster>]" lines; the worker polls it every 5 min and exits once QUEUE.closed exists and
  every listed MAG is done.
  DIR (profiles) holds 2025-11-03/ (the .hmm files), 2025-11-03.txt (ko_list) and ko_function_map.tsv; the HMMs are
  converted once to DIR/2025-11-03.h3m (binary) for fast loading.
"""
import argparse, glob, gzip, hashlib, json, os, socket, sys, time
import pyhmmer
from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence
from pyhmmer.plan7 import HMMFile

p = argparse.ArgumentParser()
p.add_argument("--profiles", required=True); p.add_argument("--proteins", required=True)
p.add_argument("--mags", required=True); p.add_argument("--out", required=True)
p.add_argument("--cpus", type=int, default=4); p.add_argument("--batch-genes", type=int, default=150000)
p.add_argument("--stop-file", help="finish the current batch and exit when this file exists")
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)
SET = "2025-11-03"
def log(m): print(f"[{time.strftime('%F %T')}] {m}", flush=True)

# --- KO list (KofamScan KO.parse: "-" -> nil) and the KO -> function bridge (KofamscanUtils._parse_ko_function_map_text)
ko = {}
with open(os.path.join(a.profiles, f"{SET}.txt")) as fh:
    fh.readline()
    for line in fh:
        d = [None if c == "-" else c for c in line.rstrip("\n").split("\t")]
        ko[d[0]] = (float(d[1]) if d[1] is not None else None, d[2] == "domain")
fmap = {}
for line in open(os.path.join(a.profiles, "ko_function_map.tsv"), encoding="utf-8").read().splitlines():
    if not line.strip() or line.startswith("#"): continue
    parts = line.split("\t", 1)
    if len(parts) == 2 and parts[0].strip() and parts[1].strip(): fmap[parts[0].strip()] = parts[1].strip()

# --- HMMs: convert the directory to one binary file once
h3m = os.path.join(a.profiles, f"{SET}.h3m")
if not os.path.exists(h3m):
    files = sorted(glob.glob(os.path.join(a.profiles, SET, "*.hmm")))
    log(f"converting {len(files)} HMMs to {h3m}")
    with open(h3m + ".part", "wb") as out:
        for f in files:
            with HMMFile(f) as hf:
                for h in hf: h.write(out, binary=True)
    os.rename(h3m + ".part", h3m)
t0 = time.time()
with HMMFile(h3m) as hf: hmms = list(hf)
names = [h.name.decode() if isinstance(h.name, bytes) else h.name for h in hmms]
assert len(hmms) >= 27000 and all(n in ko for n in names), "HMM names must all be in the KO list"
log(f"loaded {len(hmms)} HMMs in {time.time() - t0:.0f} s; pyhmmer {pyhmmer.__version__}")
AA = Alphabet.amino()

def load(mag):
    order, prot = [], {}
    with gzip.open(os.path.join(a.proteins, f"{mag}.tsv.gz"), "rt") as fh:
        for line in fh:
            gid, _, seq = line.rstrip("\n").partition("\t")
            order.append(gid)
            if seq: prot[gid] = seq
    return order, prot

def run_batch(batch):
    """batch: list of (mag, order, prot). Returns nothing; writes results."""
    tb = time.time()
    uniq = {}                                   # stripped sequence -> index (what KofamScan's FASTA carries)
    for _, _, prot in batch:
        for s in prot.values(): uniq.setdefault(s.strip(), len(uniq))
    seqs = [TextSequence(name=str(i), sequence=s).digitize(AA) for s, i in uniq.items()]
    block = DigitalSequenceBlock(AA, seqs)
    ngenes = sum(len(p) for _, _, p in batch)
    hits = {}                                   # seq index -> [(score, ko)] significant only
    for top in pyhmmer.hmmsearch(hmms, block, cpus=a.cpus, T=0):
        kname = top.query.name.decode() if isinstance(top.query.name, bytes) else top.query.name
        thr, dom = ko[kname]
        if thr is None: continue
        for h in top:
            if not h.reported: continue
            sc = float(f"{(h.best_domain.score if dom else h.score):.1f}")
            if sc >= thr:
                hits.setdefault(int(h.name), []).append((sc, kname))
    for mag, order, prot in batch:
        out = {g: {} for g in order}
        byhash = {}
        for g, s in prot.items(): byhash.setdefault(hashlib.sha256(s.encode()).hexdigest(), []).append(g)
        for g, s in prot.items():               # gene order = KofamScan's query order
            hs = hits.get(uniq[s.strip()])
            if not hs: continue
            for sc, k in sorted(hs, key=lambda x: -x[0]):
                for g2 in byhash[hashlib.sha256(s.encode()).hexdigest()]:
                    b = out[g2].setdefault("KOFAMSCAN", {})
                    b.setdefault("KO", []).append(k)
                    if fmap.get(k): b.setdefault("FUNCTION", []).append(fmap[k])
        n = sum(1 for v in out.values() if v)
        tmp = os.path.join(a.out, f"{mag}.json.part")
        with open(tmp, "w") as fh: json.dump(out, fh)
        os.rename(tmp, os.path.join(a.out, f"{mag}.json"))
        with open(os.path.join(a.out, f"{mag}.prov.json"), "w") as fh:
            json.dump({"engine": "pyhmmer-kofam-local", "pyhmmer": pyhmmer.__version__, "host": socket.gethostname(),
                       "profile_set": SET, "genes": len(order), "proteins": len(prot), "genes_with_ko": n,
                       "batch_mags": len(batch), "finished": time.strftime("%F %T")}, fh)
    dt = time.time() - tb
    log(f"batch of {len(batch)} MAGs: {ngenes} proteins, {len(uniq)} unique ({100 * len(uniq) / max(ngenes, 1):.0f}%); "
        f"{dt / 60:.1f} min wall, {dt * a.cpus / 3600 / len(batch):.2f} cpu-h per MAG at {a.cpus} threads")

def read_queue():
    """Queue lines: "<mag>" or "<mag>\t<species cluster>". The file may grow while this runs (kofam_dispatch.py)."""
    q = []
    for l in open(a.mags):
        f = l.rstrip("\n").split("\t")
        if f[0].strip(): q.append((f[0].strip(), f[1] if len(f) > 1 else ""))
    return q

def next_batch():
    """MAGs not yet done whose proteins are here, in queue order; a batch ends once it holds --batch-genes proteins
    and the species cluster changes (identical proteins are shared mostly within a cluster)."""
    batch, ng, last = [], 0, None
    for m, c in read_queue():
        if os.path.exists(os.path.join(a.out, f"{m}.json")): continue
        if not os.path.exists(os.path.join(a.proteins, f"{m}.tsv.gz")): continue
        if batch and ng >= a.batch_genes and (c != last or not c): break
        order, prot = load(m); batch.append((m, order, prot)); ng += len(prot); last = c
    return batch

log(f"start: queue {a.mags}, cpus {a.cpus}, batch {a.batch_genes} proteins; closed when {a.mags}.closed exists")
idle = False
while True:
    if a.stop_file and os.path.exists(a.stop_file): log("stop file present; exiting"); sys.exit(0)
    batch = next_batch()
    if batch:
        run_batch(batch); idle = False; continue
    if os.path.exists(a.mags + ".closed"): break
    if not idle: log("queue empty; waiting for more"); idle = True
    time.sleep(300)
log("DONE (queue closed and empty)")
