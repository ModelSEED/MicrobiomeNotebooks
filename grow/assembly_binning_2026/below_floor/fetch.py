"""Fetch the 3 rejected MEGAHIT versions of the two below-floor samples (md5-checked) and their read libraries."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hybrid"))
import hw
SAMPLES = {"NASQAN2011_239": ("276048/676", "276048/176/1"), "NASQAN2016_060": ("276048/1539", "276048/352/1")}
out = {}
for s, (obj, reads) in SAMPLES.items():
    for v in (1, 2, 3):
        ref = f"{obj}/{v}"
        p, d = hw.fetch_assembly_fasta(ref, os.path.join(HERE, f"{s}.v{v}.fa"))
        out[ref] = {"sample": s, "path": p, "num_contigs": d.get("num_contigs"), "dna_size": d.get("dna_size")}
    rp, rd = hw.fetch_reads(reads, os.path.join(HERE, "..", "..", "hybrid", "cache", "reads"))
    out[reads] = {"sample": s, "path": rp, "read_count": rd.get("read_count"), "total_bases": rd.get("total_bases")}
json.dump(out, open(os.path.join(HERE, "fetched.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
