"""Wetland re-assembly reruns (2026-12-20, Andrew: "yes, start the wetlands tasks").
SRR11829145, SRR15677231: were mid-run when FM's disk filled on 12-13 (reproduction 73% / 44%): re-assemble from the same KBase
reads into a side folder (done_rerun/) so the outputs can be compared with the collected ones before anything is replaced.
SRR5823773, SRR7151614: mate-2 ENA download failed on poplar (12-03/12-06), so they were never assembled: download both mates from
ENA on FM (md5-checked), interleave, and deliver to the collector's done/ folder (reasm1k_kbase/done) like a steal.py run.
MEGAHIT 1.2.9 --12 --min-contig-len 1000 via local_asm.sh (CPU; MEGAHIT has no GPU path). Starts a unit only while
MemAvailable stays >= its MemoryMax + 20 GB."""
import os, sys, time, json, hashlib, subprocess, urllib.request
sys.path.insert(0, os.path.expanduser("~/Documents/MicrobiomeNotebooks/wetland/reasm1k/kbase"))
from kbcommon import rpc, shock_download, WS_URL
CODE = os.path.expanduser("~/Documents/MicrobiomeNotebooks/wetland/reasm1k/kbase")
MH = "/home/freiburger/Documents/metag_env/megahit/MEGAHIT-1.2.9-Linux-x86_64-static/bin/megahit"
HERE = os.path.expanduser("~/gtdbtk_kbase/reasm1k_rerun")
JOBS = [  # run, source, reads ref / ENA, nreads, work base, done parent, threads, mem, memmax
    dict(run="SRR5823773", src="ena", nreads=14870865, base="/mnt/warm/wetland_rerun", done=os.path.expanduser("~/gtdbtk_kbase/reasm1k_kbase/done"),
         threads=16, mem=24_000_000_000, memmax="32G",
         urls="ftp.sra.ebi.ac.uk/vol1/fastq/SRR582/003/SRR5823773/SRR5823773_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR582/003/SRR5823773/SRR5823773_2.fastq.gz",
         md5="5b91bed13330c4d8fdc40e594bb23c0c;c08ffe5932e338f4a8a78c30bf9f3b08"),
    dict(run="SRR7151614", src="ena", nreads=13040754, base="/mnt/warm/wetland_rerun", done=os.path.expanduser("~/gtdbtk_kbase/reasm1k_kbase/done"),
         threads=16, mem=24_000_000_000, memmax="32G",
         urls="ftp.sra.ebi.ac.uk/vol1/fastq/SRR715/004/SRR7151614/SRR7151614_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR715/004/SRR7151614/SRR7151614_2.fastq.gz",
         md5="aeffed869899ff0e51de679a78ef93b0;c60e5690598d97c2f8acb52ebbcacea2"),
    dict(run="SRR11829145", src="kbase", ref="261700/441/1", nreads=56950363, base="/mnt/hot/wetland_rerun", done=f"{HERE}/done_rerun",
         threads=24, mem=56_000_000_000, memmax="64G"),
    dict(run="SRR15677231", src="kbase", ref="261700/851/1", nreads=38211165, base="/mnt/cold/wetland_rerun", done=f"{HERE}/done_rerun",
         threads=24, mem=56_000_000_000, memmax="64G"),
]
def ev(m):
    line = f"[{time.strftime('%F %T %Z')}] {m}"; print(line, flush=True)
    open(f"{HERE}/rerun.log", "a").write(line + "\n")
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
def avail_gb():
    for l in open("/proc/meminfo"):
        if l.startswith("MemAvailable"): return int(l.split()[1]) / 1048576
def stage(j):
    w = f"{j['base']}/{j['run']}"; os.makedirs(w, exist_ok=True); reads = f"{w}/reads.inter.fastq.gz"
    if os.path.exists(reads + ".ok"): return w
    if j["src"] == "kbase":
        o = rpc(WS_URL, "Workspace.get_objects2", [{"objects": [{"ref": j["ref"], "included": ["/lib1/file"]}]}])[0]
        f = o["data"][0]["data"]["lib1"]["file"]
        n, s = shock_download(f["url"], f["id"], reads, f.get("remote_md5"))
        ev(f"{j['run']}: KBase reads {n / 1e9:.1f} GB in {s:.0f} s (md5 checked)")
    else:
        mates = []
        for i, (u, m) in enumerate(zip(j["urls"].split(";"), j["md5"].split(";")), 1):
            p = f"{w}/{j['run']}_{i}.fastq.gz"
            for t in range(5):
                if os.path.exists(p) and md5(p) == m: break
                subprocess.run(["curl", "-sS", "--fail", "-C", "-", "--retry", "5", "-o", p, f"https://{u}"])
                if md5(p) == m: break
                ev(f"{j['run']}: mate {i} md5 mismatch (try {t + 1}); re-downloading"); os.remove(p)
            else:
                raise RuntimeError(f"{j['run']} mate {i}: md5 never matched")
            mates.append(p)
        ev(f"{j['run']}: ENA mates downloaded, md5 ok; interleaving")
        # interleave the two mates (4-line records, same order) into one gzip for MEGAHIT --12
        cmd = (f"paste <(zcat {mates[0]} | paste - - - -) <(zcat {mates[1]} | paste - - - -) "
               f"| awk -F'\\t' 'NF!=8{{exit 3}} {{print $1\"\\n\"$2\"\\n\"$3\"\\n\"$4\"\\n\"$5\"\\n\"$6\"\\n\"$7\"\\n\"$8}} END{{print NR > \"/dev/stderr\"}}' "
               f"| gzip -1 > {reads}")
        p = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
        npairs = int(p.stderr.strip().split()[-1]) if p.returncode == 0 else -1
        if p.returncode != 0 or npairs != j["nreads"]:
            raise RuntimeError(f"{j['run']}: interleave failed (rc {p.returncode}, pairs {npairs} vs {j['nreads']})")
        for m in mates: os.remove(m)
    open(reads + ".ok", "w").close()
    return w
def launch(j, w):
    env = dict(RUN=j["run"], READS=f"{w}/reads.inter.fastq.gz", NREADS=j["nreads"], W=w, DONE_PARENT=j["done"],
               THREADS=j["threads"], MEM=j["mem"], MH=MH, HOST="fm")
    os.makedirs(j["done"], exist_ok=True)
    cmd = (["systemd-run", "--user", "--unit", f"wetland-rerun-{j['run']}", "--nice", "10", "-p", f"MemoryMax={j['memmax']}",
            "-p", "CPUWeight=50", "-p", "CollectMode=inactive-or-failed", f"--working-directory={w}"]
           + [x for k, v in env.items() for x in ("-E", f"{k}={v}")]
           + ["-p", f"StandardOutput=append:{w}/unit.log", "-p", f"StandardError=append:{w}/unit.log",
              "-p", "Description=wetland re-assembly rerun (reasm1k_rerun/rerun.py, 2026-12-20)", "bash", f"{CODE}/local_asm.sh"])
    p = subprocess.run(cmd, capture_output=True, text=True)
    ev(f"{j['run']}: launched unit wetland-rerun-{j['run']} (t={j['threads']}, MemoryMax {j['memmax']}) rc={p.returncode} {p.stderr.strip()[:200]}")
def main():
    want = set(sys.argv[1:]) or {j["run"] for j in JOBS}
    for j in JOBS:
        if j["run"] not in want: continue
        if os.path.exists(f"{j['done']}/{j['run']}/DONE"): ev(f"{j['run']}: already done"); continue
        try:
            w = stage(j)
        except Exception as x:
            ev(f"{j['run']}: staging FAILED: {x}"); continue
        need = float(j["memmax"].rstrip("G")) + 20
        while avail_gb() < need:
            ev(f"{j['run']}: waiting for memory ({avail_gb():.0f} GB available, need {need:.0f})"); time.sleep(600)
        launch(j, w)
if __name__ == "__main__":
    main()
