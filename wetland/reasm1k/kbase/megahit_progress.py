#!/usr/bin/env python3
"""megahit_progress.py: estimate when a running MEGAHIT 1.2.9 assembly will finish, from its log (2026-12-04; for
steal.py's prefetch, Andrew: "start staggering the download of the next job approximately 45mins before the current job
completes to prevent lulls in the compute").

MEGAHIT logs each step with a timestamp: "Extract solid (k+1)-mers for k = 21", "Build graph for k = 21", "Assemble
contigs from SdBG for k = 21", "Local assembly for k = 21", "Extract iterative edges from k = 21 to 29", ... "Merging to
output final contigs", "ALL DONE". calibrate() takes the finished re-assembly logs (~/gtdbtk_kbase/reasm/*.megahit.log)
and records, for every step, the median fraction of the run's total time elapsed when it starts. remaining_s() reads a
running log: elapsed time and the latest step give an estimated total (elapsed at that step / its median fraction).
"""
import glob, json, os, re, statistics, time

STEP = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) - (Extract solid \(k\+1\)-mers for k = \d+|Build graph for k = \d+|"
                  r"Assemble contigs from SdBG for k = \d+|Local assembly for k = \d+|"
                  r"Extract iterative edges from k = \d+ to \d+|Merging to output final contigs|ALL DONE)")
CAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "megahit_progress.json")


def steps(lines):
    out = []
    for l in lines:
        m = STEP.match(l)
        if m:
            out.append((time.mktime(time.strptime(m.group(1), "%Y-%m-%d %H:%M:%S")), m.group(2)))
    return out


def calibrate(pattern=os.path.expanduser("~/gtdbtk_kbase/reasm/*.megahit.log")):
    fr = {}
    n = 0
    for f in glob.glob(pattern):
        s = steps(open(f, errors="replace"))
        if len(s) < 3 or s[-1][1] != "ALL DONE" or s[-1][0] - s[0][0] < 300:
            continue
        t0, t1 = s[0][0], s[-1][0]
        n += 1
        for t, lab in s[:-1]:
            fr.setdefault(lab, []).append((t - t0) / (t1 - t0))
    med = {k: round(statistics.median(v), 4) for k, v in fr.items() if len(v) >= 5}
    json.dump({"logs": n, "made": time.strftime("%F %T %Z"), "median_fraction": med}, open(CAL, "w"), indent=1)
    return med


def remaining_s(log_lines, now=None, med=None):
    """Seconds left for the MEGAHIT run whose log lines are given (None if it cannot tell); 0 if it is done."""
    med = med or json.load(open(CAL))["median_fraction"]
    s = steps(log_lines)
    if not s:
        return None
    if s[-1][1] == "ALL DONE":
        return 0
    now = now or time.time()
    t0 = s[0][0]
    for t, lab in reversed(s):
        f = med.get(lab)
        if f and f >= 0.03 and t > t0:
            total = (t - t0) / f
            return max(total - (now - t0), 60)
    return None


if __name__ == "__main__":
    m = calibrate()
    print(json.dumps({k: m[k] for k in sorted(m, key=m.get)}, indent=0)[:3000])
