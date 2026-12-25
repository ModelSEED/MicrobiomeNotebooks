#!/usr/bin/env python3
"""Bakta 1.11.4's GenBank/EMBL export before and after the fix (2026-12-22): numbers and figure for METHODS.md section 3.1 and the status deck.

Step time = end of the GFF3 file to the end of the GenBank file (file times), so it holds the slow loop plus the GenBank writing itself.
Inputs   step_times_unpatched.tsv   every wetland assembly finished with unpatched Bakta by 2026-12-22 (from poplar runs/<asm>/)
         step_times_patched.tsv     the same step with the fix, re-exported from the stored JSON of finished assemblies (bench_io.sh)
         output_checks.tsv          assemblies whose files from the fixed version were compared with the stored ones
Outputs  summary.json, ../../presentation/brief_2026-12/F_bakta_export.png
usage: ~/Documents/py_venv/bin/python -I collect_and_plot.py
"""
import glob, json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "..", "presentation", "brief_2026-12", "F_bakta_export.png")
u = pd.read_csv(f"{HERE}/step_times_unpatched.tsv", sep="\t")
p = pd.read_csv(f"{HERE}/step_times_patched.tsv", sep="\t").merge(u, on="assembly", suffixes=("", "_u"))
for d in (u, p):
    d["pairs"] = d.contigs * d.genes
f = u[(u.genbank_step_s > 60) & (u.pairs > 1e9)]
slope, icpt = np.polyfit(np.log10(f.pairs), np.log10(f.genbank_step_s), 1)
r2 = np.corrcoef(np.log10(f.pairs), np.log10(f.genbank_step_s))[0, 1] ** 2
big = u.loc[u.genbank_step_s.idxmax()]; pb = p[p.assembly == big.assembly]
S = {"assemblies": int(len(u)), "fit_n": int(len(f)), "fit_slope": round(float(slope), 2), "fit_r2": round(float(r2), 2),
     "median_us_per_pair": round(float((f.genbank_step_s / f.pairs).median() * 1e6), 2),
     "step_job_days": round(u.genbank_step_s.sum() / 86400, 1), "total_job_days": round(u.bakta_total_s.sum() / 86400, 1),
     "step_share_pct": round(u.genbank_step_s.sum() / u.bakta_total_s.sum() * 100), "over_1_day": int((u.genbank_step_s > 86400).sum()),
     "largest": {"assembly": big.assembly, "contigs": int(big.contigs), "genes": int(big.genes), "before_days": round(big.genbank_step_s / 86400, 1),
                 "after_min": round(float(pb.patched_step_s.iloc[0]) / 60, 1) if len(pb) else None},
     "checked": int(pd.read_csv(f"{HERE}/output_checks.tsv", sep="\t").result.str.startswith("identical").sum()),
     "patched": [{"assembly": r.assembly, "before_s": int(r.genbank_step_s), "after_s": int(r.patched_step_s), "faster": round(r.genbank_step_s / r.patched_step_s)} for r in p.itertuples()]}
json.dump(S, open(f"{HERE}/summary.json", "w"), indent=1); print(json.dumps(S, indent=1))

for t in glob.glob("/usr/share/fonts/truetype/crosextra/Carlito-*.ttf"):
    font_manager.fontManager.addfont(t)
TEAL, ORANGE, DARK, SLATE, GRID, PAPER = "#028090", "#E8871A", "#10292E", "#5B7179", "#DCE6E6", "#FAFCFC"      # the deck's palette
plt.rcParams.update({"font.family": "Carlito", "font.size": 22, "axes.edgecolor": SLATE, "axes.labelcolor": DARK, "xtick.color": DARK, "ytick.color": DARK,
                     "text.color": DARK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "axes.axisbelow": True,
                     "savefig.facecolor": PAPER, "figure.facecolor": PAPER, "axes.facecolor": PAPER, "savefig.dpi": 200})
fig, ax = plt.subplots(figsize=(10, 5.6))
v = u[u.pairs > 1e9]
ax.scatter(v.pairs, v.genbank_step_s.clip(lower=1), s=26, color=ORANGE, alpha=0.35, lw=0, label=f"Bakta 1.11.4 as released ({len(v):,} assemblies)")
for r in p.itertuples():
    ax.plot([r.pairs] * 2, [r.genbank_step_s, r.patched_step_s], color=SLATE, lw=1.4, ls=":", zorder=1)
ax.scatter(p.pairs, p.patched_step_s, s=120, color=TEAL, edgecolor=PAPER, lw=2, zorder=3, label=f"with the fix ({len(p)} of the same assemblies)")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(8e8, 5e12); ax.set_ylim(1, 1.6e6)
ax.set_yticks([1, 60, 3600, 86400, 604800]); ax.set_yticklabels(["1 s", "1 min", "1 h", "1 day", "1 week"]); ax.minorticks_off()
ax.set_xlabel("contigs × genes in the assembly"); ax.set_ylabel("time for the GenBank export")
if len(pb):
    ax.annotate(f"{S['largest']['before_days']:.1f} days", (pb.pairs.iloc[0], big.genbank_step_s), xytext=(-12, 8), textcoords="offset points", ha="right", color="#B25F06", fontweight="bold")
    ax.annotate(f"{S['largest']['after_min']:.0f} min", (pb.pairs.iloc[0], pb.patched_step_s.iloc[0]), xytext=(-2, -34), textcoords="offset points", ha="center", color=TEAL, fontweight="bold")
ax.legend(loc="upper left", fontsize=18, handletextpad=0.3, borderpad=0.2, facecolor=PAPER, edgecolor="none", framealpha=1)
fig.savefig(FIG, bbox_inches="tight", pad_inches=0.15); print("wrote", os.path.relpath(FIG, HERE))
