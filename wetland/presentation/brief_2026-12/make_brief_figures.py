#!/usr/bin/env python
"""make_brief_figures.py -- the charts and numbers of the December 2026 status deck of the wetland metagenome project.

Same look as the salterns, EmilyKin and codiffusion_bioreactor brief decks (prFBA palette, Carlito charts on the
deck's paper colour). Every number the deck prints is computed here from the repository's result files and written
to figure_data.json, which make_brief_pptx.py reads. The pipeline diagram, sampling map and identification chart are
copied unchanged from Wetland_MAG_Scope_Report_figures/. Job progress is read live from the hosts when --live is
given (ssh to poplar and TF); otherwise from the workstation's collector state only.

  ~/Documents/py_venv/bin/python -I presentation/brief_2026-12/make_brief_figures.py [--live]   (from wetland/)
  -> presentation/brief_2026-12/F_*.png, figure_data.json
"""
import csv, glob, json, os, shutil, subprocess, sys
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
os.chdir(ROOT)
for _f in glob.glob("/usr/share/fonts/truetype/crosextra/Carlito-*.ttf"):
    font_manager.fontManager.addfont(_f)
TEAL, ORANGE, NAVY, GREY = "#028090", "#E8871A", "#2E3F8F", "#9AA6AB"
DEEP, DARK, SLATE, GRID, PAPER = "#05343D", "#10292E", "#5B7179", "#DCE6E6", "#FAFCFC"
SEQ = ["#05343D", "#028090", "#7FBFC7", "#D3E6E8", "#EEF3F3"]
plt.rcParams.update({
    "font.family": "Carlito", "font.size": 22, "axes.labelsize": 22, "xtick.labelsize": 20, "ytick.labelsize": 20,
    "legend.fontsize": 19, "axes.edgecolor": SLATE, "axes.labelcolor": DARK, "xtick.color": DARK, "ytick.color": DARK,
    "text.color": DARK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 1.0, "axes.axisbelow": True, "figure.dpi": 120, "savefig.dpi": 120, "savefig.facecolor": PAPER,
    "figure.facecolor": PAPER, "axes.facecolor": PAPER,
})
FD = {}
J = lambda p: json.load(open(p))


def save(fig, name):
    fig.savefig(os.path.join(HERE, name), bbox_inches="tight", pad_inches=0.15)
    plt.close(fig); print("wrote", name)


for f in ("pipeline.png", "sampling_sites_map.png", "novel_database_by_habitat.png"):
    shutil.copy(f"Wetland_MAG_Scope_Report_figures/{f}", os.path.join(HERE, "M_" + f))

# ------------------------------------------------ census, quality
H = J("census/outputs/headline.json")
c = pd.read_csv("census/outputs/mag_census.tsv", sep="\t", low_memory=False)
comp, cont = c.checkm2_completeness, c.checkm2_contamination
c["tier"] = ["high" if a > 90 and b < 5 else "medium" if a >= 50 and b < 10 else "low" for a, b in zip(comp, cont)]
tiers = c.groupby(["habitat", "tier"]).size().unstack(fill_value=0)[["high", "medium", "low"]]
FD["census"] = {"mags": int(len(c)), "assemblies_with_mags": H["assemblies_with_mags"], "sites": H["sites"],
                "species_clusters": H["species_clusters_total"], "clusters_r232": H["clusters_r232"],
                "clusters_de_novo": H["clusters_de_novo"], "quality_clusters": H["clusters_with_a_mag_gt70_lt10"],
                "r232_species_mags": H["mags_with_r232_species"], "archaea": H["domains"]["Archaea"],
                "bacteria": H["domains"]["Bacteria"], "tiers": {k: int(v) for k, v in (c.tier.value_counts()).items()},
                "median_completeness": round(float(comp.median()), 1), "median_contamination": round(float(cont.median()), 1),
                "known_pct_by_habitat": H["by_habitat_pct_known_species"],
                "mags_by_habitat": {k: int(v) for k, v in c.habitat.value_counts().items()},
                "countries": int(pd.read_csv("Sample_metadata_wetland_only.csv").query("`SRA run` in @c.accession.unique()").Country.nunique())}
fig, ax = plt.subplots(figsize=(10, 5.6))
order = ["Peatlands", "Wetlands", "Permafrost regions"]; left = [0] * 3
for t, col in zip(["high", "medium", "low"], [DEEP, TEAL, GREY]):
    v = [tiers.loc[h, t] for h in order]
    ax.barh(order, v, left=left, color=col, label={"high": "high (>90 % / <5 %)", "medium": "medium (≥50 % / <10 %)", "low": "low"}[t])
    left = [a + b for a, b in zip(left, v)]
ax.invert_yaxis(); ax.set_xlabel("MAGs (CheckM2 1.1.0)"); ax.legend(loc="lower right", frameon=False)
ax.grid(axis="y", visible=False)
save(fig, "F_quality.png")

# ------------------------------------------------ identification: novel-database-only families, unidentified MAGs
def _rank(lin, r):
    for t in str(lin).split(";"):
        if t.startswith(r + "__"): return t[3:] or "(unnamed)"
    return "(unnamed)"
hit = lambda col: c[col].notna() & c[col].astype(str).str.len().gt(0)
r232 = c.cluster_source.eq("R232"); nov = hit("novel_all_representatives_species_hit")
anyid = r232 | nov | hit("novel_hq_v2_species_hit") | hit("gtdb_r220_consolidated_species_hit")
c["family"] = c.r232_classification.map(lambda x: _rank(x, "f")); c["phylum_g"] = c.r232_classification.map(lambda x: _rank(x, "p"))
u = c[nov & ~r232]; fam = u.family.value_counts()
famtot = c.family.value_counts()
top = fam.head(20)[::-1]
phy = u.groupby("family").phylum_g.agg(lambda x: x.mode()[0])
pal = {}; cyc = [DEEP, TEAL, ORANGE, NAVY, "#7FBFC7", GREY]
for ph in u.phylum_g.value_counts().index: pal[ph] = cyc[len(pal) % len(cyc)] if len(pal) < 5 else GREY
fig, ax = plt.subplots(figsize=(11.5, 6.6))
ax.barh(top.index, top.values, color=[pal[phy[f]] for f in top.index])
for i, f in enumerate(top.index):
    ax.text(top[f] + 0.8, i, f"{top[f]} of {famtot[f]}", va="center", fontsize=14, color=SLATE)
ax.set_xlabel("MAGs given a species only by the novel database"); ax.grid(axis="y", visible=False); ax.tick_params(axis="y", labelsize=15)
ax.set_xlim(0, top.max() * 1.3)
from matplotlib.patches import Patch
shown = [ph for ph in u.phylum_g.value_counts().index[:5]]
ax.legend(handles=[Patch(color=pal[ph], label=ph) for ph in shown] + [Patch(color=GREY, label="other phyla")], frameon=False,
          loc="lower right", fontsize=14, title="phylum (GTDB R232)", title_fontsize=14)
save(fig, "F_novel_families.png")
n = c[~anyid]; depth = n.first_unnamed_rank.value_counts()
lab_d = {"s": "species", "g": "genus", "f": "family", "o": "order", "c": "class", "p": "phylum"}
fig, axs = plt.subplots(1, 2, figsize=(12, 5.6), gridspec_kw={"width_ratios": [1.1, 1]})
ax = axs[0]; order_d = ["s", "g", "f", "o", "c", "p"]
v = [int(depth.get(k, 0)) for k in order_d]
ax.bar([lab_d[k] for k in order_d], v, color=[TEAL, DEEP, ORANGE, NAVY, NAVY, NAVY]); ax.tick_params(axis="x", labelsize=16, rotation=30)
for i, x in enumerate(v): ax.text(i, x + 60, f"{x:,}", ha="center", fontsize=15)
ax.set_yscale("symlog", linthresh=10); ax.set_ylim(0, 12000); ax.set_ylabel("MAGs (log scale)")
ax.set_title("a  first rank GTDB cannot name", loc="left", fontsize=19); ax.grid(axis="x", visible=False)
ax = axs[1]; hab = ["Peatlands", "Wetlands", "Permafrost regions"]
tot_h = c.habitat.value_counts(); un_h = n.habitat.value_counts()
sh = [un_h.get(h, 0) / tot_h[h] * 100 for h in hab]
ax.barh(["Peatlands", "Wetlands", "Permafrost"], sh, color=[TEAL, ORANGE, "#7FBFC7"])
for i, h in enumerate(hab): ax.text(sh[i] + 1, i, f"{un_h.get(h, 0):,} of {tot_h[h]:,}", va="center", fontsize=15)
ax.invert_yaxis(); ax.set_xlim(0, 75); ax.set_xlabel("% of the habitat's MAGs"); ax.grid(axis="y", visible=False)
ax.set_title("b  unidentified, by habitat", loc="left", fontsize=19)
fig.tight_layout(); save(fig, "F_unidentified.png")
FD["identification"] = {"novel_only": int(len(u)), "novel_only_families": int(fam.size), "novel_any": int(nov.sum()),
                        "top_families": {f: [int(fam[f]), int(famtot[f])] for f in fam.head(10).index},
                        "novel_only_by_habitat": {k: int(v) for k, v in u.habitat.value_counts().items()},
                        "novel_only_new_genus": int((u.first_unnamed_rank == "g").sum()),
                        "novel_only_phyla_top": {k: int(v) for k, v in u.phylum_g.value_counts().head(5).items()},
                        "no_species_r232_or_novel": int((~(r232 | nov)).sum()), "r220_only": int((~(r232 | nov) & anyid).sum()),
                        "unidentified": int(len(n)), "unidentified_depth": {lab_d[k]: int(depth.get(k, 0)) for k in order_d},
                        "unidentified_by_habitat": {h: [int(un_h.get(h, 0)), int(tot_h[h])] for h in hab},
                        "unidentified_families": int(n.family[n.family != "(unnamed)"].nunique()),
                        "unidentified_hq": int(((n.checkm2_completeness > 90) & (n.checkm2_contamination < 5)).sum()),
                        "unidentified_top_families": {f: int(k) for f, k in n.family.value_counts().head(6).items()}}

# ------------------------------------------------ annotation of the representatives
B = J("bakta/results/summary.json")["totals"]; T = J("transyt/results/summary.json")
FD["annotation"] = {"reps": 1206, "bakta_cds": B["CDS"], "bakta_hyp_pct": round(B["CDS_hypothetical"] / B["CDS"] * 100, 1),
                    "bakta_ko_pct": round(B["CDS_with_KO"] / B["CDS"] * 100, 1), "bakta_trna": B["tRNA"],
                    "bakta_16s": B["rRNA_16S"], "transyt_mags": T["with_results"], "transyt_genes": T["annotated_genes_total"],
                    "transyt_median_msrxn": T["median_per_mag"]["modelseed_transport_rxns"], "kbdl_built": 13115}

# ------------------------------------------------ KO coverage: Bakta vs DRAM2 on the 1,206 representatives
BT = J("bakta/results/summary.json")["totals"]
DR = pd.read_csv("dram2/results/dram2_per_mag_genes.tsv", sep="\t").sum(numeric_only=True)
kb = {"UniRef90 hit\n(≥ 90 % id)": BT["CDS_with_UniRef90"] / BT["CDS"] * 100,
      "UniRef50 hit only\n(50–90 % id)": BT["CDS_with_UniRef50_only"] / BT["CDS"] * 100,
      "with a KO": BT["CDS_with_KO"] / BT["CDS"] * 100}
kd = {"any database hit": DR["CDS_any_db_hit"] / DR["CDS"] * 100, "any KOfam hit": DR["CDS_with_KO"] / DR["CDS"] * 100,
      "KO passing its\nKOfam threshold": DR["CDS_KO_passing_threshold"] / DR["CDS"] * 100}
fig, axs = plt.subplots(1, 2, figsize=(12, 5.4), sharey=True)
for ax, d, col, t in ((axs[0], kb, [TEAL, "#7FBFC7", ORANGE], "a  Bakta 1.11.4 (UniRef search)"),
                      (axs[1], kd, ["#7FBFC7", TEAL, DEEP], "b  DRAM2 (KOfam profile HMMs)")):
    ax.bar(list(d), list(d.values()), color=col)
    for i, v in enumerate(d.values()): ax.text(i, v + 1.5, f"{v:.1f} %", ha="center", fontsize=17)
    ax.set_title(t, loc="left", fontsize=19); ax.grid(axis="x", visible=False); ax.tick_params(axis="x", labelsize=15)
axs[0].set_ylabel("% of the genes (CDS)"); axs[0].set_ylim(0, 90)
fig.tight_layout(); save(fig, "F_ko.png")
FD["ko"] = {"bakta_cds": int(BT["CDS"]), "dram2_cds": int(DR["CDS"]), **{"bakta_" + k.split("\n")[0]: round(v, 1) for k, v in kb.items()},
            **{"dram2_" + k.split("\n")[0]: round(v, 1) for k, v in kd.items()}, "bakta_hyp": round(BT["CDS_hypothetical"] / BT["CDS"] * 100, 1),
            "ko_with_u90": round(BT["CDS_with_KO"] / BT["CDS_with_UniRef90"] * 100, 0)}

# ------------------------------------------------ species-level (dereplicated) identification
K = pd.read_csv("census/outputs/clusters.tsv", sep="\t", low_memory=False)
tb = lambda x: x.astype(str).str.lower().eq("true")
_c = pd.read_csv("census/outputs/mag_census.tsv", sep="\t", low_memory=False)
_r220 = set(_c.loc[_c.gtdb_r220_consolidated_species_hit.notna() & _c.gtdb_r220_consolidated_species_hit.astype(str).str.len().gt(0), "species_cluster"])
dn = K[K.source != "R232"].copy()
dn["novel"] = tb(dn.any_member_in_novel_all_representatives) | tb(dn.any_member_in_novel_hq_v2)
dn["r220"] = dn.species_cluster.isin(_r220)
dn["cat"] = ["novel database" if a else "GTDB r220 only" if b_ else "nothing" for a, b_ in zip(dn.novel, dn.r220)]
dn["q"] = dn.n_mags_gt70_lt10 > 0
cnt = {"GTDB R232": int((K.source == "R232").sum()), **{k: int(v) for k, v in dn.cat.value_counts().items()}}
qn = {"GTDB R232": int(((K.source == "R232") & (K.n_mags_gt70_lt10 > 0)).sum()), **{k: int(v) for k, v in dn[dn.q].cat.value_counts().items()}}
fig, ax = plt.subplots(figsize=(11, 4.6)); cats = ["GTDB R232", "novel database", "GTDB r220 only", "nothing"]
cols = [DEEP, TEAL, "#7FBFC7", ORANGE]
for row, (lab, d) in enumerate((("all species\nclusters", cnt), ("with a MAG\n> 70 % / < 10 %", qn))):
    left = 0; tot = sum(d.values())
    for cat, col in zip(cats, cols):
        v = d.get(cat, 0) / tot * 100
        ax.barh(row, v, left=left, color=col, label=cat if row == 0 else None)
        if v > 4: ax.text(left + v / 2, row, f"{d.get(cat, 0):,}", ha="center", va="center", color="white", fontsize=17)
        left += v
ax.set_yticks([0, 1]); ax.set_yticklabels(["all species\nclusters", "with a MAG\n> 70 % / < 10 %"]); ax.invert_yaxis()
ax.set_xlim(0, 100); ax.set_xlabel("% of species clusters (skani ANI ≥ 95 %, AF ≥ 50 %)"); ax.grid(axis="y", visible=False)
ax.legend(ncol=4, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.2), fontsize=16)
save(fig, "F_species_level.png")
FD["species_level"] = {"clusters": int(len(K)), "counts": cnt, "quality_counts": qn, "de_novo": int(len(dn)),
                       "novel_pct_of_de_novo": round(cnt.get("novel database", 0) / len(dn) * 100, 1),
                       "nothing_pct_of_de_novo": round(cnt.get("nothing", 0) / len(dn) * 100, 1),
                       "nothing_pct_of_all": round(cnt.get("nothing", 0) / len(K) * 100, 1),
                       "q_de_novo": int(dn.q.sum()), "q_nothing_pct": round(qn.get("nothing", 0) / dn.q.sum() * 100, 1),
                       "q_novel_pct": round(qn.get("novel database", 0) / dn.q.sum() * 100, 1),
                       "nothing_by_habitat": {k: int(v) for k, v in dn[dn.cat == "nothing"].habitats.value_counts().head(3).items()},
                       "novel_species_mean_samples": round(float(dn[dn.cat == "novel database"].n_samples.mean()), 2),
                       "nothing_species_mean_samples": round(float(dn[dn.cat == "nothing"].n_samples.mean()), 2)}

# ------------------------------------------------ where the reads go: 4 pilots
P = J("unbinned/threshold/reassembly_reads.json"); pil = ["SRR19116067", "SRR14626311", "SRR8556606", "SRR11594395"]
lab = {"SRR19116067": "SRR19116067\npermafrost", "SRR14626311": "SRR14626311\nwetland", "SRR8556606": "SRR8556606\nwetland",
       "SRR11594395": "SRR11594395\npeatland"}
cls = [("binned_reads_pct", "in a MAG"), ("unb_2.5_reads_pct", "unbinned ≥ 2.5 kb"), ("unb_2.0_reads_pct", "2–2.5 kb"),
       ("unb_1.0_reads_pct", "1–2 kb (new)"), ("unmapped_pct", "on no contig ≥ 1 kb")]
fig, ax = plt.subplots(figsize=(10, 5.6)); left = [0] * 4
for (k, l), col in zip(cls, [DEEP, TEAL, "#7FBFC7", ORANGE, "#D3E6E8"]):
    v = [P[r][k] for r in pil]; ax.barh([lab[r] for r in pil], v, left=left, color=col, label=l); left = [a + b for a, b in zip(left, v)]
ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel("% of the sample's reads"); ax.grid(axis="y", visible=False)
ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=3, frameon=False, fontsize=17)
save(fig, "F_reads.png")
FD["pilots"] = {r: {k: P[r][k] for k, _ in cls} | {"kbase": P[r]["kbase_2kb_floor_reads_pct"], "onekb": P[r]["reads_mapped_pct"]} for r in pil}

# ------------------------------------------------ 2 kb vs 1 kb floor over all collected samples
R = J("reasm1k/results/reassembly_reads.json") | {r: P[r] for r in pil}
S = J("reasm1k/results/reassembly_summary.json") | J("unbinned/threshold/reassembly_summary.json")
x = [o["kbase_2kb_floor_reads_pct"] for o in R.values()]; y = [o["reads_mapped_pct"] for o in R.values()]
gain = [b - a for a, b in zip(x, y)]
rep = [o["reasm_ge2kb_identical_or_contained_pct_bp"] for o in S.values()]
fig, ax = plt.subplots(figsize=(8.6, 6.2))
ax.plot([0, 100], [0, 100], color=GREY, lw=1.5, ls="--"); ax.scatter(x, y, s=46, color=TEAL, alpha=0.75, edgecolor="none")
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.set_xlabel("reads on contigs, KBase 2 kb floor (%)"); ax.set_ylabel("reads on contigs, 1 kb floor (%)")
ax.text(62, 52, "no gain", color=SLATE, fontsize=17, rotation=38)
save(fig, "F_floor.png")
FD["floor"] = {"samples": len(R), "gain_median": round(median(gain), 1), "gain_iqr": [round(pd.Series(gain).quantile(q), 1) for q in (.25, .75)],
               "rel_gain_median_pct": round(median([(b - a) / a * 100 for a, b in zip(x, y) if a > 1]), 0),
               "reproduce_samples": len(rep), "reproduce_ge99": sum(v >= 99 for v in rep), "reproduce_median": round(median(rep), 2)}

# ------------------------------------------------ species assignment by band (ground truth + real)
A = J("unbinned/threshold/assign_kbase_summary.json"); AR = J("unbinned/threshold/assign_reasm_summary.json")
bands = [("1.0-2.0", "1–2 kb"), ("2.0-2.5", "2–2.5 kb"), ("ge2.5", "≥ 2.5 kb")]
fig, axs = plt.subplots(1, 2, figsize=(12, 5.4), gridspec_kw={"width_ratios": [1.15, 1]})
ax = axs[0]; left = [0] * 3
for k, l, col in [("correct", "correct", TEAL), ("wrong", "wrong", ORANGE), ("ambiguous", "ambiguous", "#7FBFC7"), ("none", "no hit", "#D3E6E8")]:
    v = [A["ground_truth"][f"af50|{b}"][k] for b, _ in bands]; ax.barh([l2 for _, l2 in bands], v, left=left, color=col, label=l)
    left = [a + b for a, b in zip(left, v)]
ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_title("a  fragments of known MAGs", loc="left", fontsize=20); ax.set_xlabel("% of fragments")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4, frameon=False, fontsize=15); ax.grid(axis="y", visible=False)
ax = axs[1]
ss = [AR["real"][f"af50|{b}"]["contigs"]["same_sample"] for b, _ in bands]; cs = [AR["real"][f"af50|{b}"]["contigs"]["cross_sample"] for b, _ in bands]
ax.barh([l for _, l in bands], ss, color=DEEP, label="same-sample MAG"); ax.barh([l for _, l in bands], cs, left=ss, color=TEAL, label="other sample's MAG")
ax.invert_yaxis(); ax.set_xlim(0, 30); ax.set_title("b  real unbinned contigs (4 pilots)", loc="left", fontsize=20); ax.set_xlabel("% matching a MAG species")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=15); ax.grid(axis="y", visible=False)
fig.tight_layout(); save(fig, "F_assign.png")
FD["assign"] = {b: {"gt_correct": A["ground_truth"][f"af50|{b}"]["correct"], "gt_precision": A["ground_truth"][f"af50|{b}"]["precision"],
                    "real_match": round(ss[i] + cs[i], 1), "real_same": ss[i]} for i, (b, _) in enumerate(bands)}

# ------------------------------------------------ genes by band
G = J("unbinned/threshold/genes_summary.json")["pooled"]; GO = J("unbinned/threshold/genes_summary.json")["only_in"]
gb = [("binned", "in a MAG"), ("unb_2.5", "unbinned ≥ 2.5 kb"), ("unb_2.0", "2–2.5 kb"), ("unb_1.0", "1–2 kb")]
mets = [("open_partial_pct", "genes at\na contig edge"), ("bakta_vs_open_pct", "found\nby Bakta"), ("hypothetical_pct", "hypothetical"), ("KO_pct", "with a KO")]
fig, ax = plt.subplots(figsize=(11.5, 5.6)); wd = 0.2
for i, ((k, l), col) in enumerate(zip(gb, [DEEP, TEAL, "#7FBFC7", ORANGE])):
    v = [G[k][m] for m, _ in mets]; xs = [j + (i - 1.5) * wd for j in range(len(mets))]
    ax.bar(xs, v, width=wd, color=col, label=l)
ax.set_xticks(range(len(mets))); ax.set_xticklabels([l for _, l in mets]); ax.set_ylabel("%"); ax.set_ylim(0, 100)
ax.legend(ncol=4, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.13), fontsize=17); ax.grid(axis="x", visible=False)
save(fig, "F_genes.png")
FD["genes"] = {k: {m: G[k][m] for m, _ in mets} | {"bp_pct": G[k]["bp_pct_of_all"], "rRNA_16S": G[k]["rRNA_16S"]} for k, _ in gb}
FD["genes"]["only_in_1kb"] = GO["unb_1.0"]

# ------------------------------------------------ shortcut test
SC = {r: J(f"reasm1k/shortcut_test/results/{r}.json") for r in ("SRR19116067", "SRR8556606")}
fig, ax = plt.subplots(figsize=(9.5, 5.2)); names = list(SC)
cpu = [SC[r]["B_cpu_vs_A_pct"] for r in names]; rg = [SC[r]["read_gain_over_kbase"]["B_share_of_A_gain_pct"] for r in names]
kept = [SC[r]["pairs"]["kept_pct"] for r in names]; xs = range(len(names))
ax.bar([i - 0.27 for i in xs], kept, 0.27, color="#7FBFC7", label="read pairs assembled")
ax.bar([i for i in xs], cpu, 0.27, color=ORANGE, label="CPU time")
ax.bar([i + 0.27 for i in xs], rg, 0.27, color=TEAL, label="read gain over KBase")
ax.axhline(100, color=SLATE, lw=1.5, ls="--"); ax.set_xticks(list(xs)); ax.set_xticklabels(names); ax.set_ylabel("shortcut, % of full re-assembly")
ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.14), fontsize=16); ax.grid(axis="x", visible=False); ax.set_ylim(0, 120)
save(fig, "F_shortcut.png")
FD["shortcut"] = {r: {"cpu_pct": SC[r]["B_cpu_vs_A_pct"], "kept_pct": SC[r]["pairs"]["kept_pct"], "read_gain_share": SC[r]["read_gain_over_kbase"]["B_share_of_A_gain_pct"],
                      "recovery_bp": SC[r]["recovery"]["target_bp_covered_pct"]} for r in names}

# ------------------------------------------------ job progress
done = {os.path.basename(f)[:-10] for f in glob.glob(os.path.expanduser("~/gtdbtk_kbase/reasm/*.collected"))} | set(pil)
prog = {}
for h, lab_h in (("poplar", "poplar"), ("local", "workstation"), ("tf", "TF")):
    d = pd.read_csv(f"reasm1k/reasm1k_list_{h}.tsv", sep="\t", header=None, names=["run", "rc", "bases", "u", "b", "m"])
    g = d.bases / 1e9; dn = d.run.isin(done)
    prog[lab_h] = {"samples_done": int(dn.sum()), "samples": len(d), "gbp_done": round(float(g[dn].sum())), "gbp": round(float(g.sum()))}
live = {}
if "--live" in sys.argv:
    cmd = ("cd /scratch1/afreiburger/wetland_bakta_asm; echo $(ls -d runs/*_reads.MEGAHIT.assembly/DONE 2>/dev/null | wc -l) "
           "$(ls -d runs/*_reasm1to2kb/DONE 2>/dev/null | wc -l) $(ls edge_runs/*/DONE 2>/dev/null | wc -l)")
    o = subprocess.run(["ssh", "-o", "BatchMode=yes", "poplar", cmd], capture_output=True, text=True, timeout=120, stdin=subprocess.DEVNULL).stdout.split()
    live = {"bakta_kbase_done": int(o[0]), "bakta_1to2_done": int(o[1]), "edge_done": int(o[2])}
fig, ax = plt.subplots(figsize=(10, 4.6)); hs = list(prog)
fr = [prog[h]["gbp_done"] / prog[h]["gbp"] * 100 for h in hs]
ax.barh(hs, [100] * 3, color="#D3E6E8"); ax.barh(hs, fr, color=TEAL)
for i, h in enumerate(hs):
    ax.text(101, i, f"{prog[h]['gbp_done']:,} / {prog[h]['gbp']:,} Gbp", va="center", fontsize=17, color=DARK)
ax.invert_yaxis(); ax.set_xlim(0, 135); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xlabel("% of reads re-assembled (1 kb floor)"); ax.grid(axis="y", visible=False)
save(fig, "F_progress.png")
tot_d = sum(p["gbp_done"] for p in prog.values()); tot = sum(p["gbp"] for p in prog.values())
FD["progress"] = {"hosts": prog, "samples_done": len(done), "gbp_done": tot_d, "gbp": tot, "pct": round(tot_d / tot * 100, 1), **live}

json.dump(FD, open(os.path.join(HERE, "figure_data.json"), "w"), indent=1)
print(json.dumps({k: FD[k] for k in ("floor", "progress")}, indent=1))
