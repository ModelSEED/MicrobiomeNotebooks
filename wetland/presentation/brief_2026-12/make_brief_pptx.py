#!/usr/bin/env python
"""make_brief_pptx.py -- the December 2026 status deck of the wetland metagenome project (781 peatland, wetland and
permafrost metagenomes; 13,164 MAGs), as a PowerPoint file in the style of the salterns, EmilyKin and
codiffusion_bioreactor briefs (same palette, Cambria headings over Calibri, one figure per slide with stat cards beside
it, a sources footer, and the explanation in the speaker notes). The style helpers are copied unchanged from
salterns/presentation/brief_2026-12/make_brief_pptx.py.

The numbers on the slides are read from figure_data.json, which make_brief_figures.py computes from the repository's
result files (run it first, with --live for the job progress on poplar).

  ~/Documents/py_venv/bin/python -I presentation/brief_2026-12/make_brief_figures.py --live   (from wetland/)
  ~/Documents/py_venv/bin/python -I presentation/brief_2026-12/make_brief_pptx.py
  -> presentation/brief_2026-12/wetland_brief_panels_2026-12.pptx
"""
import json
import os

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "wetland_brief_panels_2026-12.pptx")
FD = json.load(open(os.path.join(HERE, "figure_data.json")))
CE, AN, PI, FL, AS, GE, SC, PR = (FD[k] for k in ("census", "annotation", "pilots", "floor", "assign", "genes", "shortcut", "progress"))
ID = FD["identification"]
KO, SL = FD["ko"], FD["species_level"]
BX = json.load(open(os.path.join(HERE, "..", "..", "bakta", "insdc_fix", "summary.json")))   # 2026-12-22, collect_and_plot.py

# ------------------------------------------------ palette and type (prFBA make_deck.py)
INK = RGBColor(0x10, 0x29, 0x2E)
DEEP = RGBColor(0x05, 0x34, 0x3D)
CARD_DARK = RGBColor(0x0A, 0x4A, 0x55)
TEAL = RGBColor(0x02, 0x80, 0x90)
SEAFOAM = RGBColor(0x00, 0xA8, 0x96)
MINT = RGBColor(0x02, 0xC3, 0x9A)
AMBER = RGBColor(0xE8, 0x87, 0x1A)
AMBER_TXT = RGBColor(0xC9, 0x6E, 0x0A)
MUTED = RGBColor(0x5B, 0x71, 0x79)
LIGHT = RGBColor(0xEF, 0xF5, 0xF5)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
PAPER = RGBColor(0xFA, 0xFC, 0xFC)            # content-slide background, the charts' own
PALE_MINT = RGBColor(0xCF, 0xE3, 0xE3)
HEAD, BODY = "Cambria", "Calibri"
W, H = 13.333, 7.5
M = 0.6
TITLE_Y, TITLE_H = 0.42, 0.85
BODY_TOP = 1.5


# ------------------------------------------------ helpers (prFBA make_deck.py)
def textbox(slide, x, y, w, h, *, anchor=MSO_ANCHOR.TOP):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = anchor
    return tf


def para(tf, text, *, size=15, bold=False, color=INK, font=BODY, space_after=6,
         align=PP_ALIGN.LEFT, italic=False, first=False, line=None):
    p = tf.paragraphs[0] if first else tf.add_paragraph()
    p.alignment = align
    p.space_after = Pt(space_after)
    if line:
        p.line_spacing = line
    r = p.add_run()
    r.text = text
    f = r.font
    f.size, f.bold, f.italic, f.name = Pt(size), bold, italic, font
    f.color.rgb = color
    return p


def rect(slide, x, y, w, h, fill, *, shape=MSO_SHAPE.ROUNDED_RECTANGLE, line=None, adj=0.06):
    s = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line
        s.line.width = Pt(1)
    s.shadow.inherit = False
    if shape == MSO_SHAPE.ROUNDED_RECTANGLE:
        try:
            s.adjustments[0] = adj
        except (IndexError, AttributeError):
            pass
    s.text_frame.word_wrap = True
    s.text_frame.vertical_anchor = MSO_ANCHOR.TOP
    return s


def blank(prs):
    return prs.slides.add_slide(prs.slide_layouts[6])


def background(slide, color):
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = color


def title(slide, text, *, sub=None, dark=False):
    tf = textbox(slide, M, TITLE_Y, W - 2 * M, TITLE_H)
    para(tf, text, size=30, bold=True, color=WHITE if dark else INK, font=HEAD, first=True, space_after=2)
    if sub:
        para(tf, sub, size=13.5, color=MINT if dark else MUTED, space_after=0)


def stat(slide, x, y, w, value, label, *, color=TEAL, vsize=28, h=1.45, tint=LIGHT, label_color=MUTED,
         label_size=12):
    card = rect(slide, x, y, w, h, tint)
    tf = card.text_frame
    tf.margin_left = tf.margin_right = Inches(0.16)
    tf.margin_top = tf.margin_bottom = Inches(0.12)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(tf, value, size=vsize, bold=True, color=color, font=HEAD, first=True, space_after=2)
    para(tf, label, size=label_size, color=label_color, space_after=0, line=0.95)
    return card


def footer(slide, text, *, dark=False):
    tf = textbox(slide, M, H - 0.6, W - 2 * M, 0.3)
    para(tf, text, size=11, color=MINT if dark else MUTED, first=True, space_after=0)


def notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


def picture(slide, name, x, y, *, w=None, h=None, alt=""):
    kw = {}
    if w is not None:
        kw["width"] = Inches(w)
    if h is not None:
        kw["height"] = Inches(h)
    pic = slide.shapes.add_picture(os.path.join(HERE, name), Inches(x), Inches(y), **kw)
    pic.name = name.rsplit(".", 1)[0]
    if alt:                                    # alt text, for screen readers
        pic._element.nvPicPr.cNvPr.set("descr", alt)
    return pic


# ------------------------------------------------ the figure-and-cards slide
FIG_W = 8.55                                 # chart width; the cards take the rest
CARD_X = M + FIG_W + 0.3
CARD_W = W - M - CARD_X


def figure_slide(prs, *, head, sub, fig, alt, cards, foot, text):
    """One chart on the left, three stat cards on the right (prFBA brief slides 6-8)."""
    s = blank(prs)
    background(s, PAPER)
    title(s, head, sub=sub)
    picture(s, fig, M, BODY_TOP + 0.15, w=FIG_W, alt=alt)
    for i, (value, label, color) in enumerate(cards):
        stat(s, CARD_X, BODY_TOP + 0.15 + i * 1.62, CARD_W, value, label, color=color, h=1.42)
    footer(s, foot)
    notes(s, text)
    return s



# ------------------------------------------------ salterns additions to the helpers
def fig_slide(prs, *, head, sub, fig, alt, cards, foot, text, fig_w=FIG_W):
    """figure_slide with the chart centred vertically on the card column."""
    from PIL import Image
    s = blank(prs)
    background(s, PAPER)
    title(s, head, sub=sub)
    wpx, hpx = Image.open(os.path.join(HERE, fig)).size
    fh = fig_w * hpx / wpx
    top, bottom = BODY_TOP + 0.15, BODY_TOP + 0.15 + 2 * 1.62 + 1.42
    picture(s, fig, M, max(top, top + (bottom - top - fh) / 2), w=fig_w, alt=alt)
    cx = M + fig_w + 0.3
    for i, (value, label, color) in enumerate(cards):
        stat(s, cx, top + i * 1.62, W - M - cx, value, label, color=color, h=1.42, vsize=26)
    footer(s, foot)
    notes(s, text)
    return s


def stage_cards(s, stages, *, y, h, num_size=28):
    """The pipeline row of the EmilyKin/codiffusion decks: cards joined by arrows, the last one dark."""
    arrow_w, gap = 0.3, 0.08
    n = len(stages)
    cw = (W - 2 * M - (n - 1) * (arrow_w + 2 * gap)) / n
    for i, (num, name, detail, crit) in enumerate(stages):
        x = M + i * (cw + arrow_w + 2 * gap)
        last = i == n - 1
        card = rect(s, x, y, cw, h, DEEP if last else LIGHT)
        tf = card.text_frame
        tf.margin_left = tf.margin_right = Inches(0.14)
        tf.margin_top = Inches(0.18)
        para(tf, num, size=num_size, bold=True, color=MINT if last else TEAL, font=HEAD, first=True, space_after=2)
        para(tf, name, size=14.5, bold=True, color=WHITE if last else INK, space_after=5)
        para(tf, detail, size=11.5, color=PALE_MINT if last else MUTED, space_after=5, line=0.98)
        para(tf, crit, size=11.5, color=WHITE if last else INK, space_after=0, line=0.98)
        if not last:
            ar = s.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(x + cw + gap), Inches(y + h / 2 - 0.13),
                                    Inches(arrow_w), Inches(0.26))
            ar.fill.solid()
            ar.fill.fore_color.rgb = TEAL
            ar.line.fill.background()
            ar.shadow.inherit = False


def band(s, y, head, text, *, h=0.95):
    b = rect(s, M, y, W - 2 * M, h, WHITE, line=RGBColor(0xCF, 0xE0, 0xE1))
    tf = b.text_frame
    tf.margin_left = tf.margin_right = Inches(0.3)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = para(tf, head + "   ", size=13, bold=True, color=TEAL, first=True, space_after=0)
    r = p.add_run()
    r.text = text
    r.font.size, r.font.name, r.font.color.rgb = Pt(13.5), BODY, INK


def table_rows(s, header, rows, *, y, widths, row_h, size=12.5, head_size=12, first_bold=True):
    """A plain table of rounded rows: a teal header line, then one light card per row."""
    x0 = M
    tf = None
    xs = [x0]
    for w in widths[:-1]:
        xs.append(xs[-1] + w)
    for x, w, t in zip(xs, widths, header):
        tf = textbox(s, x + 0.15, y, w - 0.3, 0.3)
        para(tf, t, size=head_size, bold=True, color=TEAL, first=True, space_after=0)
    y += 0.36
    for i, row in enumerate(rows):
        rect(s, x0, y, sum(widths), row_h - 0.08, LIGHT if i % 2 == 0 else WHITE,
             line=None if i % 2 == 0 else RGBColor(0xDC, 0xE6, 0xE6))
        for j, (x, w, t) in enumerate(zip(xs, widths, row)):
            tf = textbox(s, x + 0.15, y + 0.05, w - 0.3, row_h - 0.18, anchor=MSO_ANCHOR.MIDDLE)
            para(tf, t, size=size, bold=(j == 0 and first_bold), color=INK if j != 1 else MUTED, first=True,
                 space_after=0, line=0.95)
        y += row_h
    return y



# ------------------------------------------------ slides
T = CE["tiers"]
P1 = PI["SRR19116067"]


def s_cover(prs):
    s = blank(prs)
    background(s, DEEP)
    tf = textbox(s, M, 1.3, W - 2 * M, 2.3)
    para(tf, "Wetland metagenomes", size=60, bold=True, color=WHITE, font=HEAD, first=True, space_after=2)
    para(tf, "781 peatland, wetland and permafrost metagenomes: MAGs, the sequence the MAGs miss, and the road to "
             "community models", size=22, color=MINT, font=HEAD, space_after=0)
    chips = (f"781 metagenomes → {CE['mags']:,} MAGs, {CE['species_clusters']:,} species",
             f"1 kb contig floor: +{FL['gain_median']:.0f} points of reads (median)",
             "Community models: proposed, not yet built")
    gap = 0.3
    cw = (W - 2 * M - gap * (len(chips) - 1)) / len(chips)
    for i, t in enumerate(chips):
        c = rect(s, M + i * (cw + gap), 4.0, cw, 0.75, CARD_DARK, line=SEAFOAM)
        ctf = c.text_frame
        ctf.margin_top = ctf.margin_bottom = 0
        ctf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(ctf, t, size=16, bold=True, color=WHITE, align=PP_ALIGN.CENTER, first=True, space_after=0)
    tf2 = textbox(s, M, 5.9, W - 2 * M, 0.7)
    para(tf2, "Andrew Freiburger  ·  Status update, 2 December 2026", size=13, color=MINT,
         first=True, space_after=0)
    notes(s, "A status update on the wetland metagenome project. The set is every peatland, wetland and permafrost "
             "metagenome imported into KBase (narrative 261700, 781 runs). The deck covers four parts: the MAG catalogue "
             "(assembly, binning, quality, taxonomy, annotation), the decision to process every sample with a 1 kb contig "
             "floor and what that adds, the jobs now running, and a proposal for community models built from the MAGs, "
             "drawing on the codiffusion_bioreactor and EmilyKin pipelines. Every number is read from the repository's "
             "result files by presentation/brief_2026-12/make_brief_figures.py (figure_data.json).")


def s_system(prs):
    fig_slide(prs, head="781 metagenomes from 85 sites in 16 countries",
              sub="Every peatland, wetland and permafrost run imported into KBase (narrative 261700); one Swedish peatland gives 30 % of the MAGs",
              fig="M_sampling_sites_map.png", alt="World map of sampling sites, sized by MAG count and coloured by habitat",
              cards=((f"{CE['mags_by_habitat']['Peatlands']:,}", "MAGs from peatlands; 5,534 from wetlands, 650 from permafrost regions", TEAL),
                     ("1,400 → 781", "runs in the sample metadata → imported: 612 skipped because SPIRE already has MAGs for their BioSamples, 7 lack an accession", TEAL),
                     ("87.8 %", "of the MAGs come from the USA, Sweden and China; the tropics and the south are barely sampled", AMBER_TXT)),
              foot="Sample_metadata_wetland_only.csv  ·  census/outputs/mag_census.tsv  ·  census/DATA_SCOPE.md",
              text="The project takes every peatland, wetland and permafrost metagenome in the curated sample metadata that "
                   "has an INSDC accession and no MAGs in SPIRE v1: 781 paired-end runs. The 612 runs whose BioSamples already "
                   "have SPIRE MAGs were skipped at import so as not to re-derive published MAGs; their organisms still enter "
                   "the census through the novel-genome database. Sampling is concentrated: a single Swedish peatland site "
                   "(Stordalen) gives 3,885 MAGs, and three countries give 88 %.")


def s_pipeline(prs):
    s = blank(prs)
    background(s, PAPER)
    title(s, "Two routes: the MAG catalogue and the whole assemblies",
          sub="Top row: assembly, binning, quality, taxonomy, census, annotation  ·  bottom: 1 kb re-assembly, read mapping, coding-mode Bakta, edge-gene pass")
    picture(s, "M_pipeline.png", M, BODY_TOP + 0.6, w=W - 2 * M, alt="Pipeline diagram of the MAG route and the assembly route")
    band(s, 5.25, "WHERE", "KBase apps for assembly and binning; GTDB-Tk on the workstation; CheckM2, skani, DRAM2, Bakta "
                          "and KBDL on poplar; re-assembly on poplar, the workstation and TF.", h=0.85)
    footer(s, "Wetland_MAG_Scope_Report.pdf (2 Dec)  ·  METHODS.md  ·  report_build/pipeline.dot")
    notes(s, "The MAG route is complete: MEGAHIT assemblies in KBase (contigs of at least 2 kb), binning with MetaBAT2, "
             "MaxBin2 and CONCOCT reconciled by DAS Tool on contigs of at least 2.5 kb, CheckM2 and CheckM quality, GTDB-Tk "
             "R232 taxonomy, a skani species census against R232 and a novel-genome database, and annotation of the 1,206 "
             "representatives with DRAM2, Bakta and TRANSYT, plus KBDL genome objects for nearly every MAG. The assembly "
             "route started on 29 November: every sample is re-assembled with a 1 kb floor, its reads are mapped for "
             "abundance, and the whole assemblies are annotated, so that what the MAGs miss can be identified and later "
             "modelled. The dashed box, the unbinned-contig step, is designed but not started.")


def s_scope(prs):
    s = blank(prs)
    background(s, PAPER)
    title(s, "From 781 runs to 1,206 annotated representatives",
          sub="Each stage with its rule; the last card is the set that is annotated and ready for models")
    stage_cards(s, (("781", "assembled", "MEGAHIT 1.2.9 in KBase, contigs ≥ 2 kb", "11 failures re-run on 15–16 Nov"),
                    ("713", "with MAGs", "DAS Tool bins ≥ 50 % / < 10 % (single-copy genes)", "68 assemblies gave no bin"),
                    (f"{CE['mags']:,}", "MAGs", "CheckM2: 4,304 high, 7,011 medium", "narrative 272312"),
                    (f"{CE['species_clusters']:,}", "species clusters", "skani ANI ≥ 95 %, AF ≥ 50 %", f"{CE['clusters_r232']:,} R232 · {CE['clusters_de_novo']:,} de novo"),
                    ("1,206", "representatives", "high quality, species seen in ≥ 2 samples", "DRAM2 · Bakta · TRANSYT")),
                y=BODY_TOP + 0.2, h=3.2)
    band(s, 5.0, "ALSO", f"{CE['quality_clusters']:,} species clusters have a MAG > 70 % complete and < 10 % contaminated: the "
                        "pool for a larger model set. 13,115 MAGs are built as KBDL genomes; 49 wait on a Bakta edge-case fix.", h=0.95)
    footer(s, "census/outputs/headline.json  ·  census/outputs/cluster_reps.tsv  ·  census/outputs/dram2_hq_multisample_run4.tsv")
    notes(s, "The funnel from runs to representatives. All 781 runs assembled; 713 gave at least one bin passing DAS Tool's "
             "single-copy-gene rule. The 13,164 MAGs fall into 6,198 species clusters at the GTDB species rule (skani "
             "ANI 95 %, aligned fraction 50 %): 1,908 named by GTDB R232 and 4,290 de novo. The representative set used for "
             "annotation is one high-quality MAG per species seen in at least two samples: 1,206 MAGs. 4,240 clusters have a "
             "MAG of at least 70 % completeness and under 10 % contamination, which is the natural ceiling for a model set.")


def s_quality(prs):
    fig_slide(prs, head="Two thirds of the MAGs are medium quality or better",
              sub="CheckM2 1.1.0 tiers by habitat (MIMAG-style completeness / contamination; rRNA and tRNA not yet required)",
              fig="F_quality.png", alt="Stacked bars of high, medium and low quality MAGs per habitat",
              cards=((f"{T['high']:,}", "high-quality MAGs (> 90 % complete, < 5 % contaminated); " f"{T['medium']:,} medium", TEAL),
                     (f"{CE['median_completeness']} % / {CE['median_contamination']} %", "median completeness / contamination (CheckM2)", TEAL),
                     ("18 % vs 79 %", "of 489 CPR MAGs pass 70 / 10 under CheckM v1 vs CheckM2: v1 under-rates reduced genomes", AMBER_TXT)),
              foot="census/outputs/mag_census.tsv  ·  KBase report CheckM2_all_MAGs_report_20261124 (272312/20991/1)",
              text="CheckM2 is the census estimate of quality; it chose its specific neural-network model for 2,244 MAGs and "
                   "the general model for the rest. The tiers follow MIMAG thresholds on completeness and contamination; rRNA "
                   "and tRNA genes are not yet required, though Bakta and DRAM2 have called them for the representatives. "
                   "CheckM v1 is stored on every KBase MAG object, but it under-rates reduced genomes: for 489 CPR "
                   "(Patescibacteriota) MAGs only 18 % pass 70 / 10 under v1 against 79 % under CheckM2.")


def s_identity(prs):
    fig_slide(prs, head="Half the MAGs are named species; wetlands are the least known",
              sub="GTDB R232 species, plus species already recovered by other metagenome studies (novel_all_representatives, 78,132 genomes)",
              fig="M_novel_database_by_habitat.png", alt="Share of MAGs in an R232 species, novel-database species or unmatched, per habitat",
              cards=(("50.6 %", f"of MAGs ({CE['r232_species_mags']:,}) fall in a GTDB R232 species", TEAL),
                     ("+9.1 %", "(1,192 MAGs) match a species in the novel-genome database, nearly all SPIRE MAGs", TEAL),
                     (f"{CE['known_pct_by_habitat']['Wetlands']} %", "of wetland MAGs are in a known species, against 56.5 % (peat) and 59.2 % (permafrost)", AMBER_TXT)),
              foot="census/outputs/headline.json  ·  census/run_census_compute_run4.sh (skani 0.3.1, brute force)  ·  kbdl_build/skani_sweep/",
              text="Species assignment uses one rule throughout: skani ANI of at least 95 % over at least 50 % aligned "
                   "fraction, from a brute-force search of every MAG. GTDB R232 places 6,658 MAGs. The novel-genome database "
                   "adds 1,192 more; 861 of its matches are SPIRE MAGs from the BioSamples of the 612 skipped runs, so it "
                   "recovers organisms the import deliberately left out. 5,314 MAGs (40.4 %) match nothing at species level. "
                   "The same search repeated through KBDL agreed on 19,126 of 19,131 pairs.")


def s_novel_families(prs):
    tf = list(ID["top_families"].items())
    ph = ID["novel_only_phyla_top"]; ph1, ph2 = list(ph.items())[:2]
    fig_slide(prs, head="What only the novel-genome database could name",
              sub=f"The {ID['novel_only']:,} MAGs with no GTDB R232 species that match a species in novel_all_representatives, by GTDB family (top 20 of {ID['novel_only_families']})",
              fig="F_novel_families.png", alt="Bar chart of the families of MAGs identified only by the novel-genome database",
              cards=((f"{ID['novel_only_families']} families", f"spread the {ID['novel_only']:,} MAGs: no single lineage dominates; the largest, {tf[0][0]}, has {tf[0][1][0]}", TEAL),
                     (f"{tf[8][1][0]} of {tf[8][1][1]}", f"{tf[8][0]} MAGs get a species only here; also {tf[9][1][0]} of {tf[9][1][1]} Methanotrichaceae (acetoclastic methanogens)", TEAL),
                     (f"{ID['novel_only_by_habitat']['Peatlands']:,}", f"of them are from peatlands, {ID['novel_only_by_habitat']['Wetlands']} wetlands, {ID['novel_only_by_habitat']['Permafrost regions']} permafrost; {ID['novel_only_new_genus']} sit in genera GTDB cannot name", AMBER_TXT)),
              foot="census/outputs/mag_census.tsv (novel_all_representatives_species_hit, cluster_source, r232_classification)  ·  family = GTDB-Tk R232 lineage",
              text="These are the MAGs that the novel-genome database identifies and GTDB R232 does not: skani ANI of at least 95 % "
                   "over at least 50 % aligned fraction to a genome in novel_all_representatives (SPIRE and MGnify MAGs, AllTheBacteria "
                   "and BV-BRC isolates), with no R232 species. The family is the GTDB-Tk R232 lineage of the MAG, which places it "
                   "even when no species is named. The 1,192 MAGs spread over 233 families; the number beside each bar is the "
                   "family's share of all census MAGs in it. Some lineages depend heavily on the database: UBA8401 gets a species for "
                   "21 of its 25 MAGs only here, and Methanotrichaceae, the acetoclastic methanogens central to peat methane, 19 of 38. "
                   f"By phylum the largest groups are {ph1[0]} ({ph1[1]}) and {ph2[0]} ({ph2[1]}).")


def s_unidentified(prs):
    d, h = ID["unidentified_depth"], ID["unidentified_by_habitat"]
    deep = d["family"] + d["order"] + d["class"] + d["phylum"]
    fig_slide(prs, head=f"{ID['unidentified']:,} MAGs match no species in any database",
              sub="No species in GTDB R232, the novel-genome database (all representatives or HQ isolates) or GTDB r220; panel a: the first rank GTDB-Tk cannot name",
              fig="F_unidentified.png", alt="Bars of the novelty depth of unidentified MAGs, and their share per habitat",
              cards=((f"{ID['unidentified']:,}", f"MAGs ({ID['unidentified'] / CE['mags'] * 100:.0f} %) unidentified at species level; {ID['unidentified_hq']:,} of them high quality", AMBER_TXT),
                     (f"{d['genus']:,} + {deep}", f"are new genera, and {deep} new families or deeper ({d['phylum']} new phyla); {d['species']:,} are new species in known genera", TEAL),
                     (f"{h['Wetlands'][0] / h['Wetlands'][1] * 100:.0f} %", f"of wetland MAGs are unidentified, against {h['Peatlands'][0] / h['Peatlands'][1] * 100:.0f} % (peat) and {h['Permafrost regions'][0] / h['Permafrost regions'][1] * 100:.0f} % (permafrost)", TEAL)),
              foot="census/outputs/mag_census.tsv  ·  first_unnamed_rank from GTDB-Tk R232  ·  5,314 without an R232 or novel-database species, 48 of which match only GTDB r220",
              text=f"A MAG counts as unidentified when no species-level match exists in any database searched: GTDB R232 (GTDB-Tk), "
                   f"the novel-genome database (all 78,132 representatives, and the HQ isolate set), and GTDB r220 used by the original "
                   f"handoff. That leaves {ID['unidentified']:,} MAGs; the scope report's 5,314 counts only R232 and the novel database, "
                   f"and 48 of those match an r220 species that R232 no longer carries. Most are new species in named genera "
                   f"({d['species']:,}); {d['genus']} sit in unnamed genera and {deep} are new at family level or deeper, including "
                   f"{d['phylum']} candidate new phyla. They spread across {ID['unidentified_families']} named families, led by "
                   "Acidobacteriaceae and Steroidobacteraceae. Wetland MAGs are the least characterised: about half match nothing.")


def s_species_level(prs):
    c, q = SL["counts"], SL["quality_counts"]
    fig_slide(prs, head="Per species, most of what GTDB misses matches nothing",
              sub=f"The {SL['clusters']:,} species clusters (skani ANI ≥ 95 %, AF ≥ 50 %); a cluster matches a database if any member does at species level",
              fig="F_species_level.png", alt="Stacked bars of species clusters by the database that identifies them",
              cards=((f"{c['novel database']} of {SL['de_novo']:,}", f"species without an R232 name hit the novel-genome database ({SL['novel_pct_of_de_novo']} %); {c.get('GTDB r220 only', 0)} only GTDB r220", TEAL),
                     (f"{SL['nothing_pct_of_de_novo']} %", f"of them ({c['nothing']:,}) hit nothing: {SL['nothing_pct_of_all']} % of all species clusters", AMBER_TXT),
                     (f"{SL['q_nothing_pct']} %", f"still hit nothing among the {SL['q_de_novo']:,} with a MAG > 70 % / < 10 % ({SL['q_novel_pct']} % hit the novel database)", TEAL)),
              foot="census/outputs/clusters.tsv (any_member_in_novel_*), mag_census.tsv (gtdb_r220_consolidated_species_hit)",
              text=f"Counting species instead of MAGs shrinks the novel database's role. It names 9.1 % of MAGs (1,192) but only "
                   f"{SL['novel_pct_of_de_novo']} % of the species GTDB R232 misses, because the species it finds recur: on average in "
                   f"{SL['novel_species_mean_samples']} samples, against {SL['nothing_species_mean_samples']} for species that match "
                   f"nothing. {c['nothing']:,} species, {SL['nothing_pct_of_all']} % of all clusters, match no database, mostly from "
                   f"wetlands ({SL['nothing_by_habitat'].get('Wetlands', 0):,}) and peatlands ({SL['nothing_by_habitat'].get('Peatlands', 0):,}). "
                   f"Restricting to clusters with a good MAG (> 70 % complete, < 10 % contaminated) barely changes it: {SL['q_nothing_pct']} % "
                   "of those without an R232 name still match nothing. The high-quality isolate set (novel_hq_v2) matches no such species.")


def s_annotation(prs):
    s = blank(prs)
    background(s, PAPER)
    title(s, "The representatives are fully annotated", sub="1,206 high-quality MAGs; coding and non-coding genes; transporters")
    table_rows(s, ("Tool", "What", "Result"), (
        ("DRAM2 (beta17)", "coding + non-coding, KOfam/Pfam/dbCAN/MEROPS", "1,206 MAGs; KO thresholds applied per KO"),
        ("Bakta 1.11.4 (full)", "coding + non-coding, UniRef/KEGG/EC/COG", f"{AN['bakta_cds']:,} CDS ({AN['bakta_hyp_pct']} % hypothetical, {AN['bakta_ko_pct']} % with KO); "
                                                                           f"{AN['bakta_trna']:,} tRNA; {AN['bakta_16s']} 16S"),
        ("TRANSYT (KBDL)", "transport reactions", f"{AN['transyt_mags']:,} MAGs; {AN['transyt_genes']:,} genes; median {AN['transyt_median_msrxn']:.0f} ModelSEED transport reactions per MAG"),
        ("KBDL genome build", "Bakta structural calls, all MAGs", f"{AN['kbdl_built']:,} of 13,164; 49 wait on a Bakta edge-case fix"),
    ), y=BODY_TOP + 0.15, widths=(2.6, 4.0, W - 2 * M - 6.6), row_h=0.95, size=14)
    band(s, 5.55, "GAPS", "TRANSYT through KBDL returns no TC numbers (only the word 'transporter'); KBDL stores no CDS functions yet; "
                          "4 representatives lack a KBDL genome, so they have no TRANSYT.", h=0.85)
    footer(s, "dram2/results/  ·  bakta/results/summary.json  ·  transyt/results/summary.json  ·  kbdl_build/")
    notes(s, "Two annotation routes cover each representative, so models can draw on KOfam-based KOs (DRAM2) and on "
             "UniRef-based products and cross-references (Bakta). Bakta's KO coverage is low on these divergent MAGs because "
             "it attaches KEGG cross-references only at the UniRef90 level; DRAM2's KOfam HMMs are the better KO source. "
             "TRANSYT, run natively in KBDL, gives ModelSEED transport reactions for 1,202 MAGs, which a model build can add "
             "directly. Two gaps: TRANSYT's output carries no TC numbers, and KBDL does not yet store CDS functions.")


def s_reads(prs):
    fig_slide(prs, head="The MAGs hold a minority of each sample's reads",
              sub="Where the reads of the four pilot samples map (minimap2 -x sr to the 1 kb re-assembly; primary alignments)",
              fig="F_reads.png", alt="Stacked bars of read shares per pilot sample",
              cards=((f"{min(p['binned_reads_pct'] for p in PI.values()):.0f}–{max(p['binned_reads_pct'] for p in PI.values()):.0f} %", "of reads lie on MAG contigs", TEAL),
                     (f"{min(p['unb_1.0_reads_pct'] for p in PI.values()):.0f}–{max(p['unb_1.0_reads_pct'] for p in PI.values()):.0f} %", "lie on 1–2 kb contigs that KBase dropped", AMBER_TXT),
                     (f"{min(p['unmapped_pct'] for p in PI.values()):.0f}–{max(p['unmapped_pct'] for p in PI.values()):.0f} %", "lie on no contig of at least 1 kb", TEAL)),
              foot="unbinned/threshold/reassembly_reads.json  ·  unbinned/reassembly/reads_by_class.py",
              text="Reads, not k-mer coverage, measure how much of a sample each class of contig explains: MEGAHIT's multi= "
                   "value depends on the k at which a contig was finished and favours long contigs. In the four pilot samples, "
                   "MAG contigs carry 12 to 38 % of all reads. Unbinned contigs of at least 2.5 kb carry 9 to 23 %, and the 1–2 kb "
                   "contigs that the KBase 2 kb floor dropped carry 12 to 20 % – as much as all unbinned long contigs together.")


def s_floor(prs):
    fig_slide(prs, head="A 1 kb floor adds a tenth of the reads, and leaves the MAGs intact",
              sub=f"{FL['samples']} samples re-assembled so far (smallest first): reads on contigs at KBase's 2 kb floor vs the 1 kb re-assembly",
              fig="F_floor.png", alt="Scatter of reads on contigs at the 2 kb floor against the 1 kb floor", fig_w=6.6,
              cards=((f"+{FL['gain_median']} points", f"median reads gained per sample (IQR {FL['gain_iqr'][0]}–{FL['gain_iqr'][1]}); about +{FL['rel_gain_median_pct']:.0f} % relative", TEAL),
                     (f"{FL['reproduce_ge99']} of {FL['reproduce_samples']}", f"re-assemblies reproduce the KBase contigs at ≥ 99 % of bases (median {FL['reproduce_median']} %)", TEAL),
                     ("Standard", "since 29 Nov: every sample re-assembled with --min-contig-len 1000, all read processing on it", AMBER_TXT)),
              foot="reasm1k/results/reassembly_reads.json, reassembly_summary.json  ·  unbinned/reassembly/compare_reassembly.py",
              text="MEGAHIT drops short contigs only at its last step and KBase kept no intermediate files, so the 1–2 kb "
                   "contigs need a re-assembly. Run with the KBase app's parameters except a 1 kb floor, MEGAHIT reproduces the "
                   "KBase assembly exactly: the same contigs of at least 2 kb, so the MAGs are unchanged. The three samples "
                   "under 99 % are tiny assemblies under 1 Mbp with identical contig counts and total length. The 1–2 kb contigs "
                   "raise the reads on contigs by a median of about 11 points. Samples run smallest first, so this early "
                   "sample skews to small runs.")


def s_assign(prs):
    fig_slide(prs, head="Short contigs can be placed in species as precisely as long ones",
              sub="minimap2 asm20 against all 13,164 MAGs; a species is assigned at ≥ 95 % identity over ≥ 50 % of the contig, if no other species ties",
              fig="F_assign.png", alt="Assignment outcome of MAG fragments and of real unbinned contigs per length band",
              cards=((f"{AS['1.0-2.0']['gt_precision']:.0f} %", f"precision for 1–2 kb fragments of known MAGs ({AS['ge2.5']['gt_precision']:.0f} % for ≥ 2.5 kb)", TEAL),
                     (f"{AS['1.0-2.0']['real_match']:.0f} %", f"of real 1–2 kb unbinned contigs match a MAG species ({AS['ge2.5']['real_match']:.0f} % of ≥ 2.5 kb)", TEAL),
                     (f"{AS['1.0-2.0']['real_same']:.0f} %", "match a MAG from the same sample: only these may merge abundance into a MAG", AMBER_TXT)),
              foot="unbinned/threshold_assign.py  ·  unbinned/threshold/assign_kbase_summary.json, assign_reasm_summary.json",
              text="Ground truth comes from fragments cut out of MAGs in species seen in at least two samples, searched with "
                   "their own MAG excluded. 1–2 kb fragments find their species 76 % of the time with 96 % precision, about "
                   "the same as long fragments. Real unbinned contigs match far less often (16 to 21 %), because most come from "
                   "organisms with no MAG at all. The same-sample rule means only same-sample matches move abundance; the rest "
                   "only identify, or become synthetic genomes.")


def s_genes(prs):
    g1, gb = GE["unb_1.0"], GE["binned"]
    o = GE["only_in_1kb"]
    fig_slide(prs, head="Short contigs carry genes, but Bakta misses many of them",
              sub="Bakta 1.11.4 per contig class, pooled over the four pilots; 'found by Bakta' is against an edge-tolerant pyrodigal call",
              fig="F_genes.png", alt="Grouped bars of gene metrics per contig class",
              cards=((f"{g1['open_partial_pct']:.0f} %", "of genes on 1–2 kb contigs run off a contig end; Bakta (closed mode) never calls these", AMBER_TXT),
                     (f"{g1['bakta_vs_open_pct']:.0f} %", f"of their genes are found by Bakta ({gb['bakta_vs_open_pct']:.0f} % on MAG contigs)", TEAL),
                     (f"{o['KO_only']:,} KOs", f"appear only on 1–2 kb contigs; a bp-matched random set of long contigs adds ~{o['KO_only_null_mean']:,.0f}", TEAL)),
              foot="unbinned/threshold_genes.py  ·  unbinned/threshold/genes_summary.json, genes_only_in.tsv",
              text="Bakta calls genes on linear contigs with pyrodigal in closed mode, so a gene cut by the end of a contig is not "
                   "called. On 1–2 kb contigs three quarters of the genes touch an end, and Bakta finds 71 % of what an "
                   "edge-tolerant call finds. The genes it does call are mostly hypothetical (72 %) and rarely carry a KO (1 %). "
                   "The short contigs add some new functions, but fewer than the same length of long contigs would: they mostly "
                   "repeat known functions. They do carry about half of the 16S rRNA genes, because assemblies break around rRNA "
                   "operons.")


def s_bakta_method(prs):
    s = blank(prs)
    background(s, PAPER)
    title(s, "How 'found by Bakta' is measured",
          sub="A ratio of gene counts per contig class, pooled over the four pilots (unbinned/threshold_genes.py)")
    rows = [(lab, f"{GE[k]['bakta_vs_open_pct']:.1f} %", f"{GE[k]['open_partial_pct']:.1f} %")
            for k, lab in (("binned", "in a MAG"), ("unb_2.5", "unbinned ≥ 2.5 kb"), ("unb_2.0", "2–2.5 kb"), ("unb_1.0", "1–2 kb"))]
    table_rows(s, ("Contig class", "Bakta CDS ÷ edge-tolerant genes", "edge-tolerant genes that are partial"), rows,
               y=BODY_TOP + 0.05, widths=(3.4, 4.0, W - 2 * M - 7.4), row_h=0.56, size=14)
    band(s, 4.3, "NUMERATOR", "Bakta 1.11.4 CDS (meta mode) on the KBase assembly and on the 1–2 kb re-assembly contigs, "
                              "each assigned to the class of its contig.", h=0.7)
    band(s, 5.08, "DENOMINATOR", "pyrodigal 3.7.1, the gene finder inside Bakta, same meta mode, but closed=False: genes may "
                                "run off a contig end. Bakta always uses closed=True.", h=0.7)
    band(s, 5.86, "CAVEATS", "counts, not matched genes (a shortened internal call counts on both sides); the denominator "
                            "includes tiny edge pieces, so 29 % missing on 1–2 kb is an upper bound; the usable gain is the "
                            "edge pass's +32 %.", h=0.85)
    footer(s, "unbinned/threshold_genes.py  ·  unbinned/threshold/genes_per_class.tsv  ·  reasm1k/check_edge_vs_bakta.py")
    notes(s, "The percentage is Bakta's CDS count in a contig class divided by the number of genes an edge-tolerant "
             "pyrodigal call finds in the same contigs. Both use pyrodigal 3.7.1 in metagenome mode; the only difference "
             "is closed=False, which lets a gene run off a contig end. On SRR19116067 pyrodigal run with Bakta's own "
             "settings reproduced 82,391 of Bakta's 82,392 CDS, so the gap is exactly the edge-cut genes. Two caveats: "
             "the ratio compares counts, not gene-by-gene matches; and the edge-tolerant count includes very short "
             "fragments the edge pass later drops (12,679 under 60 amino acids on that sample), so the 29 % 'missing' on "
             "1–2 kb contigs is an upper bound. The usable addition is the edge pass's +32 % (26,590 genes).")


def s_ko(prs):
    fig_slide(prs, head="Few Bakta genes carry a KO: a database effect",
              sub=f"The 1,206 representatives: Bakta's UniRef-based annotation ({KO['bakta_cds']:,} CDS) vs DRAM2's KOfam profile HMMs ({KO['dram2_cds']:,} CDS)",
              fig="F_ko.png", alt="Bars comparing Bakta UniRef hits and KO share with DRAM2 KOfam hits",
              cards=((f"{KO['bakta_with a KO']} %", "of Bakta CDS have a KO: Bakta gives a KO only from a UniRef90 hit at ≥ 90 % identity that carries a KEGG cross-reference", AMBER_TXT),
                     (f"{KO['bakta_UniRef90 hit']} %", f"of genes reach a UniRef90 hit; {KO['bakta_UniRef50 hit only']} % only a UniRef50 hit (product name, no KO); {KO['ko_with_u90']:.0f} % of UniRef90 hits carry a KO", TEAL),
                     (f"{KO['dram2_KO passing its']} %", "of the same genes get a KO passing its KOfam threshold in DRAM2: use KOfam for KEGG-level claims", TEAL)),
              foot="bakta/results/summary.json  ·  dram2/results/dram2_per_mag_genes.tsv  ·  KOfam on all MAGs: kbdl_annotation/ (running)",
              text="Bakta assigns KEGG orthologs only through cross-references of UniRef90 clusters, and only when a protein "
                   "matches the cluster at 90 % identity or more over 80 % of both sequences. Proteins of environmental wetland "
                   "MAGs, 40 % of which are not even in a known species, mostly reach only a UniRef50 cluster, which gives a "
                   "product name but no KO. KOfam profile HMMs detect distant homologs, so DRAM2 assigns a KO passing the "
                   "per-KO score threshold to about 42 % of the genes of the same MAGs. On short contigs Bakta's KO share falls "
                   "further, from 3.7 % on MAG contigs to 1 % on 1–2 kb contigs, because truncated genes rarely meet the "
                   "coverage rule. KOfamScan is now running on all MAGs through KBDL so that every KO claim rests on KOfam.")


def s_edge(prs):
    s = blank(prs)
    background(s, PAPER)
    title(s, "An edge-tolerant gene pass recovers what Bakta cannot call",
          sub="Runs beside coding-mode Bakta on every sample's 1–2 kb contigs (reasm1k/edge_genes.py)")
    stage_cards(s, (("1", "Bakta's call", "pyrodigal 3.7.1, meta mode, closed=True", "= Bakta: 82,391 of 82,392 CDS identical"),
                    ("2", "Open call", "same pyrodigal, closed=False", "genes may run off either end"),
                    ("3", "Keep edge genes", "partial, ≥ 60 aa, not Bakta's gene (same frame) and ≤ 50 % overlap", "0 duplicate a Bakta CDS"),
                    ("4", "Annotate", "DIAMOND vs Bakta's PSC DB, id ≥ 50 %, query cover ≥ 80 %", "no subject-coverage rule: fragments"),
                    ("+32 %", "genes on the pilot", "26,590 edge genes on top of 82,392 Bakta CDS", "69 % with a UniRef hit")),
                y=BODY_TOP + 0.2, h=3.2)
    band(s, 5.0, "USE", "Edge genes are fragments: they count toward gene and function presence, keep their partial flags in model "
                       "building, and weigh less than Bakta's full-length hits. 15 min per sample at 16 threads.", h=0.95)
    footer(s, "reasm1k/edge_genes.py, edge_driver.sh, check_edge_vs_bakta.py  ·  METHODS.md §3.3")
    notes(s, "The pass reproduces Bakta's own gene caller exactly, then calls genes again allowing them to run off the "
             "contig ends, and keeps only the edge genes Bakta lacks. Annotation uses Bakta's own protein database and "
             "identity tiers (90 % for the UniRef90 annotation with KO, EC and COG; 50 to 90 % for the UniRef50 product), "
             "without Bakta's 80 % subject-coverage rule, which a fragment cannot meet. On the first pilot this added 32 % "
             "more genes, and 69 % of them got a UniRef hit.")


def s_bakta_export(prs):
    """Added 2026-12-22 (the other slides are the 2 December status)."""
    L = BX["largest"]
    fig_slide(prs, head="One slow loop took most of Bakta's time; now fixed",
              sub="Writing the GenBank file, Bakta 1.11.4 searched the full gene list once per contig. The fix sorts the genes by contig once, then looks them up.",
              fig="F_bakta_export.png", alt="Log-log plot of the GenBank export time against contigs times genes, before and after the fix",
              cards=((f"{BX['step_share_pct']} %", f"of all Bakta run time ({BX['step_job_days']:.0f} of {BX['total_job_days']:.0f} job-days) went to this one step", AMBER_TXT),
                     (f"{L['before_days']:.1f} days → {L['after_min']:.0f} min", f"for the largest one, with {L['contigs'] / 1e6:.1f} million contigs", TEAL),
                     ("Same output", f"annotation and sequence files identical, dates aside, on {BX['checked']} re-checked assemblies", TEAL)),
              foot="bakta/insdc_fix/  ·  METHODS.md §3.1  ·  fixed in Bakta 1.12.0 (oschwengers/bakta #397); backported here to 1.11.4",
              text="Data: the wetland assemblies finished by 22 December 2026. The problem. Once the genes are annotated, Bakta writes them out contig by contig. Version 1.11.4 looked through "
                   "the complete gene list again for every contig, so the time grew with contigs times genes. That is harmless "
                   f"for one genome, but the largest set here has {L['contigs']:,} contigs and {L['genes']:,} genes: over two "
                   f"trillion comparisons on one CPU thread. Across {BX['assemblies']:,} finished assemblies the step's time follows "
                   f"contigs times genes almost exactly (slope {BX['fit_slope']}, R2 {BX['fit_r2']}), and {BX['over_1_day']} assemblies spent "
                   "more than a day in it. "
                   "The fix. The genes are sorted by contig once, and each contig then takes its own genes from that index. Bakta's "
                   "authors made the same change in version 1.12.0. We applied it to 1.11.4 instead of upgrading, because 1.12 also "
                   "changes how genes at contig ends are called and all other assemblies were annotated with 1.11.4. "
                   "What it changes. Only the run time: the files are the same apart from dates and run times, so no finished "
                   "assembly has to be redone. The last 13 assemblies, all large 1–2 kb sets, were annotated with the fixed version in 4.7 to 8.9 hours each. "
                   "The teal dots are the same step repeated with the fix on five finished assemblies. The chart leaves out the "
                   "smallest assemblies (under a billion contig-gene pairs), where the step took 15 seconds at the median. A job-day is one "
                   "Bakta job running for one day.")


def s_shortcut(prs):
    a, b = SC["SRR19116067"], SC["SRR8556606"]
    fig_slide(prs, head="Assembling only the unexplained reads saves too little",
              sub="Shortcut: map reads to the KBase assembly, keep pairs with an unmapped mate, assemble those (same host, same threads as the full run)",
              fig="F_shortcut.png", alt="Bars of shortcut cost and read gain relative to the full re-assembly",
              cards=((f"{b['cpu_pct']:.0f}–{a['cpu_pct']:.0f} %", "of the full re-assembly's CPU time: small saving even at 38 % of the pairs", AMBER_TXT),
                     (f"{a['read_gain_share']:.0f}–{b['read_gain_share']:.0f} %", "of the full method's read gain: the shortcut captures the reads", TEAL),
                     ("Rejected", "1 Dec: ~10–20 % saving overall, and it would break the exact match with KBase", TEAL)),
              foot="reasm1k/shortcut_test/  ·  METHODS.md §1.3",
              text="MEGAHIT's cost is set by the distinct k-mers of low-coverage and error-carrying reads, and those stay in the "
                   "shortcut's input; the reads removed are the high-coverage ones on KBase contigs, which add few new k-mers. "
                   "So assembling 38 % of the pairs still took 65 % of the CPU. In the samples done so far a median of only "
                   "18 % of reads lie on KBase contigs, so the overall saving would be 10 to 20 %, about 3 to 5 days, at the "
                   "cost of approximate 1–2 kb contigs and two methods across samples. The full re-assembly was kept.")


def s_status(prs):
    fig_slide(prs, head="Jobs: about a tenth of the reads re-assembled",
              sub="Progress in Gbp of reads (samples run smallest first, so sample counts overstate it)",
              fig="F_progress.png", alt="Progress bars of the 1 kb re-assembly per host",
              cards=((f"{PR['samples_done']} of 781", f"samples re-assembled and mapped; {PR['gbp_done']:,} of {PR['gbp']:,} Gbp ({PR['pct']} %); finish late December", TEAL),
                     (f"{PR.get('bakta_kbase_done', 0)} of 781", "KBase assemblies through Bakta (coding mode since 29 Nov; the first 100 in full mode); 1–2 kb sets queued; finish January", TEAL),
                     (f"{PR.get('edge_done', 0)}", "samples through the edge-gene pass; it keeps pace with the re-assembly", TEAL)),
              foot="reasm1k/reasm1k_driver.sh, collect_reasm1k.sh  ·  bakta/run_bakta_assemblies.sh  ·  reasm1k/edge_driver.sh",
              text="The re-assembly runs on poplar (5 jobs), the workstation (2) and TF (1); reads come from ENA in 16 parallel "
                   "byte ranges and are deleted after each sample. It averages about 17 Gbp of reads per hour, so the 13.2 Tbp "
                   "finish around the end of December; poplar is heavily shared (load about 420 on 336 cores). Bakta runs in "
                   "coding mode because tRNA, rRNA and ncRNA searches took 82 % of its time; those come in a later pass. ENA "
                   "drops a download now and then; each sample gets a retry and a final sweep will catch the rest.")


def s_models_now(prs):
    s = blank(prs)
    background(s, PAPER)
    title(s, "No wetland community has been modelled yet",
          sub="What the two reactor projects on this workstation teach for 713 environmental communities")
    table_rows(s, ("Lesson", "From", "For the wetland set"), (
        ("16S → reference 'synthetic genomes' were often mis-anchored", "EmilyKin, codiffusion", "Build members from our MAGs; synthetic genomes only for unique unbinned contigs"),
        ("MSBuilder reads RAST role names only", "codiffusion (243 of 411 members)", "RAST-annotate members; map Bakta/DRAM2 KO/EC and TRANSYT reactions explicitly"),
        ("Uncurated templates leak energy (8 rebuilds)", "codiffusion v7 → v7h", "Curated templates (pinned) + gate every member and community"),
        ("Methane stayed 0 until F420/ferredoxin were bridged", "codiffusion", "Reuse methanogen_curation.py (gene-gated rxn42401, CH₄ exchange)"),
        ("Members < 0.1 % wreck the LP; > 1,000 members too big", "codiffusion", "Members ≥ 0.1 % of MAG reads, ≤ ~200 per sample"),
        ("Abundance-fixed growth is not validation", "both", "Report FVA intervals; validate on functions and genes"),
        ("Media came from measured reactor recipes", "both", "No chemistry here: habitat scenarios, reported as intervals"),
    ), y=BODY_TOP + 0.05, widths=(4.4, 2.5, W - 2 * M - 6.9), row_h=0.68, size=12.5)
    footer(s, "community/PROPOSAL.md  ·  codiffusion_bioreactor/, EmilyKin/community_modeling/ (README, FINAL_RESULTS.md, memory notes)")
    notes(s, "Nothing on the modelling side exists yet for the wetland set beyond the prGEM step planned for unbinned "
             "contigs. The codiffusion_bioreactor and EmilyKin projects built per-day community models of two reactors with "
             "ModelSEEDpy and MSCommunity, and between them took more than twenty rounds of curation. Their main costs were "
             "mis-anchored synthetic genomes, annotation text MSBuilder cannot read, energy leaks in the templates, the "
             "methanogen electron-carrier gap, rare members wrecking the LP, and validation that was really an input. The "
             "wetland proposal avoids each.")


def s_models_plan(prs):
    s = blank(prs)
    background(s, PAPER)
    title(s, "Proposal: per-sample communities from the MAGs", sub="Five steps, reusing the codiffusion and EmilyKin code; full design in community/PROPOSAL.md")
    stage_cards(s, (("Members", "MAG species", "1,206 representatives first; up to 4,240 quality clusters", "abundance = reads on the MAG in that sample"),
                    ("Models", "one per species", "RAST + KO/EC + TRANSYT; curated templates; ATP-safe gapfill", "methanogen curation; energy gates"),
                    ("Community", "one per sample", "members ≥ 0.1 % of MAG reads; MSCommunity", "cycles removed; flux caps ∝ abundance"),
                    ("Scenarios", "habitat media", "oxic · denitrifying · Fe/humic · sulfate · methanogenic", "element closure + Gibbs budget"),
                    ("Validate", "against genes", "CH₄ pathway split vs mcrA / mtaB / cdhA reads", "FVA intervals, acceptance suite")),
                y=BODY_TOP + 0.2, h=3.2, num_size=22)
    band(s, 5.0, "PHASES", "0 media + BioSample attributes · 1 member models for the 1,206 (can start now) · 2 the 4 pilot samples, "
                           "acceptance gate · 3 all 713 samples after re-assembly (January) · 4 unbinned-contig prGEMs join.", h=0.95)
    footer(s, "community/PROPOSAL.md  ·  reuse: MSCommunity commhelper/commcycles, codiffusion sim_constraints.py, methanogen_curation.py, EmilyKin energetics10.py")
    notes(s, "Members are MAG species with per-sample abundance from the 1 kb read mapping; unbinned contigs follow the "
             "same-sample rule and join later as synthetic genomes. Member models are built once per species from RAST "
             "annotation (what MSBuilder reads), with KO/EC and TRANSYT transport reactions as extra evidence, on the "
             "curated templates, with ATP-safe gapfilling, the methanogen curation and energy gates. Without measured "
             "chemistry, each community runs under a fixed set of habitat scenarios and fluxes are reported as intervals. "
             "Validation compares the modelled methane pathway split with each sample's gene abundance, and checks roles "
             "against known physiology. Decisions needed: the member set, the annotation route, the scenario bounds, and "
             "whether to try the GPU batch solver before scaling.")


def s_open(prs):
    s = blank(prs)
    background(s, PAPER)
    title(s, "Open items", sub="Decisions and dependencies")
    table_rows(s, ("Item", "Owner", "Status"), (
        ("Community model set, annotation route, habitat scenarios", "Andrew", "proposal ready (community/PROPOSAL.md)"),
        ("Bakta edge-case fix: rebuild 49 MAGs; TRANSYT for 4 representatives", "Chris (KBDL)", "waiting"),
        ("KBDL caps, AF in KBDLSKANI, C1–C5 landing", "Chris (KBDL)", "waiting"),
        ("Iceberg landing of the MAG catalogue", "Andrew + Chris", "after the KBDL fixes"),
        ("Non-coding pass (tRNA, rRNA, ncRNA) on the assemblies", "Andrew", "after coding-mode Bakta (January)"),
        ("Unbinned-contig pipeline (species match → same-sample merge or prGEM)", "Andrew", "after re-assembly + Bakta"),
        ("ENA download retries (32 failed attempts so far)", "automatic", "second pass + final sweep"),
    ), y=BODY_TOP + 0.05, widths=(6.2, 2.4, W - 2 * M - 8.6), row_h=0.68, size=13)
    footer(s, "kbdl_build/NOTE_TO_CHRIS_DRAFT.md  ·  unbinned/DESIGN.md  ·  METHODS.md")
    notes(s, "The MAG catalogue is done except for 49 MAGs blocked by a Bakta edge case in KBDL, which Chris is fixing; the "
             "Iceberg landing follows those fixes. The assembly route runs into January. The community models need four "
             "decisions before phase 1 starts.")


def s_summary(prs):
    s = blank(prs)
    background(s, DEEP)
    title(s, "Where the project stands", dark=True)
    rows = ((f"{CE['mags']:,} MAGs", f"from 713 of 781 metagenomes, {CE['species_clusters']:,} species; 1,206 representatives annotated (DRAM2, Bakta, TRANSYT)", MINT),
            ("50.6 + 9.1 %", "of MAGs in a known species (GTDB R232 + other studies' MAGs); wetland MAGs the least known", MINT),
            (f"+{FL['gain_median']:.0f} points", "of reads from a 1 kb contig floor, with the KBase assemblies and MAGs reproduced exactly", MINT),
            ("Next", "finish re-assembly and annotation (Dec–Jan); start member models for the community proposal", AMBER))
    for i, (v, lab, col) in enumerate(rows):
        y = BODY_TOP + 0.1 + i * 1.22
        rect(s, M, y, W - 2 * M, 1.0, CARD_DARK)
        tf = textbox(s, M + 0.3, y + 0.08, 3.3, 0.85, anchor=MSO_ANCHOR.MIDDLE)
        para(tf, v, size=30, bold=True, color=col, font=HEAD, first=True, space_after=0)
        tf = textbox(s, M + 3.8, y + 0.08, W - 2 * M - 4.1, 0.85, anchor=MSO_ANCHOR.MIDDLE)
        para(tf, lab, size=19, color=WHITE, first=True, space_after=0)
    footer(s, "github.com/ModelSEED/MicrobiomeNotebooks (wetland/)  ·  charts and numbers: presentation/brief_2026-12/make_brief_figures.py", dark=True)
    notes(s, "The MAG catalogue is complete and annotated. The decision to process every sample with a 1 kb floor adds "
             "about a tenth of each sample's reads without disturbing the MAGs. The re-assembly and whole-assembly "
             "annotation finish over December and January, and the community-model proposal can start with member models "
             "now.")


def main():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(W), Inches(H)
    for fn in (s_cover, s_system, s_pipeline, s_scope, s_quality, s_identity, s_novel_families, s_unidentified, s_species_level, s_annotation, s_reads, s_floor, s_assign,
               s_genes, s_bakta_method, s_ko, s_edge, s_bakta_export, s_shortcut, s_status, s_models_now, s_models_plan, s_open, s_summary):
        fn(prs)
    prs.core_properties.title = "Wetland metagenomes: status, 2 December 2026"
    prs.core_properties.author = "Andrew Freiburger"
    prs.save(OUT)
    print(f"{len(prs.slides._sldIdLst)} slides -> {OUT}")


if __name__ == "__main__":
    main()
