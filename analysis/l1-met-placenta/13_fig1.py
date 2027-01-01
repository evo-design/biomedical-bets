#!/usr/bin/env python3
"""Figure 1 for l1-met-placenta. Reads results/ tables and numbers.json; writes figures/fig1.{pdf,png} and the site PNG.

A  Schematic of the MET 5' region: canonical exon 2 -> exon 3 splicing (host H23) and the L1-MET transcript (J1, J2)
   started inside the antisense L1PA2 in intron 2; exon 2 of L1-MET carries the antisense target region of
   US 12,454,692 B2. Species row: whether the L1PA2 exists at the orthologous site, and the macaque splice donor of
   the target exon.
B  Well-covered prevalence of J1 (>= 2 reads) in TCGA tumor types, TCGA adjacent normal tissue, GTEx and normal
   placental tissue, by run and with one count per placenta (Wilson 95% intervals).
C  Pooled share J1 / (J1 + H23) in tumors, placental groups, maternal tissue and adult tissue.
D  Positive controls (placental retroelement-driven junctions) and EGFRvIII: prevalence in deep placental tissue runs
   versus the highest GTEx tissue.
E  Placental prevalence of random matched junctions (TCGA sample count 0.25-4 x J1's, rare in GTEx) and of J1."""
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle, FancyArrowPatch, Polygon

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403
from common import wilson  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = str(HERE / "figures" / "fig1")
SITE = REPO / "site" / "assets" / "figures" / "l1-met-placenta" / "fig1.png"
NUM = json.load(open(HERE / "numbers.json"))
P = NUM["power (05_power.py)"]
CN = NUM["cells_noise (06_cells_noise.py)"]
CT = NUM["controls (07_controls.py)"]
NL = NUM["null (08_null_scan.py)"]
SP = NUM["species (10_species.py)"]
SR = NUM["sra_review (11_sra_review.py)"]

C_TUM, C_PLA, C_MAT, C_ADULT, C_LINE = PAL["blue"], PAL["magenta"], PAL["sage"], PAL["mid"], PAL["lavender"]

fig = new_figure(height_mm=107)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 4, 62, 78, 40)
axA.set_xlim(0, 100)
axA.set_ylim(-8, 100)
axA.axis("off")
y0 = 52            # gene line
eh = 9             # exon height


def exon(x0, x1, color=INK, face=None, y=y0):
    axA.add_patch(Rectangle((x0, y - eh / 2), x1 - x0, eh, facecolor=face or color, edgecolor=color, lw=0.6,
                            zorder=3))


def arc(x0, x1, up=True, color=INK, h=13, ls="-"):
    ys = y0 + eh / 2 if up else y0 - eh / 2
    yt = ys + (h if up else -h)
    xm = (x0 + x1) / 2
    axA.plot([x0, xm, x1], [ys, yt, ys], color=color, lw=0.7, ls=ls, zorder=2, solid_joinstyle="miter")


axA.plot([2, 98], [y0, y0], color=INK, lw=0.6, zorder=1)
# L1PA2 on the minus strand (5' end on the right), drawn as a block arrow
l1a, l1b = 36, 64
axA.add_patch(Polygon([[l1b, y0 - 4.5], [l1a + 4, y0 - 4.5], [l1a, y0], [l1a + 4, y0 + 4.5], [l1b, y0 + 4.5]],
                      closed=True, facecolor=PAL["wheat"], edgecolor="none", zorder=2))
axA.text(l1a + 11.5, y0, "L1PA2 (minus strand)", ha="center", va="center", fontsize=6, zorder=4)
exon(3, 9)                              # MET exon 1
exon(16, 23)                            # MET exon 2
exon(60, 63, color=C_PLA)               # L1-MET exon 1 (inside the L1 5' region)
exon(72, 76, color=C_PLA)               # L1-MET exon 2 (ASO target)
exon(88, 95)                            # MET exon 3
for x, lab in [(6, "1"), (19.5, "2"), (91.5, "3")]:
    axA.text(x, y0 - eh / 2 - 1.5, lab, ha="center", va="top", fontsize=6)
axA.text(12, y0 - eh / 2 - 7.5, f"{gene('MET')} exons", ha="center", va="top", fontsize=6)
arc(23, 88, up=False, color=INK, h=17)
axA.text(55.5, y0 - 26, "canonical (exon 2 to 3; depth reference)", ha="center", va="top", fontsize=6)
arc(23, 72, up=False, color=PAL["ink2"], h=8, ls=(0, (2, 1.5)))   # low-level cassette splicing of the same exon
arc(63, 72, up=True, color=C_PLA, h=11)
arc(76, 88, up=True, color=C_PLA, h=11)
axA.text(67.5, y0 + eh / 2 + 12, "J1", ha="center", va="bottom", fontsize=6)
axA.text(82, y0 + eh / 2 + 12, "J2", ha="center", va="bottom", fontsize=6)
axA.annotate("", xy=(60, y0 + eh / 2 + 1), xytext=(60, y0 + eh / 2 + 9),
             arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6, mutation_scale=5))
axA.text(58.5, y0 + eh / 2 + 9, "L1 antisense promoter", ha="right", va="center", fontsize=6)
axA.text(74, y0 + eh / 2 + 26, "L1-MET exon 2 = gapmer target\n(US 12,454,692 B2, SEQ ID NO:1)", ha="center",
         va="bottom", fontsize=6, linespacing=1.1)
axA.plot([74, 74], [y0 + eh / 2 + 1, y0 + eh / 2 + 25], color=PAL["ink2"], lw=0.4, ls=":")
# species row
sp = [("human", "present"), ("chimpanzee", SP["panTro6"]), ("gorilla", SP["gorGor6"]),
      ("rhesus macaque", SP["rheMac10"]), ("cynomolgus macaque", SP["macFas5"]), ("mouse", SP["mm39"]),
      ("rat", SP["rn7"])]
axA.text(2, 15, "L1PA2 at the orthologous site", ha="left", va="center", fontsize=6)
for yy, state, lab in [(15, "present", "present"), (7, "absent", "absent")]:
    names = [n for n, st in sp if st == state]
    axA.scatter([44], [yy], s=9, marker="o", facecolor=INK if state == "present" else "white", edgecolor=INK,
                lw=0.5, zorder=3)
    axA.text(46, yy, f"{lab}: " + ", ".join(names), ha="left", va="center", fontsize=6)
dn = SP["rheMac10_donor_dinuc"]
if dn != "GT" and SP["macFas5_donor_dinuc"] == dn:
    axA.text(46, -2.5, f"macaques keep the target exon, but its GT splice\ndonor is {dn}; mouse and rat lack the region",
             ha="left", va="center", fontsize=5.5,
             linespacing=1.1)
panel_letter(fig, axA, "A", dx_mm=-3, dy_mm=-1)

# ------------------------------------------------------------------ B: matched-power prevalence
tt = pd.read_csv(RES / "tcga_by_type.tsv", sep="\t")
st = pd.read_csv(RES / "placenta_strata.tsv", sep="\t")
rows = []
for proj in ["ESCA", "LUSC", "HNSC", "STAD", "LUAD", "PAAD", "COAD"]:
    r = tt[tt.project == proj].iloc[0]
    rows.append((f"TCGA {proj}", int(r.pos_wp), int(r.n_wp), C_TUM))
rows.append(("TCGA, all tumors", P["tumour_pos_wp"], P["tumour_n_wp"], C_TUM))
rows.append(("TCGA adjacent normal", P["tcga_normal_pos_wp"], P["tcga_normal_n_wp"], C_ADULT))
rows.append(("GTEx, all samples", P["gtex_pos_wp"], P["gtex_n_wp"], C_ADULT))
DN = NUM["donors (14_donors.py)"]
rows.append(("Placental tissue, all runs", P["plac_tissue_pos_wp"], P["plac_tissue_n_wp"], C_PLA))
rows.append(("Placentas (one per donor)", DN["donor_all"]["pos"], DN["donor_all"]["n"], C_PLA))
rows.append(("First trimester, villi or whole", DN["runs_first_villi_whole"]["pos"], DN["runs_first_villi_whole"]["n"],
             C_PLA))
for stratum, level, lab in [("trimester", "term", "Term placenta"), ("compartment", "villi", "Chorionic villi"),
                            ("compartment", "decidua", "Decidua")]:
    r = st[(st.stratum == stratum) & (st.level == level)].iloc[0]
    rows.append((lab, int(r.pos_wp), int(r.n_wp), C_MAT if level == "decidua" else C_PLA))
axB = mm_axes(fig, 117, 62, 42, 41)
style_axes(axB)
ys = np.arange(len(rows))[::-1].astype(float)
ys[len(rows) - 8:] -= 0.0
for y, (lab, k, n, col) in zip(ys, rows):
    p, lo, hi = k / n, *wilson(k, n)
    axB.plot([100 * lo, 100 * hi], [y, y], color=col, lw=1.0, solid_capstyle="butt", zorder=2)
    axB.scatter([100 * p], [y], s=12, color=col, edgecolor=INK, lw=0.3, zorder=3)
    axB.text(101, y, f"{k}/{n}", ha="left", va="center", fontsize=5.5)
axB.set_yticks(ys)
axB.set_yticklabels([r[0] for r in rows])
axB.set_xlim(0, 100)
axB.set_ylim(-0.7, len(rows) - 0.3)
axB.set_xlabel("Well-covered samples with L1-MET (%)")
axB.tick_params(axis="y", length=0)
panel_letter(fig, axB, "B", dx_mm=-33, dy_mm=-1)

# ------------------------------------------------------------------ C: pooled share
pool = [
    ("TCGA LUSC", CN["pool_tcga_LUSC"]["share"], C_TUM),
    ("TCGA HNSC", CN["pool_tcga_HNSC"]["share"], C_TUM),
    ("TCGA ESCA", CN["pool_tcga_ESCA"]["share"], C_TUM),
    ("TCGA, all tumors", CN["pool_tcga_tumour_all"]["share"], C_TUM),
    ("Chorionic villi", CN["pool_villi_tissue"]["share"], C_PLA),
    ("TSC or hESC trophoblast", CN["pool_tsc_hesc_trophoblast"]["share"], C_PLA),
    ("Primary trophoblast, cultured", CN["pool_primary_trophoblast"]["share"], C_PLA),
    ("Choriocarcinoma lines", CN["pool_choriocarcinoma"]["share"], C_LINE),
    ("HTR-8/SVneo", CN["pool_immortalised_trophoblast"]["share"], C_LINE),
    ("Decidua", CN["pool_decidua_tissue"]["share"], C_MAT),
    ("Endometrial stroma", CN["pool_maternal_endometrial_stroma"]["share"], C_MAT),
    ("Adult epithelium, SRA (max)", SR["normal_adult"]["max_pooled_share_all"], C_ADULT),
    ("GTEx, all samples", CN["pool_gtex_all"]["share"], C_ADULT),
]
axC = mm_axes(fig, 37, 10, 30, 41)
style_axes(axC)
yc = np.arange(len(pool))[::-1]
axC.barh(yc, [100 * v for _, v, _ in pool], height=0.62, color=[c for *_, c in pool], edgecolor="none")
for y, (_, v, _) in zip(yc, pool):
    if v < 0.002:
        axC.text(100 * v + 0.3, y, f"{100 * v:.2f}".rstrip("0").rstrip(".") if v else "0", ha="left",
                 va="center", fontsize=5.5)
axC.set_yticks(yc)
axC.set_yticklabels([p[0] for p in pool])
axC.tick_params(axis="y", length=0)
axC.set_xlim(0, 13)
axC.set_ylim(-0.6, len(pool) - 0.4)
axC.set_xlabel("Pooled L1-MET share of\nexon 2 to 3 reads (%)", linespacing=1.1)
panel_letter(fig, axC, "C", dx_mm=-34, dy_mm=-1)

# ------------------------------------------------------------------ D: positive and negative controls
ctl = [("ERVW-1", None), ("ERVFRD-1", None), ("ERVV-2", None), ("ERVH48-1", None), ("CYP19A1 I.1", "CYP19A1"),
       ("EDNRB HERV-E", "EDNRB"), ("MID1 LTR2B", "MID1"), ("IL2RB THE1D", "IL2RB"), ("L1-MET (J1)", "L1-MET"),
       ("EGFRvIII", "EGFRvIII")]
axD = mm_axes(fig, 92, 10, 26, 41)
style_axes(axD)
yd = np.arange(len(ctl))[::-1]
labels = []
for y, (key, _) in zip(yd, ctl):
    c = CT[key]
    pl, gx = c["placenta_prev_pct"], c["gtex_top_tissue_prev_pct"]
    axD.plot([gx, pl], [y, y], color=PAL["mid2"], lw=0.8, zorder=1)
    axD.scatter([gx], [y], s=11, facecolor="white", edgecolor=INK, lw=0.5, zorder=3)
    axD.scatter([pl], [y], s=11, facecolor=C_PLA, edgecolor=INK, lw=0.3, zorder=3)
    if key in ("L1-MET (J1)", "EGFRvIII"):
        labels.append(key.replace(" (J1)", ""))
    elif " " in key:
        g, rest = key.split(" ", 1)
        labels.append(f"{gene(g)} {rest}")
    else:
        labels.append(key)          # hyphenated symbol: whole tick label set in italics below
axD.set_yticks(yd)
axD.set_yticklabels(labels)
for t, (key, _) in zip(axD.get_yticklabels(), ctl):
    if key.startswith("ERV"):
        t.set_fontstyle("italic")
axD.tick_params(axis="y", length=0)
axD.set_xlim(-3, 100)
axD.set_ylim(-0.6, len(ctl) - 0.4)
axD.set_xlabel("Deep runs with junction (%)")
axD.scatter([], [], s=11, facecolor=C_PLA, edgecolor=INK, lw=0.3, label="placenta")
axD.scatter([], [], s=11, facecolor="white", edgecolor=INK, lw=0.5, label="top GTEx tissue")
axD.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.13), ncol=2, fontsize=5.5, columnspacing=0.6,
           handletextpad=0.1)
panel_letter(fig, axD, "D", dx_mm=-24, dy_mm=-1)

# ------------------------------------------------------------------ E: matched-junction null
nm = pd.read_csv(RES / "null_matched_junctions.tsv", sep="\t")
un = nm[nm.annotated == 0]
axE = mm_axes(fig, 130, 10, 38, 37)
style_axes(axE)
bins = np.arange(0, 102, 2.0)
vals = 100 * un.plac_prev.values
cnt, _ = np.histogram(np.clip(vals, 0, 100), bins=bins)
axE.bar(bins[:-1], np.where(cnt > 0, cnt, np.nan), width=2.0, align="edge", color=PAL["mid"], edgecolor="none",
        bottom=0)
axE.set_yscale("log")
j1 = NL["J1_plac_prev_pct"]
axE.axvline(j1, color=C_PLA, lw=1.0)
axE.text(j1 + 1.5, axE.get_ylim()[1] if False else cnt.max() * 0.9, "L1-MET", ha="left", va="top", fontsize=6)
axE.set_xlim(0, max(40.0, 10 * np.ceil(vals.max() / 10)))   # show every junction, including the most frequent
axE.set_xlabel("Placental tissue runs with junction (%)")
axE.set_ylabel("Matched tumor junctions")
panel_letter(fig, axE, "E", dx_mm=-9, dy_mm=-1)

audit_text(fig)
save(fig, OUT)
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(OUT + ".png", SITE)
print("wrote", OUT + ".png", "and", SITE)
