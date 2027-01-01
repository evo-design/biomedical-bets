#!/usr/bin/env python3
"""Figure 2 for d16her2-heart: post-mortem versus living heart against HER2-positive tumours.

Reads results/gtex_death_type.tsv, results/group_shares.tsv and results/share_ratios.tsv (03_shares.py); writes
figures/fig2.{pdf,png} and the site PNG.
"""
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "d16her2-heart" / "fig2.png"
C_T = PAL["blue"]
TISSUES = [("Heart - Atrial Appendage", "GTEx atrial appendage", PAL["magenta"], "o", -0.12),
           ("Heart - Left Ventricle", "GTEx left ventricle", PAL["mauve"], "s", 0.0),
           ("Artery - Aorta", "GTEx aorta", PAL["ink2"], "^", 0.12)]

grp = pd.read_csv(RES / "group_shares.tsv", sep="\t").set_index("group")
hp = grp.loc["TCGA-BRCA tumour, HER2-positive"]
D = pd.read_csv(RES / "gtex_death_type.tsv", sep="\t")
R = pd.read_csv(RES / "share_ratios.tsv", sep="\t").set_index("heart")
fig = new_figure(height_mm=104)


def her2_band(ax, vertical=False):
    f = ax.axvspan if vertical else ax.axhspan
    f(100 * hp.ci_lo, 100 * hp.ci_hi, color=PAL["blue_light"], alpha=0.5, lw=0, zorder=0)


def gtex_panel(ax, kind, cats, ticklabels, xlabel):
    her2_band(ax)
    for t, lab, col, mk, dx in TISSUES:
        d = D[(D.tissue == t) & (D.kind == kind)].set_index("category").loc[cats]
        x = [i + dx for i in range(len(cats))]
        ax.plot(x, 100 * d.median_share, color=col, lw=0.6, zorder=2)
        for xi, (_, r) in zip(x, d.iterrows()):
            ax.plot([xi, xi], [100 * r.ci_lo, 100 * r.ci_hi], color=col, lw=0.8, zorder=2)
        ax.scatter(x, 100 * d.median_share, s=14, color=col, marker=mk, edgecolor="none", zorder=3, label=lab)
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels(ticklabels)
    ax.set_xlim(-0.5, len(cats) - 0.5)
    ax.set_ylim(0, 10)
    ax.set_ylabel("d16HER2 share of " + gene("ERBB2") + " RNA (%)")
    ax.set_xlabel(xlabel)
    style_axes(ax)


# ------------------------------------------------------------------ A: GTEx share by Hardy death type
axA = mm_axes(fig, 14, 62, 50, 34)
gtex_panel(axA, "death type", ["Ventilator (Hardy 0)", "Fast death (Hardy 1-2)", "Slow death (Hardy 3-4)"],
           ["Ventilator\n(Hardy 0)", "Fast death\n(Hardy 1–2)", "Slow death\n(Hardy 3–4)"], "Donor death type (GTEx)")

# ------------------------------------------------------------------ B: GTEx share by ischemic-time quartile
axB = mm_axes(fig, 80, 62, 40, 34)
gtex_panel(axB, "ischaemic time", ["Q1", "Q2", "Q3", "Q4"], ["1st", "2nd", "3rd", "4th"],
           "Ischemic-time quartile (GTEx)")
hand = [Line2D([], [], marker=mk, ls="", color=col, ms=3, label=lab) for _, lab, col, mk, _ in TISSUES]
hand.append(Line2D([], [], marker="s", ls="", color=PAL["blue_light"], ms=5, label="HER2-positive tumors (95% CI)"))
axB.legend(handles=hand, loc="upper left", bbox_to_anchor=(1.03, 1.0), fontsize=6)

# ------------------------------------------------------------------ C: heart sources against HER2-positive tumours
axC = mm_axes(fig, 50, 10, 34, 40)
rowsC = [("GTEx atrial appendage", "Heart - Atrial Appendage", "post"),
         ("GTEx left ventricle", "Heart - Left Ventricle", "post"),
         ("GTEx aorta", "Artery - Aorta", "post"),
         ("Living atrial appendage, SRP188219", "Living atrial appendage SRP188219", "live"),
         ("Living atrial appendage, SRP220466", "Living atrial appendage SRP220466", "live"),
         ("Donor atria, SRP136481", "Donor atria, non-failing SRP136481", "live"),
         ("Non-failing left ventricle", "Non-failing left ventricle", "live"),
         ("Diseased left ventricle", "Diseased left ventricle", "live"),
         ("HER2-positive tumors", "TCGA-BRCA tumour, HER2-positive", "tum")]
her2_band(axC, vertical=True)
for i, (lab, key, kind) in enumerate(rowsC):
    r = grp.loc[key]
    yy = len(rowsC) - 1 - i
    col = C_T if kind == "tum" else PAL["magenta"]
    axC.plot([100 * r.ci_lo, 100 * r.ci_hi], [yy, yy], color=col, lw=0.8, zorder=2)
    axC.scatter([100 * r.median_share], [yy], s=14, zorder=3, linewidths=0.8,
                facecolor="white" if kind == "post" else col, edgecolor=col)
axC.set_yticks(range(len(rowsC)))
axC.set_yticklabels([r[0] for r in rowsC][::-1])
axC.set_ylim(-0.6, len(rowsC) - 0.4)
axC.set_xlim(0, 12)
axC.set_xticks(range(0, 13, 2))
axC.set_xlabel("d16HER2 share of " + gene("ERBB2") + " RNA (%)")
style_axes(axC)

# ------------------------------------------------------------------ D: expression-free margin ratio per heart source
axD = mm_axes(fig, 132, 10, 34, 40)
rowsD = [("GTEx atrial appendage", "GTEx atrial appendage", "post"),
         ("GTEx atrial appendage, ventilator", "GTEx atrial appendage, ventilator donors", "post"),
         ("GTEx left ventricle", "GTEx left ventricle", "post"),
         ("Living atrial appendage", "Living atrial appendage", "live"),
         ("Donor atria", "Donor atria, non-failing", "live"),
         ("Non-failing left ventricle", "Non-failing left ventricle", "live"),
         ("Diseased left ventricle", "Diseased left ventricle", "live")]
axD.axvline(1.0, color=PAL["mid"], lw=0.6, zorder=1)
axD.axvline(1.25, color=PAL["ink2"], lw=0.6, ls="--", zorder=1)
for i, (lab, key, kind) in enumerate(rowsD):
    r = R.loc[key]
    yy = len(rowsD) - 1 - i
    axD.plot([r.ci_lo, r.ci_hi], [yy, yy], color=PAL["magenta"], lw=0.8, zorder=2)
    axD.scatter([r.ratio], [yy], s=14, zorder=3, linewidths=0.8, edgecolor=PAL["magenta"],
                facecolor="white" if kind == "post" else PAL["magenta"])
axD.set_yticks(range(len(rowsD)))
axD.set_yticklabels([r[0] for r in rowsD][::-1])
axD.set_ylim(-0.6, len(rowsD) - 0.4)
axD.set_xlim(0.25, 1.55)
axD.set_xticks([0.5, 0.75, 1.0, 1.25, 1.5])
axD.set_xticklabels(["0.5", "0.75", "1", "1.25", "1.5"])
axD.set_xlabel("d16HER2 margin / total HER2 margin")
style_axes(axD)

for ax, L, dx in [(axA, "A", -12), (axB, "B", -12), (axC, "C", -48), (axD, "D", -46)]:
    panel_letter(fig, ax, L, dx_mm=dx, dy_mm=1.5)
audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, SITE)
