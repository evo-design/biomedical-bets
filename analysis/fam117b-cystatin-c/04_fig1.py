#!/usr/bin/env python3
"""Figure 1: the FAM117B-lowering allele raises plasma cystatin C without the filtration markers, and the regional
cystatin C signal follows the FAM117B eQTL.

Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site folder.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, FIG, RES, SITE  # noqa: E402

N = json.loads((AN / "numbers.json").read_text())
UP, DOWN, HI, GREY = PAL["peach"], PAL["blue"], PAL["violet"], PAL["mid"]

pu = pd.read_csv(RES / "panukb_lead.tsv", sep="\t")
ol = pd.read_csv(RES / "olink_lead.tsv", sep="\t")
pts = pd.read_csv(RES / "eqtl_points.tsv", sep="\t")

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: kidney markers
ax = mm_axes(fig, 50, 62, 40, 44)
style_axes(ax)
rows = [
    ("UK Biobank clinical assays", "Cystatin C", float(pu.loc[pu.trait == "Cystatin C", "z"].iloc[0]), True),
    (None, "Creatinine", float(pu.loc[pu.trait == "Creatinine", "z"].iloc[0]), False),
    (None, "Urea", float(pu.loc[pu.trait == "Urea", "z"].iloc[0]), False),
    ("UK Biobank Olink", "Cystatin C", float(ol.loc[ol.protein == "CST3", "z"].iloc[0]), True),
    (None, "β2-microglobulin", float(ol.loc[ol.protein == "B2M", "z"].iloc[0]), False),
    (None, "Prostaglandin D synthase", float(ol.loc[ol.protein == "PTGDS", "z"].iloc[0]), False),
    (None, "α1-microglobulin", float(ol.loc[ol.protein == "AMBP", "z"].iloc[0]), False),
    ("FinnGen", "Chronic kidney disease", N["fg_ckd_z"], False),
]
y, ys = 0.0, []
for i, (grp, lab, z, hi) in enumerate(rows):
    if grp is not None and i > 0:
        y -= 0.9
    if grp is not None:
        ax.text(-6.3, y + 0.75, grp, ha="right", va="center", fontsize=5.5, style="italic")
    ax.plot([0, z], [y, y], color=HI if hi else GREY, lw=1.0, solid_capstyle="butt")
    ax.plot(z, y, "o", ms=3.2, mfc=HI if hi else "white", mec=HI if hi else PAL["ink2"], mew=0.6, zorder=3)
    ax.text(-6.3, y, lab, ha="right", va="center", fontsize=5.5)
    ys.append(y)
    y -= 1.0
ax.axvspan(-1.96, 1.96, color=PAL["faint"], zorder=0, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xlim(-6, 22)
ax.set_ylim(y + 0.4, 1.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0, 5, 10, 15, 20])
ax.set_xlabel("Association z-score")
panel_letter(fig, ax, "A", dx_mm=-48)

# ------------------------------------------------------------------ B: lysosomal proteins on Olink
ax = mm_axes(fig, 112, 62, 56, 44)
style_axes(ax)
lys = ol[ol.panel == "lysosomal"].sort_values("z").reset_index(drop=True)
thr = N["olink_lys_z_threshold"]
ax.axhspan(-thr, thr, color=PAL["faint"], zorder=0, lw=0)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
x = np.arange(len(lys))
cols = [UP if z > thr else (DOWN if z < -thr else PAL["mid2"]) for z in lys.z]
ax.bar(x, lys.z, width=0.7, color=cols, lw=0, zorder=2)
for i, r in lys.iterrows():
    if abs(r.z) > thr:
        ax.text(i, r.z + (0.25 if r.z > 0 else -0.25), r.protein, ha="center", va="bottom" if r.z > 0 else "top",
                fontsize=5, rotation=90)
cz = N["olink_CST3_z"]
ax.plot(len(lys) + 1.2, cz, "o", ms=3.4, mfc=HI, mec=HI, zorder=3)
ax.text(len(lys) + 1.2, cz + 0.45, "CST3", ha="center", va="bottom", fontsize=5, rotation=90)
ax.set_xlim(-1, len(lys) + 2.4)
ax.set_xticks([])
ax.set_ylim(-7.2, 8.6)
ax.set_xlabel(f"{len(lys)} lysosomal proteins, ranked; cystatin C at right")
ax.set_ylabel("Olink z-score")
panel_letter(fig, ax, "B", dx_mm=-10)

# ------------------------------------------------------------------ C-E: regional profiles
w = pts.pivot_table(index="pos", columns="gene", values=["eqtl_z", "cys_z"]).dropna()
yv = w["cys_z"].iloc[:, 0]
specs = [("FAM117B", "C", N["eqtl_common_FAM117B_r2"]), ("ICA1L", "D", N["eqtl_common_ICA1L_r2"]),
         ("BMPR2", "E", N["eqtl_common_BMPR2_r2"])]
for k, (g, letter, r2) in enumerate(specs):
    ax = mm_axes(fig, 16 + k * 54, 11, 38, 36)
    style_axes(ax)
    xv = w["eqtl_z"][g]
    ax.scatter(xv, yv, s=2.0, color=PAL["violet_mid"] if g == "FAM117B" else PAL["mid"], lw=0, zorder=2)
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=1)
    ax.axvline(0, color=PAL["light"], lw=0.5, zorder=1)
    ax.set_xlabel(f"{gene(g)} eQTL z-score (whole blood)")
    if k == 0:
        ax.set_ylabel("Cystatin C z-score")
    ax.set_ylim(-16, 22)
    ax.text(0.97, 0.95, f"R² = {r2:.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=6)
    panel_letter(fig, ax, letter, dx_mm=-12 if k == 0 else -8)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("04_fig1: done")
