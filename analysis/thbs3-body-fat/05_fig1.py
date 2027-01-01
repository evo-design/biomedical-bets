#!/usr/bin/env python3
"""Figure 1 for thbs3-body-fat: THBS3 loss-of-function carriers have lower bioimpedance body fat at a given BMI.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy.stats import t as t_dist

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, gene, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "thbs3-body-fat" / "fig1.png"

C_F, C_M = PAL["magenta"], PAL["blue"]
tab = pd.read_csv(RES / "burden_traits.tsv", sep="\t")
var = pd.read_csv(RES / "variants.tsv", sep="\t")
sg = pd.read_csv(RES / "stature_genes.tsv", sep="\t")

fig = new_figure(height_mm=118)

# ------------------------------------------------------------------ A: how bioimpedance estimates body fat
axA = mm_axes(fig, 3, 64, 60, 48)
axA.set_xlim(0, 100)
axA.set_ylim(0, 100)
axA.axis("off")
boxes = [(84, "Impedance of arms, legs and trunk\n(only arms reported in carriers)"),
         (52, "Fat-free mass estimated from\nheight² / impedance"),
         (20, "Body-fat % = 100 × (1 − fat-free\nmass / weight)")]
for y, txt in boxes:
    axA.add_patch(FancyBboxPatch((3, y - 10), 66, 20, boxstyle="round,pad=0,rounding_size=3",
                                 facecolor=PAL["faint"], edgecolor=PAL["mid"], lw=0.5))
    axA.text(36, y, txt, ha="center", va="center", fontsize=6.2, linespacing=1.25)
for y0, y1 in ((74, 62), (42, 30)):
    axA.add_patch(FancyArrowPatch((36, y0), (36, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=INK))
# direction in carriers
axA.text(87, 99, "Carriers", ha="center", va="center", fontsize=6.2)
for y, d in ((84, -1), (52, 1), (20, -1)):
    axA.add_patch(FancyArrowPatch((87, y - 7 * d), (87, y + 7 * d), arrowstyle="-|>", mutation_scale=7, lw=1.1,
                                  color=C_F))
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=-2)

# ------------------------------------------------------------------ B: burden z by trait and sex
ORDER = [("BFPadjBMI", "Body-fat %, BMI-adjusted", True), ("body_fat_percent", "Body-fat %", True),
         ("FFMIadjBMI", "Fat-free mass index, BMI-adjusted", True),
         ("WBFFMadjBMI", "Fat-free mass, BMI-adjusted", True), ("WCadjBMI", "Waist, BMI-adjusted", False),
         ("HCadjBMI", "Hip, BMI-adjusted", False), ("BMI", "BMI", False), ("height", "Height", False),
         ("HGSadjHtWt", "Grip, height- and weight-adjusted", False)]
axB = mm_axes(fig, 113, 66, 56, 46)
style_axes(axB)
zthr = N["exome_wide_z"]
for x in (-zthr, zthr):
    axB.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axB.axvline(0, color=INK, lw=0.5, zorder=1)
ys = np.arange(len(ORDER))[::-1]
for y, (code, label, imp) in zip(ys, ORDER):
    if imp:
        axB.axhspan(y - 0.5, y + 0.5, color=PAL["faint"], lw=0, zorder=0)
    for sex, col, dy, mk in (("female", C_F, 0.17, "o"), ("male", C_M, -0.17, "s")):
        r = tab[(tab.burden_set == "pLoF") & (tab.trait == code) & (tab.sex == sex)].iloc[0]
        axB.scatter([r.z], [y + dy], s=11, marker=mk, color=col, edgecolor="none", zorder=3)
axB.set_yticks(ys)
axB.set_yticklabels([o[1] for o in ORDER])
axB.set_ylim(-0.6, len(ORDER) - 0.4)
axB.set_xlim(-8.5, 8.5)
axB.set_xticks([-8, -4, 0, 4, 8])
axB.set_xlabel("Burden z (pLoF carriers vs others)")
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.legend(handles=[Line2D([], [], marker="o", ls="", color=C_F, markersize=3.2, label="Women"),
                    Line2D([], [], marker="s", ls="", color=C_M, markersize=3.0, label="Men")],
           loc="lower right", bbox_to_anchor=(1.02, 0.0), fontsize=6)
panel_letter(fig, axB, "B", dx_mm=-46, dy_mm=-2)

# ------------------------------------------------------------------ C: per-variant z along the protein
axC = mm_axes(fig, 11, 11, 46, 42)
style_axes(axC)
v = var[var.trait == "BFPadjBMI_both"].copy()
axC.axhline(0, color=INK, lw=0.5, zorder=1)
for yy in (-1.96, 1.96):
    axC.axhline(yy, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
neg = v.z < 0
sz = 3 + 7 * np.sqrt(v.AC)
axC.scatter(v.residue[neg], v.z[neg], s=sz[neg], color=C_F, alpha=0.8, edgecolor="none", zorder=3)
axC.scatter(v.residue[~neg], v.z[~neg], s=sz[~neg], color=PAL["mid"], alpha=0.9, edgecolor="none", zorder=2)
axC.set_xlim(0, 980)
axC.set_xticks([0, 250, 500, 750, 956])
axC.set_ylim(-4, 4)
axC.set_xlabel("Residue of THBS3 protein")
axC.set_ylabel("Variant z, body-fat % (BMI-adjusted)")
for ac in (1, 10, 40):
    axC.scatter([], [], s=3 + 7 * np.sqrt(ac), color=PAL["mid"], edgecolor="none", label=f"{ac}")
axC.legend(title="Allele count", title_fontsize=6, loc="upper left", ncol=3, columnspacing=0.6,
           bbox_to_anchor=(0.0, 1.04), handletextpad=0.2)
panel_letter(fig, axC, "C", dx_mm=-9)


# ------------------------------------------------------------------ D, E: body composition against height across genes
def stature_panel(ax, key, ylab, letter, ylim):
    style_axes(ax)
    f = N["stature_check"]["fits"][key]
    ref = sg[sg.set == "reference"]
    th = sg[sg.set == "THBS3"].iloc[0]
    x = ref.z_height.to_numpy(float)
    xs = np.linspace(-11, 8, 100)
    n = len(x)
    pse = f["resid_sd"] * np.sqrt(1 + 1 / n + (xs - x.mean()) ** 2 / ((x - x.mean()) ** 2).sum())
    yhat = f["intercept"] + f["slope"] * xs
    tq = t_dist.ppf(0.975, n - 2)          # 95% prediction band for a new point
    ax.fill_between(xs, yhat - tq * pse, yhat + tq * pse, color=PAL["blue_light"], alpha=0.45, lw=0, zorder=1)
    ax.plot(xs, yhat, color=PAL["blue"], lw=0.7, zorder=2)
    ax.axhline(0, color=PAL["mid"], lw=0.4, zorder=0)
    ax.scatter(x, ref[f"z_{key}"], s=6, color=PAL["ink2"], alpha=0.7, edgecolor="none", zorder=3)
    ax.scatter([th.z_height], [th[f"z_{key}"]], s=18, color=C_F, edgecolor="none", zorder=4)
    ax.text(th.z_height + 0.6, th[f"z_{key}"], gene("THBS3"), ha="left", va="center", fontsize=6)
    ax.set_xlim(-11, 8)
    ax.set_ylim(*ylim)
    ax.set_xlabel("Burden z, height")
    ax.set_ylabel(ylab)
    panel_letter(fig, ax, letter, dx_mm=-9)


axD = mm_axes(fig, 72, 11, 41, 42)
stature_panel(axD, "BFPadjBMI", "Burden z, body-fat % (BMI-adjusted)", "D", (-9, 9))
axE = mm_axes(fig, 127, 11, 41, 42)
stature_panel(axE, "FFMIadjBMI_F", "Burden z, fat-free mass index\n(BMI-adjusted, women)", "E", (-9, 9))

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("fig1 written")
