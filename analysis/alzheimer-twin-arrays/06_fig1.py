#!/usr/bin/env python3
"""Figure 1: GSE44770 is a copy of GSE33000, papers use it as an independent test, and random labels pass that test.
Reads results/ only; writes figures/fig1.{pdf,png} and site/assets/figures/alzheimer-twin-arrays/fig1.png."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "alzheimer-twin-arrays" / "fig1.png"
C_TW, C_NO, C_GR = PAL["magenta"], PAL["blue"], PAL["mid"]

ov = json.load(open(RES / "overlap_summary.json"))
pairs = pd.read_csv(RES / "overlap_pairs.tsv", sep="\t")
pr = json.load(open(RES / "propagation_summary.json"))
perm = pd.read_csv(RES / "permutation_aucs.tsv", sep="\t")
ps = pd.read_csv(RES / "permutation_summary.tsv", sep="\t").set_index("k")

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: schematic of the two series
axA = mm_axes(fig, 4, 56, 52, 42)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
n33, n44, nt = ov["n_GSE33000"], ov["n_GSE44770"], ov["n_twins"]
sc = 9.4 / n33
y33, y44, h = 7.0, 2.6, 1.3
x0 = 0.3
# GSE33000: arrays with a twin first (magenta), then the rest (grey)
axA.add_patch(Rectangle((x0, y33), nt * sc, h, facecolor=PAL["magenta_light"], edgecolor="none"))
axA.add_patch(Rectangle((x0 + nt * sc, y33), (n33 - nt) * sc, h, facecolor=PAL["light"], edgecolor="none"))
axA.add_patch(Rectangle((x0, y44), nt * sc, h, facecolor=PAL["magenta_light"], edgecolor="none"))
axA.add_patch(Rectangle((x0 + nt * sc, y44), (n44 - nt) * sc, h, facecolor=PAL["light"], edgecolor="none"))
for xi in np.linspace(x0 + 0.25, x0 + nt * sc - 0.25, 7):
    axA.plot([xi, xi], [y44 + h + 0.15, y33 - 0.15], color=C_TW, lw=0.5)
axA.text(x0, y33 + h + 0.35, f"GSE33000, {n33} arrays (training)", ha="left", va="bottom")
axA.text(x0, y44 - 0.35, f"GSE44770, {n44} arrays (external test)", ha="left", va="top")
axA.text(x0 + nt * sc + 0.35, (y33 + y44 + h) / 2, f"{nt} arrays\nidentical", ha="left", va="center")
panel_letter(fig, axA, "A", dx_mm=0)

# ------------------------------------------------------------------ B: best and second-best match per GSE44770 array
axB = mm_axes(fig, 70, 58, 36, 38)
style_axes(axB)
tw = pairs[pairs.twin]
nt_ = pairs[~pairs.twin]
jit = np.random.default_rng(1).uniform(-0.004, 0.004, len(tw))
axB.scatter(tw.second_r, tw.best_r + jit, s=5, color=C_TW, edgecolor="none", alpha=0.7, zorder=3)
axB.scatter(nt_.second_r, nt_.best_r, s=10, facecolor="white", edgecolor=INK, lw=0.6, zorder=4)
axB.plot([0.25, 1.0], [0.25, 1.0], color=C_GR, lw=0.5, ls="--", zorder=1)
axB.set_xlim(0.25, 1.0)
axB.set_ylim(0.25, 1.06)
axB.set_xticks([0.4, 0.6, 0.8, 1.0])
axB.set_yticks([0.4, 0.6, 0.8, 1.0])
axB.set_xlabel("Next-best correlation")
axB.set_ylabel("Best correlation")
axB.text(0.27, 1.045, f"{nt} copies", ha="left", va="bottom")
axB.text(0.62, 0.45, f"{len(nt_)} controls\nwithout a copy", ha="left", va="center")
panel_letter(fig, axB, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: how papers used GSE44770
axC = mm_axes(fig, 136, 58, 32, 38)
style_axes(axC)
cats = [("Tested a GSE33000 model\non GSE44770", pr["A"], pr["A_inferred"]),
        ("Used both as separate\nvalidation cohorts", pr["B"], 0),
        ("Pooled both as\nseparate data sets", pr["C"], 0),
        ("Set GSE44770 aside", pr["aware"], 0)]
for i, (lab, n, inf) in enumerate(cats):
    y = len(cats) - 1 - i
    col = C_TW if i < 3 else C_NO
    axC.barh(y, n - inf, color=col, height=0.62, edgecolor="none")
    if inf:
        axC.barh(y, inf, left=n - inf, color=PAL["magenta_light"], height=0.62, edgecolor="none")
    axC.text(n + 0.4, y, str(n), ha="left", va="center")
axC.set_yticks(range(len(cats)))
axC.set_yticklabels([c[0] for c in cats][::-1])
axC.set_xlim(0, 15)
axC.set_xticks([0, 5, 10, 15])
axC.set_xlabel("Papers")
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
panel_letter(fig, axC, "C", dx_mm=-26)

# ------------------------------------------------------------------ D: random-label AUC distributions, k = 20
axD = mm_axes(fig, 14, 10, 76, 34)
style_axes(axD)
d20 = perm[perm.k == 20]
bins = np.arange(0.3, 0.92, 0.01)
axD.hist(d20.auc_without_twins, bins=bins, color=PAL["blue_light"], edgecolor="none", label="twins removed from training")
axD.hist(d20.auc_with_twins, bins=bins, color=C_TW, alpha=0.85, edgecolor="none", label="twins in training")
axD.axvline(0.5, color=INK, lw=0.5, ls=":")
axD.set_xlim(0.3, 0.92)
axD.set_xlabel("AUC on GSE44770 of a 20-gene signature chosen on random labels")
axD.set_ylabel("Permutations")
axD.legend(loc="upper right", frameon=False)
panel_letter(fig, axD, "D")

# ------------------------------------------------------------------ E: median and interquartile range by signature size
axE = mm_axes(fig, 112, 10, 56, 34)
style_axes(axE)
ks = list(ps.index)
xs = np.arange(len(ks))
for off, pre, col, face in ((-0.12, "with", C_TW, C_TW), (0.12, "without", C_NO, "white")):
    axE.vlines(xs + off, ps[f"{pre}_q25"], ps[f"{pre}_q75"], color=col, lw=1.0)
    axE.scatter(xs + off, ps[f"{pre}_median"], s=14, facecolor=face, edgecolor=col, lw=0.8, zorder=3)
axE.axhline(0.5, color=INK, lw=0.5, ls=":")
axE.set_xticks(xs)
axE.set_xticklabels([str(k) for k in ks])
axE.set_xlim(-0.5, len(ks) - 0.5)
axE.set_ylim(0.4, 0.85)
axE.set_xlabel("Genes in the signature")
axE.set_ylabel("AUC on GSE44770, random labels")
panel_letter(fig, axE, "E", dx_mm=-12)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(f"{OUT}.png", SITE)
print("wrote", OUT)
