"""Figure 2: the repeated block in the published record and in the composition comparisons (reads results/ only)."""
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

WITH, WITHOUT, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]

cvp = pd.read_csv(RES / "compartments_vs_published.tsv", sep="\t")
f3 = pd.read_csv(RES / "fig3b_vs_release.tsv", sep="\t")
arms = pd.read_csv(RES / "composition_arms.tsv", sep="\t")
pvi = pd.read_csv(RES / "pouch_vs_ileum.tsv", sep="\t")

fig = new_figure(height_mm=66)
H = 44
Y0 = 12

# A: published compartment counts against the release, with and without the repeated block
ax = mm_axes(fig, 24, Y0, 18, H)
style_axes(ax)
names = {"T/ILC": "T cells and ILCs", "B/plasma": "B and plasma cells", "MNP": "MNPs",
         "epithelial": "Epithelial cells", "stromal": "Stromal cells"}
order = ["T/ILC", "B/plasma", "MNP", "epithelial", "stromal"]
ylab, yt = [], []
y = 0
ypos = {}
for tissue in ["pouch", "ileum"]:
    ax.text(-0.03, y, tissue.capitalize(), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6)
    y += 1
    for c in order:
        ypos[(c, tissue)] = y
        yt.append(y)
        ylab.append(names[c])
        y += 1
    y += 0.3
for _, r in cvp.iterrows():
    yy = ypos[(r.compartment, r.tissue)]
    a, b = r.release / r.published, r.release_without_copy / r.published
    ax.plot([a, b], [yy, yy], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter([b], [yy], s=14, facecolor="white", edgecolor=WITHOUT, lw=0.8, zorder=3)
    ax.scatter([a], [yy], s=14, color=WITH, zorder=4)
ax.axvline(1, color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
ax.set_yticks(yt)
ax.set_yticklabels(ylab)
ax.set_ylim(y - 0.5, -0.6)
ax.set_xlim(0.8, 1.06)
ax.set_xticks([0.8, 0.9, 1.0])
ax.set_xticklabels(["0.8", "0.9", "1"])
ax.set_xlabel("Cells in release /\npublished count")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "A", dx_mm=-23)

# B: Figure 3B disease pouch means, release / published, for the discriminating populations
ax = mm_axes(fig, 70, Y0, 20, H)
style_axes(ax)
d = f3[f3.discriminating].sort_values("ratio_without_copy").reset_index(drop=True)
lab = {"Inflammatory monocytes": "Inflammatory monocytes", "cDC2": "cDC2", "Absorptive enterocytes": "Absorptive enterocytes",
       "Tuft cells": "Tuft cells", "Paneth cells": "Paneth cells", "ABCA8+ fibroblasts": "ABCA8+ fibroblasts"}
for i, r in d.iterrows():
    ax.plot([r.ratio_with_copy, r.ratio_without_copy], [i, i], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter([r.ratio_without_copy], [i], s=14, facecolor="white", edgecolor=WITHOUT, lw=0.8, zorder=3)
    ax.scatter([r.ratio_with_copy], [i], s=14, color=WITH, zorder=4)
ax.axvline(1, color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
ax.set_yticks(range(len(d)))
ax.set_yticklabels([lab.get(p, p) for p in d.population])
ax.set_ylim(len(d) - 0.4, -0.6)
ax.set_xlim(0.9, 1.3)
ax.set_xticks([0.9, 1.0, 1.1, 1.2, 1.3])
ax.set_xticklabels(["0.9", "1", "1.1", "1.2", "1.3"])
ax.set_xlabel("Disease pouch mean,\nrelease / published")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "B", dx_mm=-25)
ax.scatter([], [], s=14, color=WITH, label="release as deposited")
ax.scatter([], [], s=14, facecolor="white", edgecolor=WITHOUT, lw=0.8, label="without the repeated block")
fig.legend(*ax.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(70 / 171.9, (Y0 + H + 5) / 66),
           ncol=2, frameon=False, handletextpad=0.2, columnspacing=1.2)

# C: pouch differences, disease minus control, with and without the copy
ax = mm_axes(fig, 122, Y0, 18, H)
style_axes(ax)
pre = ["Treg", "Th17", "proliferating", "macrophages", "chemokine-secreting macrophages", "inflammatory monocytes",
       "TOTAL_MNP", "inflammatory fibroblasts", "Goblet cells", "BEST4+ epithelial cells"]
plab = {"Treg": "Treg cells", "Th17": "Th17 cells", "proliferating": "Proliferating T cells",
        "macrophages": "Macrophages", "chemokine-secreting macrophages": "Chemokine-secreting macs",
        "inflammatory monocytes": "Inflammatory monocytes", "TOTAL_MNP": "Total MNPs",
        "inflammatory fibroblasts": "Inflammatory fibroblasts", "Goblet cells": "Goblet cells",
        "BEST4+ epithelial cells": "BEST4+ epithelial cells"}
pw = arms[arms.tissue == "pouch"].set_index("population")
for i, p in enumerate(pre):
    a, b = pw.loc[p, "diff_pp_A"], pw.loc[p, "diff_pp_B"]
    ax.plot([a, b], [i, i], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter([b], [i], s=14, facecolor="white", edgecolor=WITHOUT, lw=0.8, zorder=3)
    ax.scatter([a], [i], s=14, color=WITH, zorder=4)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
ax.set_yticks(range(len(pre)))
ax.set_yticklabels([plab[p] for p in pre])
ax.set_ylim(len(pre) - 0.4, -0.6)
ax.set_xlim(-0.5, 5)
ax.set_xticks([0, 2, 4])
ax.set_xlabel("Disease minus control,\npouch (% points)")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "C", dx_mm=-29)

# D: pouch against ileum composition within each participant
ax = mm_axes(fig, 157, Y0, 13, H)
style_axes(ax)
pv = pvi.copy()
pv["grp"] = np.where(pv.participant.str.startswith("cdp"), 1, 0)
rng = np.random.default_rng(3)
for _, r in pv.iterrows():
    x = r.grp + rng.uniform(-0.18, 0.18)
    if r.participant == "cdp_1":
        ax.scatter([r.grp], [r.total_variation_distance], s=16, color=WITH, zorder=4)
    else:
        ax.scatter([x], [r.total_variation_distance], s=12, color=GREY, zorder=3)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Ctrl", "CDP"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(-0.02, 0.6)
ax.set_ylabel("Pouch vs ileum distance")
panel_letter(fig, ax, "D", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", site / "fig2.png")
print("wrote", FIG / "fig2.png")
