#!/usr/bin/env python3
"""Figure 1: the breast tumorsphere screens fail two quality checks that the lung spheroid screens pass.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
N = json.load(open(HERE / "numbers.json"))["01_compute"]
PAIRS = pd.read_csv(R / "pairs_orcs.tsv", sep="\t")
PAIRS = PAIRS[PAIRS.dup == "mean"]
AUC = pd.read_csv(R / "auroc_orcs.tsv", sep="\t")
RANKS = pd.read_csv(R / "arm_ranks.tsv", sep="\t")
C_LUNG, C_BR, C_X = PAL["blue"], PAL["magenta"], PAL["mid"]
LAB = {"H23": "NCI-H23", "H2009": "NCI-H2009", "H1975": "NCI-H1975", "HCC1395": "HCC1395", "MCF7": "MCF-7"}

fig = new_figure(height_mm=64)

# ---------------------------------------------------------------- A: schematic of the two studies and the comparisons
ax = mm_axes(fig, 2, 5, 44, 52)
ax.set_xlim(0, 44)
ax.set_ylim(0, 52)
ax.axis("off")


def chip(x, y, w, text, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, 4.6, boxstyle="round,pad=0,rounding_size=1.0", fc=fc, ec="none", zorder=2))
    ax.text(x + w / 2, y + 2.3, text, ha="center", va="center", fontsize=6, zorder=3)


ax.text(0.5, 50.0, "Lung spheroids", fontsize=7, va="center")
ax.text(0.5, 46.2, "Bassik library, 21 days", fontsize=6, va="center")
lung_y = [38.0, 31.0, 24.0]
for y, ln in zip(lung_y, LUNG := ["H23", "H2009", "H1975"]):
    chip(0.5, y, 17, LAB[ln], PAL["blue_light"])
ax.text(0.5, 15.6, "Breast tumorspheres", fontsize=7, va="center")
ax.text(0.5, 11.8, "GeCKO v2, 4 weeks", fontsize=6, va="center")
br_y = [4.0, -3.0]
ax.set_ylim(-5, 52)
for y, ln in zip(br_y, ["MCF7", "HCC1395"]):
    chip(0.5, y, 17, LAB[ln], PAL["magenta_light"])


def arc(y1, y2, x0, color, ls="-", bulge=4.0, lw=0.9):
    t = np.linspace(0, np.pi, 50)
    yc, r = (y1 + y2) / 2 + 2.3, abs(y2 - y1) / 2
    ax.plot(x0 + bulge * np.sin(t), yc + r * np.cos(t), color=color, lw=lw, ls=ls, zorder=1)


# within-study comparisons (solid) and one example of the six cross-study comparisons (dashed)
arc(lung_y[0], lung_y[1], 18.5, C_LUNG, bulge=3.0)
arc(lung_y[1], lung_y[2], 18.5, C_LUNG, bulge=3.0)
arc(lung_y[0], lung_y[2], 18.5, C_LUNG, bulge=6.0)
arc(br_y[0], br_y[1], 18.5, C_BR, bulge=3.0)
arc(lung_y[2], br_y[0], 18.5, C_X, ls=(0, (2, 1.5)), bulge=9.0)
ax.text(25.5, 33.3, "Within\nstudy", fontsize=6, va="center", linespacing=1.1)
ax.text(29.0, 13.0, "Across\nstudies", fontsize=6, va="center", linespacing=1.1)
ax.text(23.0, 3.3, "Within\nstudy", fontsize=6, va="center", linespacing=1.1)
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=1.0)

# ---------------------------------------------------------------- B: between-line agreement of 3D-versus-2D scores
ax = mm_axes(fig, 55, 13, 30, 46)
style_axes(ax)
groups = [("lung", C_LUNG), ("breast", C_BR), ("cross", C_X)]
xpos = {"lung": 0, "breast": 1, "cross": 2}
for grp, col in groups:
    g = PAIRS[PAIRS.group == grp].sort_values("spearman").reset_index(drop=True)
    off = np.linspace(-0.22, 0.22, len(g)) if len(g) > 1 else np.array([0.0])
    for k, rr in g.iterrows():
        x = xpos[grp] + off[k]
        ax.plot([x, x], [rr.ci_lo, rr.ci_hi], color=col, lw=0.8, zorder=2)
        ax.scatter([x], [rr.spearman], s=12, color=col, lw=0, zorder=3)
ax.axhline(0, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xlim(-0.5, 2.5)
ax.set_ylim(-0.035, 0.075)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["Lung\npairs", "Breast\npair", "Lung–\nbreast"], fontsize=6)
ax.set_ylabel("Spearman correlation of\n3D-versus-2D gene scores", fontsize=7)
panel_letter(fig, ax, "B", dx_mm=-11.5)

# ---------------------------------------------------------------- C: essential-gene AUROC per screen arm
order = [("Han", "H23", "2D"), ("Han", "H23", "3D"), ("Han", "H2009", "2D"), ("Han", "H2009", "3D"), ("Han", "H1975", "2D"),
         ("Han", "H1975", "3D"), ("Stiff", "MCF7", "2D"), ("Stiff", "MCF7", "3D"), ("Stiff", "HCC1395", "2D"),
         ("Stiff", "HCC1395", "3D")]
ypos = {k: len(order) - 1 - i + (0.6 if k[0] == "Han" else 0) for i, k in enumerate(order)}
ax = mm_axes(fig, 110, 13, 26, 46)
style_axes(ax)
for k in order:
    col = C_LUNG if k[0] == "Han" else C_BR
    h = AUC[(AUC.study == k[0]) & (AUC.line == k[1]) & (AUC.condition == k[2])]
    a_h = float(h[h.set == "hart"].auroc.iloc[0])
    a_d = float(h[h.set == "depmap"].auroc.iloc[0])
    ax.plot([min(a_h, a_d), max(a_h, a_d)], [ypos[k]] * 2, color=PAL["mid2"], lw=0.6, zorder=1)
    ax.scatter([a_d], [ypos[k]], s=14, marker="D", facecolor="white", edgecolor=col, lw=0.7, zorder=3)
    ax.scatter([a_h], [ypos[k]], s=14, color=col, lw=0, zorder=4)
ax.set_yticks([ypos[k] for k in order])
ax.set_yticklabels([f"{LAB[k[1]]} {k[2]}" for k in order], fontsize=6)
ax.set_xlim(0.6, 1.0)
ax.set_xticks([0.6, 0.7, 0.8, 0.9, 1.0])
ax.set_xticklabels(["0.6", "0.7", "0.8", "0.9", "1"])
ax.set_ylim(-0.7, max(ypos.values()) + 0.7)
ax.set_xlabel("AUROC, essential vs\nnon-essential genes", fontsize=7)
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.6, color=INK, mec="none", label="Hart sets"),
                   Line2D([], [], ls="", marker="D", ms=3.2, mfc="white", mec=INK, mew=0.7, label="DepMap sets")],
          loc="lower right", bbox_to_anchor=(1.03, -0.02), fontsize=6, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "C", dx_mm=-22.5)

# ---------------------------------------------------------------- D: where core-essential genes rank in each arm
ax = mm_axes(fig, 143, 13, 26, 46)
style_axes(ax)
for k in order:
    col = C_LUNG if k[0] == "Han" else C_BR
    sub = RANKS[(RANKS.study == k[0]) & (RANKS.line == k[1]) & (RANKS.condition == k[2])]
    for gset, dy, c, fc in (("essential", 0.18, col, col), ("nonessential", -0.18, PAL["ink2"], PAL["light"])):
        v = sub[sub.set == gset].pct.dropna().values * 100
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        y = ypos[k] + dy
        ax.add_patch(FancyBboxPatch((q1, y - 0.13), q3 - q1, 0.26, boxstyle="square,pad=0", fc=fc, ec="none",
                                    alpha=0.55 if gset == "essential" else 1.0, zorder=2))
        ax.plot([med, med], [y - 0.17, y + 0.17], color=c if gset == "essential" else INK, lw=1.0, zorder=3)
ax.set_yticks([ypos[k] for k in order])
ax.set_yticklabels([])
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_ylim(-0.7, max(ypos.values()) + 0.7)
ax.set_xlabel("Percentile rank in arm\n(0 = most depleted)", fontsize=7)
ax.legend(handles=[FancyBboxPatch((0, 0), 1, 1, fc=PAL["mid"], ec="none", label="Core-essential"),
                   FancyBboxPatch((0, 0), 1, 1, fc=PAL["light"], ec="none", label="Non-essential")],
          loc="upper right", bbox_to_anchor=(1.04, 1.06), fontsize=6, handlelength=0.9, handleheight=0.6,
          borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-4.0)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "tumoursphere-screens"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
