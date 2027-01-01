#!/usr/bin/env python3
"""Figure 1: PTEN-loss cell lines depend on PISD only slightly more than other lines, while nearly all lines depend on
it; the known PTEN-loss dependency PIK3CB separates clearly. Reads results/ only."""
import shutil
import sys

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SLUG, STRONG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

A = pd.read_csv(RES / "assoc.tsv", sep="\t")
M = pd.read_csv(RES / "models.tsv", sep="\t")
GW = pd.read_csv(RES / "genewide.tsv", sep="\t")
LOSS = PAL["magenta"]
OTHER = PAL["ink2"]
C_PISD = PAL["violet"]
C_PIK = PAL["blue"]
C_KEN = PAL["sage"]

fig = new_figure(height_mm=100)

# ------------------------------------------------------------------ A: two routes to PE
ax = mm_axes(fig, 2, 54, 56, 42)
ax.set_xlim(0, 56)
ax.set_ylim(0, 42)
ax.axis("off")


def node(x, y, label, w=9.5):
    ax.add_patch(mpatches.FancyBboxPatch((x - w / 2, y - 2.6), w, 5.2, boxstyle="round,pad=0.3,rounding_size=1.2",
                                         fc="white", ec=PAL["ink2"], lw=0.5, zorder=2))
    ax.text(x, y, label, ha="center", va="center", fontsize=6.5, zorder=3)


def step(x0, x1, y, enzyme, col, ly=1.4):
    ax.annotate("", xy=(x1, y), xytext=(x0, y), arrowprops=dict(arrowstyle="-|>", lw=0.9, color=col,
                                                                mutation_scale=6, shrinkA=0, shrinkB=0))
    if enzyme:
        ax.text((x0 + x1) / 2, y + ly, gene(enzyme), ha="center", va="bottom", fontsize=6.5)


# mitochondrion (PISD route)
ax.add_patch(mpatches.FancyBboxPatch((17.5, 22.5), 36, 11.5, boxstyle="round,pad=0.4,rounding_size=5",
                                     fc=PAL["violet_light"], ec="none", zorder=0))
ax.text(35.5, 35.6, "Mitochondrion", ha="center", va="bottom", fontsize=6.5)
node(24.5, 27.5, "PS")
node(46.5, 27.5, "PE")
step(29.7, 41.3, 27.5, "PISD", C_PISD)
# endoplasmic reticulum (Kennedy route)
ax.add_patch(mpatches.FancyBboxPatch((1, 1.0), 54, 15.5, boxstyle="round,pad=0.4,rounding_size=3",
                                     fc=PAL["sage_light"], ec="none", zorder=0))
ax.text(28, 17.6, "Endoplasmic reticulum", ha="center", va="bottom", fontsize=6.5)
node(6, 6.5, "Etn", w=7)
node(20.5, 6.5, "P-Etn", w=9)
node(36.5, 6.5, "CDP-Etn", w=11)
node(50.5, 6.5, "PE", w=7)
step(9.9, 15.6, 6.5, "ETNK1", C_KEN, ly=3.4)
step(25.4, 30.6, 6.5, "PCYT2", C_KEN, ly=3.4)
step(42.4, 46.6, 6.5, None, C_KEN)
# the question
node(7.5, 38, f"{gene('PTEN')} loss", w=11)
ax.annotate("", xy=(33, 29.6), xytext=(10, 35.2), arrowprops=dict(arrowstyle="-|>", lw=0.7, color=PAL["ink2"],
                                                                 linestyle=(0, (2, 1.5)), mutation_scale=5,
                                                                 connectionstyle="arc3,rad=-0.25"))
ax.text(22.5, 36.3, "?", ha="center", va="center", fontsize=7)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)


# ------------------------------------------------------------------ B, C: cumulative distributions
def ecdf(ax, g, legend):
    for lab, flag, col in [("Other lines", 0, OTHER), (f"{gene('PTEN')} loss", 1, LOSS)]:
        v = np.sort(M.loc[M.loss == flag, g].dropna().values)
        ax.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=col, lw=1.0, label=lab)
    ax.axvline(STRONG, color=PAL["mid"], lw=0.6, ls=(0, (2, 1.5)), zorder=0)
    ax.set_ylim(0, 1.02)
    ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel(f"{gene(g)} gene effect")
    ax.set_title(gene(g), fontsize=7, pad=3)
    if legend:
        ax.legend(loc="upper left", fontsize=6, handlelength=1.2, borderaxespad=0.1)
    style_axes(ax)


axB = mm_axes(fig, 72, 58, 40, 36)
ecdf(axB, "PISD", True)
axB.set_xlim(-1.85, 0.6)
axB.set_xticks([-1.5, -1, -0.5, 0, 0.5])
axB.set_ylabel("Cumulative fraction of lines")
panel_letter(fig, axB, "B", dx_mm=-11)

axC = mm_axes(fig, 126, 58, 40, 36)
ecdf(axC, "PIK3CB", False)
axC.set_xlim(-2.5, 0.5)
axC.set_xticks([-2, -1, 0])
panel_letter(fig, axC, "C", dx_mm=-8)

# ------------------------------------------------------------------ D: gene-wide distribution
axD = mm_axes(fig, 14, 11, 58, 32)
bins = np.arange(-0.26, 0.2201, 0.01)
axD.hist(GW.r.clip(bins[0], bins[-1]), bins=bins, color=PAL["mid2"], lw=0)
axD.set_yscale("log")
axD.set_ylim(0.7, 2e4)
axD.set_yticks([1, 10, 100, 1000, 10000])
axD.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
axD.minorticks_off()
axD.set_xlim(-0.27, 0.23)
axD.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
axD.set_xlabel(f"Partial correlation with {gene('PTEN')} loss")
axD.set_ylabel("Genes")
t = GW.set_index("gene")
for g, col, ytxt in [("PTEN", PAL["ink"], 3000), ("PIK3CB", C_PIK, 400), ("PISD", C_PISD, 3000),
                     ("PCYT2", C_KEN, 3000), ("PIK3CA", PAL["dusty"], 400)]:
    r = t.loc[g, "r"]
    axD.plot([r, r], [0.7, ytxt * 0.6], color=col, lw=0.9, zorder=3)
    axD.text(r, ytxt, gene(g), ha="center", va="bottom", fontsize=6)
style_axes(axD)
panel_letter(fig, axD, "D", dx_mm=-11)

# ------------------------------------------------------------------ E: sensitivity analyses
ROWS = [("All lines", "main", "lineage_sex_screen"), ("Lineage adjustment only", "main", "lineage"),
        ("Biallelic loss", "biallelic", "lineage"), ("Lower MYC RNA", "myc_low", "lineage"),
        ("Higher MYC RNA", "myc_high", "lineage"), ("Uncorrected effects", "uncorrected", "lineage"),
        ("Project Score", "projectscore", "lineage_sex")]
axE = mm_axes(fig, 116, 11, 50, 32)
for i, (lab, an, cs) in enumerate(ROWS):
    yy = len(ROWS) - 1 - i
    for g, col, dy in [("PISD", C_PISD, 0.17), ("PIK3CB", C_PIK, -0.17)]:
        r = A[(A.analysis == an) & (A.gene == g) & (A.covariates == cs)]
        if len(r) != 1:
            raise KeyError((an, g, cs, len(r)))
        r = r.iloc[0]
        axE.plot([r.lo, r.hi], [yy + dy, yy + dy], color=col, lw=0.8)
        axE.scatter([r.r], [yy + dy], s=10, color=col, zorder=3, lw=0, label=gene(g) if i == 0 else None)
axE.axvline(0, color=PAL["ink2"], lw=0.5)
axE.set_ylim(-0.6, len(ROWS) - 0.4)
axE.set_yticks(range(len(ROWS)))
axE.set_yticklabels([r[0] for r in ROWS][::-1])
axE.set_xlim(-0.3, 0.15)
axE.set_xticks([-0.3, -0.2, -0.1, 0, 0.1])
axE.set_xlabel(f"Partial correlation with {gene('PTEN')} loss")
axE.tick_params(axis="y", length=0)
axE.spines["left"].set_visible(False)
axE.legend(loc="upper right", fontsize=6, handletextpad=0.2, borderaxespad=0.1, scatterpoints=1)
style_axes(axE)
panel_letter(fig, axE, "E", dx_mm=-36)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", site / "fig1.png")
print("03_fig1: done")
