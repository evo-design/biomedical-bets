#!/usr/bin/env python3
"""Figure 1: across DepMap, ZNF638 and NCOA5 knockout effects track c-FLIP and oppose DR5 and caspase-8, a pattern
shared only by TRAIL among all genes and absent from core HUSH subunits; ZNF638 knockdown raises DR5 in K562 cells.
Reads results/ only."""
import json
import shutil
import sys

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import BOTTOM, COMPARE, DEATH, FIG, HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

c = json.load(open(RES / "compute.json"))
NM = pd.read_csv(RES / "depmap_named.tsv", sep="\t")
C_PAIR = PAL["violet"]
C_FLIP = PAL["sage"]
C_DEATH = PAL["magenta"]
C_HUSH = PAL["blue"]
GREY = PAL["mid"]
COL = {"NCOA5": C_PAIR, "ZNF638": C_PAIR, "CFLAR": C_FLIP, "TNFRSF10B": C_DEATH, "CASP8": C_DEATH,
       "TNFSF10": PAL["mauve"], "TASOR": C_HUSH, "MPHOSPH8": C_HUSH, "PPHLN1": PAL["dusty"]}

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 2, 56, 58, 44)
ax.set_xlim(0, 58)
ax.set_ylim(0, 44)
ax.axis("off")


def box(x, y, w, h, label, fc):
    ax.add_patch(mpatches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.35,rounding_size=1.3", fc=fc,
                                         ec=PAL["ink2"], lw=0.5))
    ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=6.5)


def arrow(x0, y0, x1, y1, style="-|>", ls="-"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle=style, lw=0.8, color=PAL["ink2"],
                                                                  linestyle=ls, mutation_scale=6, shrinkA=0, shrinkB=0))


def inhibit(x0, y0, x1, y1, ls="-"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-[, widthB=0.35, lengthB=0", lw=0.8, color=PAL["ink2"], linestyle=ls))


box(1.5, 36, 15, 5.5, "TRAIL", PAL["faint"])
box(1.5, 25, 15, 5.5, "DR5", PAL["magenta_light"])
box(1.5, 14, 15, 5.5, "Caspase-8", PAL["magenta_light"])
box(1.5, 3, 15, 5.5, "Apoptosis", PAL["faint"])
arrow(9, 35.2, 9, 31.4)
arrow(9, 24.2, 9, 20.4)
arrow(9, 13.2, 9, 9.4)
box(25, 14, 13, 5.5, "c-FLIP", PAL["sage_light"])
inhibit(24.2, 16.75, 17.4, 16.75)
box(41, 25, 16, 11, "ZNF638\nNCOA5\n(with SAFB)", PAL["violet_light"])
inhibit(40.2, 28, 17.4, 27.75, ls=(0, (2, 1.5)))
ax.text(29, 29.4, "?", ha="center", va="bottom", fontsize=7)
box(41, 5, 16, 8.5, "HUSH\nTASOR, MPP8", PAL["blue_light"])
ax.plot([49, 49], [14.2, 24.2], color=PAL["ink2"], lw=0.6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)


# ------------------------------------------------------------------ B, C: ranked co-dependency profiles
def ranked(ax, q, labels):
    t = pd.read_csv(RES / f"depmap_profile_{q}.tsv", sep="\t").sort_values("rank_pos")
    ax.plot(t.rank_pos, t.r, color=GREY, lw=1.2, zorder=1)
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
    tt = t.set_index("gene")
    for name, dx, dy, ha in labels:
        x, y = tt.loc[name, "rank_pos"], tt.loc[name, "r"]
        ax.scatter([x], [y], s=14, color=COL[name], zorder=3, lw=0)
        ax.annotate(gene(name), xy=(x, y), xytext=(x + dx, y + dy), fontsize=6.5, ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
    ax.set_xlim(-700, len(t) + 700)
    ax.set_ylim(-0.36, 0.58)
    ax.set_xticks([1, 5000, 10000, 15000])
    ax.set_xticklabels(["1", "5,000", "10,000", "15,000"])
    ax.set_xlabel("Partner genes, ranked")
    style_axes(ax)


axB = mm_axes(fig, 73, 60, 40, 38)
ranked(axB, "ZNF638", [("NCOA5", 2600, 0.02, "left"), ("CFLAR", 2600, -0.07, "left"),
                       ("CASP8", -2600, 0.08, "right"), ("TNFRSF10B", -2600, -0.01, "right")])
axB.set_ylabel(f"Correlation with {gene('ZNF638')}")
axB.set_title(f"{gene('ZNF638')} knockout", fontsize=7, pad=3)
panel_letter(fig, axB, "B", dx_mm=-11)

axC = mm_axes(fig, 127, 60, 40, 38)
ranked(axC, "NCOA5", [("ZNF638", 2600, 0.02, "left"), ("CFLAR", 2600, -0.07, "left"),
                      ("CASP8", -2600, 0.08, "right"), ("TNFRSF10B", -2600, -0.01, "right")])
axC.set_ylabel(f"Correlation with {gene('NCOA5')}")
axC.set_title(f"{gene('NCOA5')} knockout", fontsize=7, pad=3)
panel_letter(fig, axC, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: named genes against the death-receptor genes
axD = mm_axes(fig, 20, 10, 27, 36)
M = np.full((len(COMPARE), 2 * len(DEATH)), np.nan)
for i, q in enumerate(COMPARE):
    for k, sub in enumerate(["all", "cns"]):
        for j, d in enumerate(DEATH):
            r = NM[(NM.subset == sub) & (NM["query"] == q) & (NM.partner == d)]
            M[i, k * len(DEATH) + j] = r.r.iloc[0]
cmap = LinearSegmentedColormap.from_list("div", [PAL["magenta"], "#ffffff", PAL["sage"]])
im = axD.imshow(M, cmap=cmap, vmin=-0.6, vmax=0.6, aspect="auto")
axD.axvline(2.5, color="white", lw=2)
axD.set_yticks(range(len(COMPARE)))
axD.set_yticklabels([gene(g) for g in COMPARE])
axD.set_xticks(range(6))
axD.set_xticklabels(["c-FLIP", "DR5", "Casp-8"] * 2, rotation=90)
axD.tick_params(length=0)
for s in axD.spines.values():
    s.set_visible(False)
axD.text(1, -0.9, "All", ha="center", va="bottom", fontsize=6)
axD.text(4, -0.9, "CNS", ha="center", va="bottom", fontsize=6)
cax = mm_axes(fig, 48.5, 18, 1.6, 20)
cb = fig.colorbar(im, cax=cax, ticks=[-0.6, 0, 0.6])
cb.outline.set_linewidth(0.4)
cb.ax.tick_params(labelsize=6, length=2)
panel_letter(fig, axD, "D", dx_mm=-17, dy_mm=4)

# ------------------------------------------------------------------ E: every gene, rank of DR5 and caspase-8 among its negatives
P = pd.read_csv(RES / "pattern_ranks.tsv", sep="\t")
P = P[(P.subset == "all") & ~P.gene.isin(["TNFRSF10B", "CASP8", "CFLAR", "FADD"])]
axE = mm_axes(fig, 72, 10, 36, 36)
axE.scatter(P.TNFRSF10B_rank_neg, P.CASP8_rank_neg, s=1.2, color=PAL["mid2"], lw=0, rasterized=True, zorder=1)
axE.add_patch(mpatches.Rectangle((0.8, 0.8), BOTTOM + 0.5 - 0.8, BOTTOM + 0.5 - 0.8, fill=False,
                                 ec=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)), zorder=2))
Pt = P.set_index("gene")
if tuple(Pt.loc["ZNF638", ["TNFRSF10B_rank_neg", "CASP8_rank_neg"]]) != tuple(Pt.loc["NCOA5", ["TNFRSF10B_rank_neg",
                                                                                              "CASP8_rank_neg"]]):
    raise ValueError("ZNF638 and NCOA5 no longer share a point; relabel panel E")
for g, label, tx, ty, ha in [("ZNF638", f"{gene('ZNF638')}, {gene('NCOA5')}", 30, 1.6, "left"),
                             ("TNFSF10", gene("TNFSF10"), 30, 6, "left"), ("PPHLN1", gene("PPHLN1"), 200, 60, "left"),
                             ("TASOR", gene("TASOR"), 800, 9000, "right"), ("MPHOSPH8", gene("MPHOSPH8"), 800, 1200, "right")]:
    x, y = Pt.loc[g, "TNFRSF10B_rank_neg"], Pt.loc[g, "CASP8_rank_neg"]
    axE.scatter([x], [y], s=12, color=COL[g], lw=0, zorder=3)
    axE.annotate(label, xy=(x, y), xytext=(tx, ty), fontsize=6, ha=ha, va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
axE.set_xscale("log")
axE.set_yscale("log")
axE.set_xlim(0.7, 3e4)
axE.set_ylim(0.7, 3e4)
axE.set_xticks([1, 10, 100, 1000, 10000])
axE.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
axE.set_yticks([1, 10, 100, 1000, 10000])
axE.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
axE.minorticks_off()
axE.set_xlabel("Rank of DR5 among negative partners")
axE.set_ylabel("Rank of caspase-8")
style_axes(axE)
panel_letter(fig, axE, "E", dx_mm=-12)

# ------------------------------------------------------------------ F: K562 Perturb-seq, DR5 RNA after each knockdown
T = pd.read_csv(RES / "perturbseq_TNFRSF10B.tsv", sep="\t")
axF = mm_axes(fig, 126, 10, 40, 36)
bins = np.arange(-0.5, 2.0001, 0.04)
if T.TNFRSF10B_z.min() < bins[0] or T.TNFRSF10B_z.max() > bins[-1]:
    raise ValueError("DR5 z-scores outside the histogram range")
axF.hist(T.TNFRSF10B_z, bins=bins, color=PAL["mid2"], lw=0)
axF.set_yscale("log")
axF.set_ylim(0.7, 1e4)
axF.set_yticks([1, 10, 100, 1000])
axF.set_yticklabels(["1", "10", "100", "1,000"])
axF.minorticks_off()
for q, ytxt in [("ZNF638", 30), ("NCOA5", 3000)]:
    v = c[f"perturb_{q}_TNFRSF10B_z"]
    axF.plot([v, v], [0.7, ytxt * 0.6], color=C_PAIR, lw=0.9)
    axF.text(v, ytxt, gene(q), ha="center", va="bottom", fontsize=6)
axF.set_xlim(-0.5, 2.0)
axF.set_xticks([-0.5, 0, 0.5, 1, 1.5, 2])
axF.set_xlabel(f"{gene('TNFRSF10B')} RNA after knockdown (z)")
axF.set_ylabel("Knockdowns")
style_axes(axF)
panel_letter(fig, axF, "F", dx_mm=-12)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", site / "fig1.png")
print("03_fig1: done")
