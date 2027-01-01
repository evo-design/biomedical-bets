"""Figure 2: replication in a second human and a second mouse data set, and the ortholog background.

Reads results/miranda_pool_celltype.tsv, results/sarvari_sample_celltype.tsv and results/emont_orthologs.tsv.
Writes figures/fig2.{pdf,png} and the site copy.
"""
import shutil

import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

from common import FIG, GENE, MIN_NUCLEI, RES, SITE
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

M = pd.read_csv(RES / "miranda_pool_celltype.tsv", sep="\t")
S = pd.read_csv(RES / "sarvari_sample_celltype.tsv", sep="\t")
O = pd.read_csv(RES / "emont_orthologs.tsv", sep="\t")
COL = {"adipocyte": PAL["peach"], "endothelial": PAL["blue"], "mural": PAL["violet"]}


def symlog(ax, top):
    ax.set_yscale("symlog", linthresh=1.0, linscale=0.6)
    ax.set_ylim(-0.15, top)
    t = [v for v in [0, 1, 10, 100, 1000] if v <= top]
    ax.set_yticks(t)
    ax.set_yticklabels([f"{v:,}" for v in t])
    ax.yaxis.set_minor_locator(mticker.NullLocator())


fig = new_figure(height_mm=52)


def pools(ax, metric, title, ylabel):
    style_axes(ax)
    x = M[(M.rule == "primary") & (M.n_nuclei >= MIN_NUCLEI)].pivot(index="pool", columns="cell", values=metric)
    cells = ["adipocyte", "endothelial", "mural"]
    x = x[cells].dropna()
    for _, rr in x.iterrows():
        ax.plot(range(3), rr.to_numpy(), color=PAL["mid"], lw=0.5, zorder=2)
    for i, c in enumerate(cells):
        ax.scatter(np.full(len(x), i), x[c], s=5, fc=COL[c], ec="none", zorder=3)
        m = x[c].median()
        ax.plot([i - 0.22, i + 0.22], [m, m], color=INK, lw=0.8, zorder=4)
    symlog(ax, 1000)
    ax.set_xlim(-0.4, 2.4)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["Adipocyte", "Endothelial", "Mural"], rotation=35, ha="right", rotation_mode="anchor")
    ax.set_title(title, fontsize=6, pad=2)
    if ylabel:
        ax.set_ylabel(f"{gene(GENE)} CPM per pool")
    else:
        ax.set_yticklabels([])


ax = mm_axes(fig, 14, 14, 30, 32)
pools(ax, "cpm", "Human SAT pools", True)
panel_letter(fig, ax, "A", dx_mm=-12)
ax = mm_axes(fig, 50, 14, 30, 32)
pools(ax, "corrected_cpm", "Ambient-corrected", False)
panel_letter(fig, ax, "B", dx_mm=-4)

# C: second mouse data set, adipocyte vs endothelial per sample
ax = mm_axes(fig, 95, 14, 20, 32)
style_axes(ax)
p = S[S.n_nuclei >= 10].pivot(index="sample", columns="cell", values="cpm")[["adipocyte", "endothelial"]].dropna()
for _, rr in p.iterrows():
    ax.plot([0, 1], [rr.adipocyte, rr.endothelial], color=PAL["mid"], lw=0.5, zorder=2)
ax.scatter(np.zeros(len(p)), p.adipocyte, s=5, fc=COL["adipocyte"], ec="none", zorder=3)
ax.scatter(np.ones(len(p)), p.endothelial, s=5, fc=COL["endothelial"], ec="none", zorder=3)
symlog(ax, 100)
ax.set_xlim(-0.4, 1.4)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Adipocyte", "Endothelial"], rotation=35, ha="right", rotation_mode="anchor")
ax.set_title("Mouse epididymal", fontsize=6, pad=2)
ax.set_ylabel(f"{gene(GENE[0] + GENE[1:].lower())} CPM per sample")
panel_letter(fig, ax, "C", dx_mm=-11)

# D: ortholog background, human SAT vs mouse ING endothelial-to-adipocyte log2 ratio
ax = mm_axes(fig, 133, 11, 35, 35)
style_axes(ax)
e = O[O.endothelial_expressed]
ax.scatter(e.endothelial_SAT_log2, e.endothelial_ING_log2, s=1.2, fc=PAL["mid"], ec="none", rasterized=True, zorder=2)
g = O[O.hs == GENE].iloc[0]
ax.scatter([g.endothelial_SAT_log2], [g.endothelial_ING_log2], s=14, fc=PAL["magenta"], ec=INK, lw=0.4, zorder=4)
ax.annotate(gene(GENE), (g.endothelial_SAT_log2, g.endothelial_ING_log2), xytext=(4, -6), textcoords="offset points",
            fontsize=6, va="top")
for v in [-2, 2]:
    ax.axvline(v, color=PAL["light"], lw=0.5, zorder=1)
    ax.axhline(v, color=PAL["light"], lw=0.5, zorder=1)
ax.axhline(0, color=PAL["mid2"], lw=0.5, zorder=1)
ax.axvline(0, color=PAL["mid2"], lw=0.5, zorder=1)
# square axes wide enough to show every plotted ortholog (no point falls outside the panel)
lim = float(np.ceil(np.nanmax(np.abs(e[["endothelial_SAT_log2", "endothelial_ING_log2"]].values)))) + 0.5
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_xticks([-10, -5, 0, 5, 10]); ax.set_yticks([-10, -5, 0, 5, 10])
ax.set_xlabel("Human SAT, log2 ratio")
ax.set_ylabel("Mouse ING, log2 ratio")
panel_letter(fig, ax, "D", dx_mm=-10)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
