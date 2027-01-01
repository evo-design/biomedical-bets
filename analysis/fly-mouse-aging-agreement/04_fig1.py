"""Figure 1: genome-wide agreement of brain age effects between datasets within and across species.

Input:  results/agreement.tsv, results/pairs_*.tsv.gz, numbers.json
Output: figures/fig1.{pdf,png}; copied to site/assets/figures/<slug>/fig1.png"""
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from common import HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

A = pd.read_csv(RES / "agreement.tsv", sep="\t").set_index("comparison")
COL = {"fly-mouse": PAL["violet"], "fly-fly": PAL["peach"], "mouse-mouse": PAL["blue"],
       "mouse-human": PAL["dusty_dark"], "human-human": PAL["sage"]}
fig = new_figure(height_mm=120)

# A: Spearman rho for each pair
ax = mm_axes(fig, 46, 64, 38, 50)
style_axes(ax)
rowsA = [("AFCA glia vs Ximerakis", "AFCA glia vs Ximerakis (run)", "fly-mouse"),
         ("AFCA ensheathing glia vs Ximerakis", "AFCA ensheathing glia vs Ximerakis (run)", "fly-mouse"),
         ("Davie glia vs Ximerakis", None, "fly-mouse"),
         ("AFCA vs Davie, glia", "AFCA vs Davie, glia (run)", "fly-fly"),
         ("AFCA vs Davie, neurons", "AFCA vs Davie, neurons (run)", "fly-fly"),
         ("Ximerakis vs Tabula Muris Senis", None, "mouse-mouse"),
         ("Tabula Muris Senis vs Allen", None, "mouse-mouse"),
         ("Ximerakis vs Allen", None, "mouse-mouse"),
         ("Ximerakis vs human discovery", None, "mouse-human"),
         ("PsychAD-A vs PsychAD-B", None, "human-human"),
         ("Held-out vs discovery", None, "human-human")]
LAB = {"AFCA glia vs Ximerakis": "AFCA glia vs Ximerakis OLG",
       "AFCA ensheathing glia vs Ximerakis": "AFCA ensheathing glia vs Ximerakis OLG",
       "Davie glia vs Ximerakis": "Davie glia vs Ximerakis OLG",
       "Ximerakis vs human discovery": "Ximerakis vs human cohorts (OLG)",
       "PsychAD-A vs PsychAD-B": "PsychAD-A vs PsychAD-B (OLG)",
       "Held-out vs discovery": "Held-out vs discovery human (OLG)",
       "Ximerakis vs Tabula Muris Senis": "Ximerakis vs Tabula Muris Senis",
       "Tabula Muris Senis vs Allen": "Tabula Muris Senis vs Allen",
       "Ximerakis vs Allen": "Ximerakis vs Allen"}
for i, (k, krun, grp) in enumerate(rowsA):
    ax.scatter(A.rho[k], i, s=14, color=COL[grp], zorder=3, lw=0)
    if krun:
        # unfilled and slightly larger, so a run-adjusted value that coincides with the filled one rings it
        ax.scatter(A.rho[krun], i, s=30, facecolor="none", edgecolor=COL[grp], lw=0.7, zorder=4)
ax.set_yticks(range(len(rowsA)))
ax.set_yticklabels([LAB.get(k, k) for k, _, _ in rowsA], fontsize=5.5)
ax.invert_yaxis()
ax.axvline(0, color=PAL["ink"], lw=0.5)
for y in (2.5, 4.5, 7.5, 8.5):
    ax.axhline(y, color=PAL["light"], lw=0.5)
ax.set_xlim(-0.15, 0.6)
ax.set_xlabel("Agreement of age effects (Spearman ρ)")
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.5, color=COL[g], label=g.replace("-", " vs "))
                   for g in COL] +
          [Line2D([], [], ls="", marker="o", ms=3.5, mfc="white", mec=PAL["ink2"], label="fly, run-adjusted")],
          loc="upper right", fontsize=5, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "A", dx_mm=-44)

# B: genes significant in both datasets that agree in sign
ax = mm_axes(fig, 124, 64, 33, 50)
style_axes(ax)
rowsC = [("Ximerakis vs Allen", "Ximerakis vs Allen"), ("PsychAD-A vs PsychAD-B", "PsychAD-A vs B (OLG)"),
         ("Tabula Muris Senis vs Allen", "Tabula Muris Senis vs Allen"),
         ("Ximerakis vs Tabula Muris Senis", "Ximerakis vs Tabula Muris Senis"),
         ("Ximerakis vs human discovery", "Ximerakis vs human (OLG)"),
         ("AFCA glia vs Ximerakis", "AFCA glia vs Ximerakis"),
         ("AFCA ensheathing glia vs Ximerakis", "AFCA ensheathing vs Ximerakis")]
for i, (k, _) in enumerate(rowsC):
    f = A.same_sign[k] / A.both_fdr10[k]
    ax.barh(i, f, height=0.65, color=COL[A.group[k]])
    ax.text(1.02, i, f"{A.same_sign[k]}/{A.both_fdr10[k]}", va="center", fontsize=5.5)
ax.set_yticks(range(len(rowsC)))
ax.set_yticklabels([lab for _, lab in rowsC], fontsize=5.5)
ax.invert_yaxis()
ax.axvline(0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xlabel("Same sign, genes FDR < 0.1 in both")
panel_letter(fig, ax, "B", dx_mm=-36)

# C: PsychAD-A vs PsychAD-B by cell class
ax = mm_axes(fig, 22, 11, 22, 38)
style_axes(ax)
cls = [("PsychAD-A vs PsychAD-B NEU", "Neurons"), ("PsychAD-A vs PsychAD-B OPC", "OPCs"),
       ("PsychAD-A vs PsychAD-B AST", "Astrocytes"), ("PsychAD-A vs PsychAD-B MG", "Microglia"),
       ("PsychAD-A vs PsychAD-B EC", "Endothelial"), ("PsychAD-A vs PsychAD-B", "Oligodendrocytes")]
ax.barh(range(len(cls)), [A.rho[k] for k, _ in cls], height=0.65,
        color=[PAL["sage"] if lab_ == "Oligodendrocytes" else PAL["sage_light"] for _, lab_ in cls])
ax.set_yticks(range(len(cls)))
ax.set_yticklabels([lab_ for _, lab_ in cls], fontsize=5.5)
ax.invert_yaxis()
ax.set_xlim(0, 0.6)
ax.set_xlabel("PsychAD-A vs B (ρ)")
panel_letter(fig, ax, "C", dx_mm=-20)


# D-F: gene-level scatter
def scatter(x_mm, f, ylab, letter, key, swap=False):
    d = pd.read_csv(RES / f"pairs_{f}.tsv.gz", sep="\t")
    if swap:   # put the Ximerakis t on the x axis
        d = d.rename(columns={"t_a": "t_b", "t_b": "t_a"})
    ax = mm_axes(fig, x_mm, 11, 26, 38)
    style_axes(ax)
    lim = np.percentile(np.abs(np.r_[d.t_a, d.t_b]), 99.8)
    off = ((d.t_a.abs() > lim) | (d.t_b.abs() > lim)).values
    ax.scatter(d.t_a[~off], d.t_b[~off], s=1, lw=0, color=COL[A.group[key]], alpha=0.35, rasterized=True)
    # genes beyond the axis range (|t| above the 99.8th percentile of both axes pooled) are drawn at its edge as open circles
    ax.scatter(d.t_a[off].clip(-lim, lim), d.t_b[off].clip(-lim, lim), s=3, lw=0.4, facecolors="none",
               edgecolors=COL[A.group[key]], clip_on=False, zorder=3)
    print(f"{letter}: {int(off.sum())} of {len(d)} genes beyond the axis range, drawn at the edge")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.axhline(0, color=PAL["mid"], lw=0.4)
    ax.axvline(0, color=PAL["mid"], lw=0.4)
    ax.text(0.04, 0.97, f"ρ = {A.rho[key]:.2f}".replace("-", "−") + f"\n{A.n_genes[key]:,} genes",
            transform=ax.transAxes, va="top", fontsize=5.5)
    ax.set_xlabel("Ximerakis OLG age t")
    ax.set_ylabel(ylab)
    panel_letter(fig, ax, letter, dx_mm=-9)


scatter(59, "xim_tms", "Tabula Muris Senis OLG age t", "D", "Ximerakis vs Tabula Muris Senis")
scatter(99, "xim_allen", "Allen OLG age t", "E", "Ximerakis vs Allen")
scatter(139, "afca_xim", "AFCA glia age t (ortholog)", "F", "AFCA glia vs Ximerakis", swap=True)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
print("fig1 written")
