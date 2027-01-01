#!/usr/bin/env python3
"""Figure 1: ACSF3 knockout suppresses three ATP synthase knockouts in HAP1 genetic-interaction screens.

Reads results/ (step 01) only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "acsf3-atp-synthase"
CV = ["ATP5L", "ATP5J", "ATPAF2"]
MAG, BLUE, VIO, GREY = PAL["magenta"], PAL["blue"], PAL["violet_mid"], PAL["mid"]

prof = pd.read_csv(RES / "acsf3_profile.tsv", sep="\t")
cen = pd.read_csv(RES / "centroid_correction.tsv", sep="\t")
allg = pd.read_csv(RES / "mean_cv_qgi_all_genes.tsv", sep="\t")
top = pd.read_csv(RES / "tolerable_suppressors_top40.tsv", sep="\t")
import json  # noqa: E402
n1 = json.loads((RES / "numbers_01.json").read_text())
cost_rich = abs(n1["acsf3_smf_rich"])

fig = new_figure(height_mm=110)

# ---------------------------------------------------------------- (A) schematic
ax = mm_axes(fig, 1, 56, 50, 50)
ax.set_xlim(0, 50)
ax.set_ylim(0, 50)
ax.axis("off")


def arrow(x0, y0, x1, y1, color=INK, lw=0.7, style="-|>", ls="-"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=6, color=color, lw=lw,
                                 linestyle=ls, shrinkA=0, shrinkB=0))


ax.add_patch(Ellipse((25, 27), 48, 34, fc=PAL["faint"], ec=PAL["ink2"], lw=0.6))
ax.text(13.5, 37.0, "Malonate", ha="center", va="center", fontsize=6.5)
arrow(13.5, 35.0, 13.5, 20.6)
ax.text(14.0, 18.6, "Malonyl-CoA", ha="center", va="center", fontsize=6.5)
ax.text(15.6, 27.8, "ACSF3", ha="left", va="center", fontsize=6.5)
ax.plot([11.4, 15.6], [25.7, 29.9], color=MAG, lw=1.2, solid_capstyle="round")
ax.plot([11.4, 15.6], [29.9, 25.7], color=MAG, lw=1.2, solid_capstyle="round")
# succinate dehydrogenase (complex II) and ATP synthase (complex V)
ax.add_patch(FancyBboxPatch((27.5, 33.2), 5.5, 4.6, boxstyle="round,pad=0.3", fc=PAL["light"], ec=PAL["ink2"], lw=0.5))
ax.text(30.25, 35.5, "II", ha="center", va="center", fontsize=6.5)
ax.plot([18.8, 26.6], [37.0, 35.8], color=PAL["ink2"], lw=0.6, ls=(0, (2, 1.4)))
ax.plot([26.6, 26.6], [34.6, 37.0], color=PAL["ink2"], lw=0.8)
ax.add_patch(FancyBboxPatch((34.2, 24.6), 5.5, 4.6, boxstyle="round,pad=0.3", fc="white", ec=MAG, lw=0.8,
                            ls=(0, (2, 1.2))))
ax.text(36.95, 26.9, "V", ha="center", va="center", fontsize=6.5)
ax.text(36.6, 22.0, "ATP synthase\nknockout", ha="center", va="top", fontsize=6, linespacing=1.1)
ax.text(25, 5.5, "HAP1 cells in glucose", ha="center", va="center", fontsize=6.5)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)

# ---------------------------------------------------------------- (B) ACSF3 qGI in 222 query screens, ranked
ax = mm_axes(fig, 62, 62, 50, 40)
style_axes(ax)
p = prof.sort_values("rank_desc")
sig = p["fdr"] < 0.05
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axhline(cost_rich, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.scatter(p.loc[~sig, "rank_desc"], p.loc[~sig, "qgi"], s=4, color=PAL["mid2"], lw=0, zorder=2)
ax.scatter(p.loc[sig, "rank_desc"], p.loc[sig, "qgi"], s=7, color=PAL["ink2"], lw=0, zorder=3)
cvp = p[p["query"].isin(CV)]
ax.scatter(cvp["rank_desc"], cvp["qgi"], s=16, color=MAG, lw=0, zorder=4)
lab = {"ATP5L": (22, 1.42), "ATP5J": (24, 1.14), "PC": (24, 0.93), "ATPAF2": (28, 0.73), "TMEM126A": (30, 0.50)}
for qn, (x, y) in lab.items():
    r = p[p["query"] == qn].iloc[0]
    ax.annotate(gene(qn), xy=(r["rank_desc"], r["qgi"]), xytext=(x, y), fontsize=6, va="center", ha="left",
                arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.4, shrinkA=0, shrinkB=1.5))
ax.set_xlim(-6, 228)
ax.set_xticks([1, 50, 100, 150, 200])
ax.set_ylim(-1.0, 1.6)
ax.set_xlabel("Query screens, ranked")
ax.set_ylabel(f"{gene('ACSF3')} interaction (qGI)")
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------------------------------------------------------- (C) ACSF3 knockout log2 fold change in each background
ax = mm_axes(fig, 141, 62, 28, 40)
style_axes(ax)
rows = [("Wild type", n1["acsf3_smf_rich"], GREY)] + \
       [(gene(q) + " knockout", float(prof.loc[prof["query"] == q, "lfc_in_query"].iloc[0]), MAG) for q in CV]
ys = np.arange(len(rows))[::-1]
ax.axvline(0, color=PAL["ink2"], lw=0.5)
for y, (name, v, c) in zip(ys, rows):
    ax.plot([0, v], [y, y], color=c, lw=1.2, solid_capstyle="butt", zorder=2)
    ax.scatter([v], [y], s=18, color=c, lw=0, zorder=3)
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.5, 0.85)
ax.set_xticks([-0.4, 0, 0.4, 0.8])
ax.set_xlabel(f"{gene('ACSF3')} knockout\nlog$_2$ fold change", linespacing=1.1)
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "C", dx_mm=-23)

# ---------------------------------------------------------------- (D) centroid correction
ax = mm_axes(fig, 14, 11, 66, 38)
style_axes(ax)
qs = CV + ["PC", "TMEM126A", "MPV17"]
x = np.arange(len(qs))
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axhline(cost_rich, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=0)
for i, qn in enumerate(qs):
    c1 = cen[(cen["query"] == qn) & (cen["centroid"] == "Centroid 1 signature")].iloc[0]
    c2 = cen[(cen["query"] == qn) & (cen["centroid"] == "Centroid 2 signature")].iloc[0]
    col = MAG if qn in CV else BLUE
    ax.plot([i - 0.22, i, i + 0.22], [c1["qgi_corrected"], c1["qgi_published"], c2["qgi_corrected"]],
            color=PAL["mid"], lw=0.5, zorder=1)
    ax.scatter([i], [c1["qgi_published"]], s=18, facecolor="white", edgecolor=col, lw=0.8, zorder=3)
    ax.scatter([i - 0.22], [c1["qgi_corrected"]], s=14, marker="s", color=col, lw=0, zorder=3)
    ax.scatter([i + 0.22], [c2["qgi_corrected"]], s=18, marker="D", color=col, lw=0, alpha=0.6, zorder=3)
ax.set_xticks(x)
ax.set_xticklabels([gene(q) for q in qs])
ax.set_xlim(-0.6, len(qs) - 0.4)
ax.set_ylim(-0.15, 1.55)
ax.set_ylabel(f"{gene('ACSF3')} qGI")
handles = [Line2D([], [], ls="", marker="s", ms=3.5, color=PAL["ink2"], label="Centroid 1 removed"),
           Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=PAL["ink2"], mew=0.8, label="As published"),
           Line2D([], [], ls="", marker="D", ms=3.5, color=PAL["ink2"], alpha=0.6, label="Centroid 2 removed")]
ax.legend(handles=handles, loc="upper right", ncol=1, fontsize=6, handletextpad=0.3, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-12)

# ---------------------------------------------------------------- (E) tolerable suppressors
ax = mm_axes(fig, 101, 11, 68, 38)
style_axes(ax)
mild = allg[(allg["smf_min"] > -0.5) & ~allg["essential"]]
ax.scatter(mild["smf_min"], mild["mean_cv_qgi"], s=1.2, color=PAL["mid2"], lw=0, rasterized=True, zorder=1)
above = top[top["rank"] < int(top.loc[top["symbol"] == "ACSF3", "rank"].iloc[0])]
ax.scatter(above["smf_min"], above["mean_cv_qgi"], s=8, color=PAL["ink2"], lw=0, zorder=3)
a = top[top["symbol"] == "ACSF3"].iloc[0]
ax.scatter([a["smf_min"]], [a["mean_cv_qgi"]], s=20, color=MAG, lw=0, zorder=4)
ax.annotate(gene("ACSF3"), xy=(a["smf_min"], a["mean_cv_qgi"]), xytext=(-0.30, 0.80), fontsize=6, ha="left",
            va="center", arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.4, shrinkA=0, shrinkB=2))
ax.set_xlim(-0.52, float(mild["smf_min"].max()) + 0.05)
ax.set_ylim(float(mild["mean_cv_qgi"].min()) - 0.05, 1.75)
ax.set_xlabel("Wild-type fitness of the knockout (log$_2$ fold change)")
ax.set_ylabel("Mean qGI, three ATP synthase screens")
panel_letter(fig, ax, "E", dx_mm=-14)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
