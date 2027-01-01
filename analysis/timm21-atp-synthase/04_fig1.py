#!/usr/bin/env python3
"""Figure 1: in HAP1 genetic-interaction screens, TIMM21 loss alleviates ATP synthase subunit knockouts.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

SLUG = "timm21-atp-synthase"
HERE = Path(__file__).resolve().parent
R = HERE / "results"
NUM = json.load(open(HERE / "numbers.json"))["analysis (02_analysis.py)"]
SITE = HERE.parents[1] / "site/assets/figures" / SLUG
SITE.mkdir(parents=True, exist_ok=True)
(HERE / "figures").mkdir(exist_ok=True)

# current HGNC names for the two ATP synthase subunits (the screen files use ATP5L and ATP5J)
NAME = {"ATP5L": "ATP5MG", "ATP5J": "ATP5PF"}
MAG, BLUE, VIOLET = PAL["magenta"], PAL["blue"], PAL["violet"]
GREY, LGREY = PAL["mid"], PAL["light"]

fig = new_figure(height_mm=108)   # room above panels B and C for their letters

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 2, 56, 54, 44)
ax.set_xlim(0, 54); ax.set_ylim(0, 44); ax.axis("off")
ax.add_patch(Rectangle((0.5, 20), 53, 4, facecolor=PAL["faint"], edgecolor=PAL["mid"], lw=0.5))  # inner membrane
ax.text(53.5, 42.5, "Intermembrane space", fontsize=5.5, ha="right", va="top")
ax.text(53.5, 1.0, "Matrix", fontsize=5.5, ha="right", va="bottom")


def box(x, y, w, h, label, fc, ec=None, fs=6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=0.9", facecolor=fc,
                                edgecolor=ec or fc, lw=0.6))
    ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=fs)


def arrow(x0, x1, yy):
    ax.annotate("", xy=(x1, yy), xytext=(x0, yy),
                arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK, shrinkA=0, shrinkB=0))


box(1.5, 18.5, 7.5, 7, "TIM23", PAL["blue_light"])
box(5.5, 28.5, 9.5, 5, "TIMM21", PAL["magenta_light"], MAG)
box(18.5, 18.5, 10, 7, "MITRAC", PAL["violet_light"])
box(33, 18.5, 8, 7, "I, III, IV", PAL["violet_light"], fs=5.5)
box(45, 18.5, 7.5, 7, "V", PAL["blue_light"])
arrow(9.3, 18.2, 22); arrow(28.8, 32.7, 22)
ax.plot([10.25, 10.25], [28.2, 25.8], color=MAG, lw=0.6)
ax.plot([15.3, 20.5], [31, 25.8], color=MAG, lw=0.6)
ax.text(10.25, 37.5, "Import adaptor that also joins\nnew subunits to assembly", fontsize=5.5, ha="left",
        va="center")
ax.text(5.25, 15.5, "Protein\nimport", fontsize=5.5, ha="center", va="top")
ax.text(23.5, 15.5, "Assembly\nintermediates", fontsize=5.5, ha="center", va="top")
ax.text(37, 15.5, "Respiratory\nchain", fontsize=5.5, ha="center", va="top")
ax.text(48.75, 15.5, "ATP synthase\n(" + NAME["ATP5L"] + ",\n" + NAME["ATP5J"] + ")", fontsize=5.5,
        ha="center", va="top")
panel_letter(fig, ax, "A", dx_mm=0.5, dy_mm=-1.0)

# ------------------------------------------------------------------ B: TIMM21 with the 19 mitochondrial queries
t = pd.read_csv(R / "timm21_mito19.tsv", sep="\t").sort_values("qgi")
ax = mm_axes(fig, 72, 58, 32, 42); style_axes(ax)
y = np.arange(len(t))
col = [MAG if s else GREY for s in t["significant"]]
ax.hlines(y, 0, t["qgi"], color=col, lw=1.0)
ax.scatter(t["qgi"], y, s=10, color=col, zorder=3, linewidths=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(y)
ax.set_yticklabels([gene(NAME.get(q, q)) for q in t["query"]], fontsize=5.5)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.7, len(t) - 0.3)
ax.set_xlim(-0.6, 1.9); ax.set_xticks([-0.5, 0, 0.5, 1.0, 1.5])
ax.set_xlabel(f"{gene('TIMM21')} interaction score (qGI)")
panel_letter(fig, ax, "B", dx_mm=-16)

# ------------------------------------------------------------------ C: ATP5L vs ATP5J qGI, all genes
h = pd.read_csv(R / "hap1_genes.tsv.gz", sep="\t", index_col="entrez")
ax = mm_axes(fig, 121, 58, 46, 42); style_axes(ax)
o = h[~h["mitocarta"]]; m = h[h["mitocarta"]]
ax.scatter(o["qgi_ATP5L"], o["qgi_ATP5J"], s=1.2, color=LGREY, linewidths=0, rasterized=True, label="Other genes")
ax.scatter(m["qgi_ATP5L"], m["qgi_ATP5J"], s=2.5, color=BLUE, linewidths=0, rasterized=True, label="Mitochondrial")
tm = h[h["symbol"] == "TIMM21"].iloc[0]; cx = h[h["symbol"] == "COX14"].iloc[0]
ax.scatter([cx["qgi_ATP5L"]], [cx["qgi_ATP5J"]], s=16, color=PAL["blue_dark"], edgecolors="white", linewidths=0.5,
           zorder=4)
ax.scatter([tm["qgi_ATP5L"]], [tm["qgi_ATP5J"]], s=22, color=MAG, edgecolors="white", linewidths=0.6, zorder=5)
ax.annotate(gene("TIMM21"), (tm["qgi_ATP5L"], tm["qgi_ATP5J"]), xytext=(-2.2, 1.55), fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
ax.annotate(gene("COX14"), (cx["qgi_ATP5L"], cx["qgi_ATP5J"]), xytext=(1.9, -1.4), fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
ax.axhline(0, color=PAL["mid"], lw=0.4, zorder=0); ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_xlim(-3.2, 2.6); ax.set_ylim(-3.2, 2.6)
ax.set_xticks([-3, -2, -1, 0, 1, 2]); ax.set_yticks([-3, -2, -1, 0, 1, 2])
ax.set_xlabel(f"qGI in {gene(NAME['ATP5L'])} knockout cells")
ax.set_ylabel(f"qGI in {gene(NAME['ATP5J'])} knockout cells")
ax.legend(loc="lower right", markerscale=3, handletextpad=0.2, borderaxespad=0.0, fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-9)

# ------------------------------------------------------------------ D: estimated fitness, single and double mutants
f = pd.read_csv(R / "timm21_double_mutant_fitness.tsv", sep="\t")
f = f[f["medium"] == "rich"].set_index("query").loc[["ATP5L", "ATP5J", "NDUFA2"]]
ax = mm_axes(fig, 12, 9, 48, 36); style_axes(ax)
w = 0.19
spec = [("smf_timm21", f"{gene('TIMM21')} knockout", PAL["mid2"], None),
        ("smf_query", "Query knockout", PAL["ink2"], None),
        ("expected_double", "Double, expected", "white", INK),
        ("double", "Double, estimated", MAG, None)]
for i, (c, lab, fc, ec) in enumerate(spec):
    xs = np.arange(len(f)) + (i - 1.5) * (w + 0.02)
    ax.bar(xs, f[c], width=w, color=fc, edgecolor=ec if ec else fc, lw=0.5, label=lab)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(np.arange(len(f)))
ax.set_xticklabels([gene(NAME.get(q, q)) for q in f.index])
ax.tick_params(axis="x", length=0)
ax.set_ylabel("Fitness (log2 fold change)")
ax.set_ylim(-1.9, 1.6); ax.set_yticks([-1.5, -1, -0.5, 0, 0.5, 1.0])
ax.legend(loc="upper right", ncol=2, fontsize=5.5, columnspacing=0.8, borderaxespad=0.0, bbox_to_anchor=(1.0, 1.06))
panel_letter(fig, ax, "D", dx_mm=-10)

# ------------------------------------------------------------------ E: 19-query mean against single-mutant fitness
ax = mm_axes(fig, 74, 9, 40, 36); style_axes(ax)
ax.scatter(h["smf_minimal"], h["mean19"], s=1.2, color=LGREY, linewidths=0, rasterized=True)
ax.scatter([tm["smf_minimal"]], [tm["mean19"]], s=22, color=MAG, edgecolors="white", linewidths=0.6, zorder=5)
ax.annotate(gene("TIMM21"), (tm["smf_minimal"], tm["mean19"]), xytext=(-2.9, 0.33), fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
ax.axhline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_xlim(-4.2, 1.2); ax.set_ylim(-0.75, 0.45)
ax.set_xticks([-4, -3, -2, -1, 0, 1]); ax.set_yticks([-0.6, -0.4, -0.2, 0, 0.2, 0.4])
ax.set_xlabel("Single-mutant fitness in HAP1")
ax.set_ylabel("Mean qGI, 19 mitochondrial queries")
panel_letter(fig, ax, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: random sets of 19 other queries
p = pd.read_csv(R / "timm21_random_query_sets.tsv", sep="\t")["mean_qgi"]
ax = mm_axes(fig, 128, 9, 39, 36); style_axes(ax)
bins = np.arange(-0.2, 0.27, 0.01)
ax.hist(p, bins=bins, color=PAL["mid2"], edgecolor="white", lw=0.3)
obs = NUM["timm21_mean19"]
ax.axvline(obs, color=MAG, lw=1.2)
ax.text(obs - 0.008, ax.get_ylim()[1] * 0.97, "19 mitochondrial\nqueries", ha="right", va="top", fontsize=5.5)
ax.set_xlim(-0.2, 0.27); ax.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
ax.set_xlabel(f"Mean {gene('TIMM21')} qGI, 19 queries")
ax.set_ylabel("Random sets of other queries")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(HERE / "figures/fig1"))
shutil.copyfile(HERE / "figures/fig1.png", SITE / "fig1.png")
print("wrote figures/fig1 and", SITE / "fig1.png")
