#!/usr/bin/env python3
"""Figure 2: the suppression is shared with many mitochondrial genes and does not extend to drug inhibition of
complex V in K562 cells.

Reads results/ (step 01) only. Writes figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "acsf3-atp-synthase"
MAG, BLUE, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]
n1 = json.loads((RES / "numbers_01.json").read_text())

top = pd.read_csv(RES / "atp5l_top100.tsv", sep="\t")
cmp_ = pd.read_csv(RES / "mechanism_comparators.tsv", sep="\t")
to = pd.read_csv(RES / "to2019_k562.tsv", sep="\t")
bg = pd.read_csv(RES / "background_enrichment_similar_fitness.tsv", sep="\t")

fig = new_figure(height_mm=58)

# ---------------------------------------------------------------- (A) top 100 suppressors of ATP5L loss
ax = mm_axes(fig, 11, 11, 39, 42)
style_axes(ax)
col = np.where(top["symbol"] == "ACSF3", MAG, np.where(top["mitocarta"], GREY, BLUE))
ax.bar(top["rank"], top["qgi"], width=0.85, color=col, lw=0)
a = top[top["symbol"] == "ACSF3"].iloc[0]
ax.annotate(gene("ACSF3"), xy=(a["rank"], a["qgi"]), xytext=(a["rank"] + 9, a["qgi"] + 0.42), fontsize=6,
            ha="left", va="center", arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.4, shrinkA=0, shrinkB=1))
ax.set_xlim(0, 101)
ax.set_xticks([1, 25, 50, 75, 100])
ax.set_ylim(0, 2.3)
ax.set_xlabel(f"Rank in the {gene('ATP5L')} screen")
ax.set_ylabel("qGI")
ax.legend(handles=[Patch(color=GREY, label="MitoCarta3.0"), Patch(color=BLUE, label="Other")], loc="upper right",
          fontsize=6, handlelength=0.8)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- (B) mechanism comparators
ax = mm_axes(fig, 64, 11, 30, 42)
style_axes(ax)
genes = ["ACSF3", "SDHA", "SDHB", "SDHC", "SDHD", "MCAT", "OXSM", "MECR"]
mk = {"ATP5L": "o", "ATP5J": "s", "ATPAF2": "^"}
ys = np.arange(len(genes))[::-1]
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
for y, g in zip(ys, genes):
    r = cmp_[cmp_["gene"] == g].iloc[0]
    c = MAG if g == "ACSF3" else (PAL["ink2"] if g.startswith("SDH") else BLUE)
    for k, (qn, m) in enumerate(mk.items()):
        filled = r[f"fdr_{qn}"] < 0.05
        ax.scatter([r[f"qgi_{qn}"]], [y + (k - 1) * 0.22], marker=m, s=12,
                   facecolor=c if filled else "white", edgecolor=c, lw=0.7, zorder=3)
ax.set_yticks(ys)
ax.set_yticklabels([gene(g) for g in genes])
ax.set_ylim(-0.6, len(genes) - 0.4)
ax.set_xlim(-0.35, 1.5)
ax.set_xticks([0, 0.5, 1.0, 1.5])
ax.set_xlabel("qGI")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.legend(handles=[Line2D([], [], ls="", marker=m, ms=3.5, mfc=PAL["ink2"], mec=PAL["ink2"], label=gene(q))
                   for q, m in mk.items()], loc="lower right", fontsize=6, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- (C) K562 drug screens (To et al. 2019)
ax = mm_axes(fig, 121, 11, 23, 42)
style_axes(ax)
order = ["Oligomycin", "Antimycin + oligomycin", "Antimycin", "Piericidin", "Metformin", "Chloramphenicol",
         "Ethidium bromide"]
t = to.set_index("drug").loc[order]
ys = np.arange(len(order))[::-1]
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
ax.axvline(n1["to_threshold_hi"], color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=0)
for y, (_, r) in zip(ys, t.iterrows()):
    ax.plot([r["acsf3_z"], r["ci_median_z"]], [y, y], color=PAL["light"], lw=0.8, zorder=1)
    ax.scatter([r["ci_median_z"]], [y], marker="s", s=12, color=BLUE, lw=0, zorder=3)
    ax.scatter([r["acsf3_z"]], [y], s=14, color=MAG, lw=0, zorder=4)
ax.set_yticks(ys)
ax.set_yticklabels(order)
ax.set_ylim(-1.5, len(order) - 0.4)
ax.set_xlim(-0.8, 5.4)
ax.set_xticks([0, 2, 4])
ax.set_xlabel("Buffering z score")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.5, color=MAG, label=gene("ACSF3")),
                   Line2D([], [], ls="", marker="s", ms=3.2, color=BLUE, label="Complex I")],
          loc="lower center", ncol=2, fontsize=6, handletextpad=0.1, columnspacing=0.6, borderaxespad=0.0)
panel_letter(fig, ax, "C", dx_mm=-26)

# ---------------------------------------------------------------- (D) how often ACSF3 is enriched in a background
ax = mm_axes(fig, 152, 11, 18, 42)
style_axes(ax)
CAP = 60   # counts above this are pooled in the last bar
vals = np.minimum(bg["n_backgrounds_enriched"].to_numpy(), CAP)
bins = np.arange(-0.5, CAP + 2.5, 3)
ax.hist(vals, bins=bins, color=GREY, lw=0)
ax.axvline(n1["acsf3_n_bg_enriched"], color=MAG, lw=1.0)
ax.set_xlim(-1, CAP + 3)
ax.set_xticks([0, 20, 40, 60])
ax.set_xticklabels(["0", "20", "40", "60+"])
ax.set_xlabel("Backgrounds with\nknockout enriched", linespacing=1.1)
ax.set_ylabel("Genes")
ymax = ax.get_ylim()[1]
ax.text(n1["acsf3_n_bg_enriched"] + 2, ymax * 0.92, gene("ACSF3"), fontsize=6, ha="left", va="top")
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
