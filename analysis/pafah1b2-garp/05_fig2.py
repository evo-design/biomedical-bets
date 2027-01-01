#!/usr/bin/env python3
"""Figure 2: how PAFAH1B2 compares with the suppressors the source paper names, and two limits on translation.

Reads results/ and numbers.json only. Writes figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/pafah1b2-garp/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "pafah1b2-garp"
N = json.loads((HERE / "numbers.json").read_text())["02_analysis"]
MAG, GREY = PAL["magenta"], PAL["mid"]
CLS = {"cholesterol": PAL["blue"], "sphingolipid": PAL["violet_mid"]}
rng = np.random.default_rng(1)

fig = new_figure(height_mm=64)

# ---------------------------------------------------------------- (A) suppression scores: named suppressors vs PAFAH1B2
named = pd.read_csv(RES / "named_suppressors.tsv", sep="\t")
rep = pd.read_csv(RES / "garp_screens_s4.tsv", sep="\t")
ax = mm_axes(fig, 12, 11, 40, 47)
style_axes(ax)
for i, q in enumerate(("VPS52", "VPS54")):
    nq = named[named["query"] == q]
    x = i - 0.15 + rng.uniform(-0.1, 0.1, len(nq))
    ax.scatter(x, nq.s17_score, s=12, c=[CLS[c] for c in nq["class"]], edgecolor="white", lw=0.3, zorder=3)
    ax.scatter([i + 0.22], [N[f"suppression_pafah1b2_{q}"]], s=20, color=MAG, edgecolor="white", lw=0.3, zorder=4)
others = rep[(rep.gene == "PAFAH1B2") & (rep["query"] == "VPS52") & (rep.screen != "VPS52_241_rich")]
ax.scatter(np.full(len(others), 0.22) + rng.uniform(-0.05, 0.05, len(others)), others.suppression, s=12,
           facecolor="white", edgecolor=MAG, lw=0.7, zorder=3)
ax.axhline(0.5, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xticks([0, 1])
ax.set_xticklabels([gene("VPS52"), gene("VPS54")])
ax.set_xlim(-0.55, 1.55)
ax.set_ylim(0, 2.2)
ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
ax.set_ylabel("Suppression score")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=CLS["cholesterol"], ms=3.5, label="Cholesterol synthesis"),
                   Line2D([], [], marker="o", ls="", color=CLS["sphingolipid"], ms=3.5, label="Sphingolipid"),
                   Line2D([], [], marker="o", ls="", color=MAG, ms=3.8, label=gene("PAFAH1B2"))],
          loc="upper center", fontsize=6, handletextpad=0.2, ncol=1)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- (B) lipid enzymes in the GARP screens
ax = mm_axes(fig, 65, 11, 50, 47)
style_axes(ax)
LIP = [("SPTLC1", PAL["peach"]), ("SPTLC2", PAL["peach"]), ("ETNK1", PAL["sage"]), ("SELENOI", PAL["sage"]),
       ("PCYT1A", PAL["dusty"]), ("CHKA", PAL["dusty"])]
for i, (g, col) in enumerate(LIP):
    r52 = rep[(rep.gene == g) & (rep["query"] == "VPS52")]
    r54 = rep[(rep.gene == g) & (rep["query"] == "VPS54")]
    ax.scatter(i - 0.12 + rng.uniform(-0.08, 0.08, len(r52)), r52.qgi, s=12, color=col, edgecolor="white", lw=0.3,
               zorder=3)
    ax.scatter([i + 0.22], r54.qgi, s=12, marker="s", facecolor="white", edgecolor=col, lw=0.8, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xticks(range(len(LIP)))
ax.set_xticklabels([gene(g) for g, _ in LIP], rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(LIP) - 0.4)
ax.set_ylim(-2.1, 1.75)
ax.set_ylabel("qGI score")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=PAL["ink2"], ms=3.5, label=gene("VPS52") + " screens"),
                   Line2D([], [], marker="s", ls="", mfc="white", mec=PAL["ink2"], ms=3.5,
                          label=gene("VPS54") + " screen")],
          loc="lower right", fontsize=6, handletextpad=0.2)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- (C) DepMap co-dependency with GARP genes
cod = pd.read_csv(RES / "depmap_codependency.tsv", sep="\t")
ax = mm_axes(fig, 129, 15, 41, 43)
style_axes(ax)
# every comparator computed in step 02 (the genes ranked above PAFAH1B2 in the main VPS52 screen), in rank order
GEN = ["PAFAH1B2"] + N["vps52_top_genes_above_pafah1b2"]
for i, g in enumerate(GEN):
    r = cod[cod.gene == g]
    col = MAG if g == "PAFAH1B2" else GREY
    ax.scatter(i + rng.uniform(-0.12, 0.12, len(r)), r.r, s=12, color=col, edgecolor="white", lw=0.3, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xticks(range(len(GEN)))
ax.set_xticklabels([gene(g) for g in GEN], rotation=90, ha="center", fontsize=5.5)
ax.set_xlim(-0.6, len(GEN) - 0.4)
ax.set_ylim(-0.1, 0.27)
ax.set_ylabel("Correlation with GARP genes")
panel_letter(fig, ax, "C", dx_mm=-11)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
