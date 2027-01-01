#!/usr/bin/env python3
"""Figure 2: what the labels change. Reads results/ only; writes figures/fig2.{pdf,png} and the site copy."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "lupus-neutrophil-series" / "fig2.png"
PAPER_DEGS = 7  # source paper, adult SLE vs adult controls (edgeR, FDR < 0.05); cited on the page

de = pd.read_csv(RES / "de_summary.tsv", sep="\t").set_index("comparison")
gi = pd.read_csv(RES / "fig2_ifn_genes.tsv", sep="\t")
C3 = ["GSE293224_adult_title", "GSE293224_adult_char", "GSE293224_adult_char_country"]
COL = {C3[0]: PAL["blue"], C3[1]: PAL["mid"], C3[2]: PAL["magenta"]}
LAB = ["Titles", "Corrected", "Corrected\n+ country"]

fig = new_figure(height_mm=62)
y0, h = 12, 42

# ------------------------------------------------------------------ A: per-gene Wald statistics, IFN-alpha/beta set
ax = mm_axes(fig, 12, y0, 40, h)
style_axes(ax)
rng = np.random.default_rng(0)
for i, c in enumerate(C3):
    s = gi[gi.comparison == c].stat.to_numpy()
    x = i + rng.uniform(-0.22, 0.22, len(s))
    ax.scatter(x, s, s=4, color=COL[c], lw=0, alpha=0.85, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [np.median(s)] * 2, color=INK, lw=1.0, zorder=4)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xticks(range(3))
ax.set_xticklabels(LAB)
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Wald statistic, SLE vs control")
panel_letter(fig, ax, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: activation z, IFN-alpha/beta and autophagy
ax = mm_axes(fig, 62, y0, 34, h)
style_axes(ax)
for j, (k, name) in enumerate((("IFNab", "IFN-α/β"), ("autophagy", "Autophagy"))):
    for i, c in enumerate(C3):
        ax.bar(j * 3.6 + i, de.loc[c, f"{k}_z"], width=0.8, color=COL[c], lw=0)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks([1, 4.6])
ax.set_xticklabels(["IFN-α/β", "Autophagy"])
ax.tick_params(axis="x", length=0)
ax.set_ylabel("Activation z")
ax.set_xlim(-0.8, 7.4)
ax.set_ylim(-2.3, 5.6)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=COL[c], lw=0, label=l.replace("\n", " ")) for c, l in zip(C3, LAB)], loc="upper right",
          bbox_to_anchor=(1.02, 1.04))
panel_letter(fig, ax, "B", dx_mm=-9)

# ------------------------------------------------------------------ C: genes at FDR < 0.05
ax = mm_axes(fig, 110, y0 + 6, 24, h - 6)
style_axes(ax)
vals = [de.loc[c, "deg_fdr05"] for c in C3]
for i, c in enumerate(C3):
    ax.bar(i, vals[i], width=0.75, color=COL[c], lw=0)
ax.set_yscale("log")
ax.set_ylim(3, 2e4)
ax.axhline(PAPER_DEGS, color=PAL["ink2"], lw=0.6, ls=(0, (2, 2)))
ax.set_xticks(range(3))
ax.set_xticklabels(["Titles", "Corrected", "+ country"], rotation=40, ha="right", rotation_mode="anchor")
ax.set_yticks([10, 100, 1000, 10000])
ax.set_yticklabels(["10", "100", "1,000", "10,000"])
ax.minorticks_off()
ax.set_ylabel("Genes at FDR < 0.05")
panel_letter(fig, ax, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: GSE261866 deposited vs one copy removed
ax = mm_axes(fig, 146, y0 + 6, 24, h - 6)
style_axes(ax)
C2 = ["GSE261866_deposited", "GSE261866_dedup", "GSE261866_geo2r_ncbi20"]
col2 = [PAL["blue"], PAL["sage"], PAL["mid"]]
for i, c in enumerate(C2):
    ax.bar(i, de.loc[c, "IFNab_z"], width=0.75, color=col2[i], lw=0)
ax.set_xticks(range(3))
ax.set_xticklabels(["Deposited", "One copy", "GEO2R set"], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylabel("IFN-α/β activation z")
ax.set_ylim(0, 6)
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
