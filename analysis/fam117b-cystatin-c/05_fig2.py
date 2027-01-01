#!/usr/bin/env python3
"""Figure 2: the same allele changes light scatter of myeloid cells and leaves other blood cells alone, in two cohorts.

Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site folder.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, FIG, RES, SITE  # noqa: E402

N = json.loads((AN / "numbers.json").read_text())
HI = PAL["violet"]
ak = pd.read_csv(RES / "akbari_profile.tsv", sep="\t")
bv = pd.read_csv(RES / "bloodvariome_traits.tsv", sep="\t")
rng = np.random.default_rng(7)

fig = new_figure(height_mm=72)

# ------------------------------------------------------------------ A: 63 Sysmex traits by cell type
ax = mm_axes(fig, 33, 12, 58, 54)
style_axes(ax)
cells = ["Monocyte", "Lymphocyte", "Neutrophil", "Eosinophil", "Basophil", "Red cell", "Platelet"]
labels = {"Red cell": "Red cells, reticulocytes", "Platelet": "Platelets", "Monocyte": "Monocytes",
          "Lymphocyte": "Lymphocytes", "Neutrophil": "Neutrophils", "Eosinophil": "Eosinophils",
          "Basophil": "Basophils"}
ax.axvspan(-1.96, 1.96, color=PAL["faint"], zorder=0, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
for i, c in enumerate(cells):
    s = ak[ak.cell == c]
    jy = -i + rng.uniform(-0.22, 0.22, len(s))
    mono = c == "Monocyte"
    ax.scatter(s.z[s.scatter], jy[s.scatter.values], s=7, color=HI if mono else PAL["mid"], lw=0, zorder=3)
    ax.scatter(s.z[~s.scatter], jy[~s.scatter.values], s=7, facecolor="white", edgecolor=PAL["ink2"], lw=0.5,
               zorder=3)
short = {"Monocyte side scatter": "SSC", "Monocyte side fluorescence": "SFL",
         "Monocyte side scatter distribution width": "SSC width", "Monocyte forward scatter": "FSC"}
m = ak[ak.trait.isin(short)]
for _, r in m.iterrows():
    ax.text(r.z, 0.3, short[r.trait], ha="center", va="bottom", fontsize=5, rotation=90)
ax.set_yticks(-np.arange(len(cells)))
ax.set_yticklabels([labels[c] for c in cells])
ax.set_ylim(-len(cells) + 0.5, 1.6)
ax.set_xlim(-6, 33)
ax.set_xticks([0, 10, 20, 30])
ax.set_xlabel("Association z-score (63 Sysmex traits)")
ax.scatter([], [], s=7, color=PAL["mid"], lw=0, label="Scatter or fluorescence")
ax.scatter([], [], s=7, facecolor="white", edgecolor=PAL["ink2"], lw=0.5, label="Count or index")
ax.legend(loc="lower right", fontsize=5.5, handletextpad=0.1, borderaxespad=0.2)
panel_letter(fig, ax, "A", dx_mm=-31)

# ------------------------------------------------------------------ B: 1,005 flow cytometry traits by lineage
ax = mm_axes(fig, 112, 12, 56, 54)
style_axes(ax)
groups = ["Monocyte or DC", "NK", "B", "T or other"]
glab = ["Monocytes\nand DCs", "NK cells", "B cells", "T cells\nand other"]
thr = -np.log10(N["bv_threshold"])
for i, g in enumerate(groups):
    s = bv[bv.lineage == g]
    jx = i + rng.uniform(-0.28, 0.28, len(s))
    lp = -np.log10(s.p.values)
    sc = s.scatter.values
    ax.scatter(jx[~sc], lp[~sc], s=4, facecolor="white", edgecolor=PAL["mid"], lw=0.4, zorder=2)
    ax.scatter(jx[sc], lp[sc], s=7, color=HI if g == "Monocyte or DC" else PAL["ink2"], lw=0, zorder=3)
ax.axhline(thr, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(range(len(groups)))
ax.set_xticklabels(glab)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(0, 37)
ax.set_ylabel("Association, −log$_{10}$ P")
ax.scatter([], [], s=7, color=PAL["ink2"], lw=0, label="SSC or FSC")
ax.scatter([], [], s=4, facecolor="white", edgecolor=PAL["mid"], lw=0.4, label="Other traits")
ax.legend(loc="upper right", fontsize=5.5, handletextpad=0.1, borderaxespad=0.2)
panel_letter(fig, ax, "B", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("05_fig2: done")
