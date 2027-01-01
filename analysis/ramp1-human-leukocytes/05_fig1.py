"""Figure 1: RAMP1 and CALCRL in mouse and human blood cells.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
L = pd.read_csv(RES / "expression_long.tsv", sep="\t")
MOUSE, HUMAN = PAL["blue"], PAL["magenta"]
MOUSE_L, HUMAN_L = PAL["blue_light"], PAL["magenta_light"]
val = lambda ds, ct, g, col="value": float(L[(L.dataset == ds) & (L.celltype == ct) & (L.gene == g)][col].iloc[0])

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 2, 64, 44, 42)
ax.set_xlim(0, 44)
ax.set_ylim(0, 42)
ax.axis("off")


def cell(x, y, fc):
    ax.add_patch(Circle((x, y), 8.5, fc=fc, ec=INK, lw=0.5))


def receptor(x, y, ramp1=True, calcrl=True):
    if calcrl:
        ax.add_patch(FancyBboxPatch((x - 1.3, y - 3.2), 2.6, 6.4, boxstyle="round,pad=0.2", fc=PAL["violet_mid"],
                                    ec=INK, lw=0.4))
    if ramp1:
        ax.add_patch(Rectangle((x + 1.6, y - 2.2), 1.3, 4.4, fc=PAL["sage"], ec=INK, lw=0.4))


cell(10, 21, MOUSE_L)
receptor(10, 30.5)
ax.add_patch(Circle((10, 36.6), 1.0, fc=PAL["peach"], ec=INK, lw=0.4))
ax.text(10, 21, "Mouse\nneutrophil,\nmonocyte,\nT cell", ha="center", va="center", fontsize=6)
cell(33, 21, HUMAN_L)
receptor(33, 30.5, ramp1=False, calcrl=False)
ax.add_patch(Circle((33, 36.6), 1.0, fc=PAL["peach"], ec=INK, lw=0.4))
ax.text(33, 21, "Human\nneutrophil,\nmonocyte,\nT cell", ha="center", va="center", fontsize=6)
ax.text(33, 31.5, "?", ha="center", va="center", fontsize=8)
ax.text(22, 38.5, "CGRP", ha="center", va="center", fontsize=6)
ax.plot([12.4, 18.2], [37.4, 38.2], color=INK, lw=0.4)
ax.plot([25.8, 31.6], [38.2, 37.4], color=INK, lw=0.4)
ax.add_patch(FancyBboxPatch((3.2, 4.6), 1.6, 3.2, boxstyle="round,pad=0.15", fc=PAL["violet_mid"], ec=INK, lw=0.4))
ax.text(6.3, 6.2, "CALCRL", va="center", fontsize=6)
ax.add_patch(Rectangle((24.2, 4.6), 1.1, 3.2, fc=PAL["sage"], ec=INK, lw=0.4))
ax.text(26.8, 6.2, "RAMP1", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=0)

# ------------------------------------------------------------------ B, C: one mouse and one human atlas, same cell types
rows = [("Neutrophils", "neutrophil", "neutrophil"), ("Classical monocytes", "classical monocyte", "classical monocyte"),
        ("Non-classical monocytes", "non-classical monocyte", "non-classical monocyte"),
        ("Naive CD4 T cells", "naive CD4 T", "naive CD4 T"), ("Naive CD8 T cells", "naive CD8 T", "naive CD8 T"),
        ("Regulatory T cells", "Treg", "Treg"), ("NK cells", "NK", "NK"), ("Dendritic cells", "cDC2", "myeloid DC")]
y = np.arange(len(rows))[::-1]
h = 0.36
for k, (ds, species, x0, unit) in enumerate([("ImmGen RNA-seq", "mouse", 72, "CPM"), ("HPA", "human", 118, "nTPM")]):
    ax = mm_axes(fig, x0, 66, 36, 38)
    style_axes(ax)
    c_r, c_c = (MOUSE, MOUSE_L) if species == "mouse" else (HUMAN, HUMAN_L)
    for yi, (lab, ctm, cth) in zip(y, rows):
        ct = ctm if species == "mouse" else cth
        if species == "mouse" and ct == "NK":
            r1 = N["immgen_ramp1_nk_mean"]
            cl = np.mean([val(ds, "NK", "CALCRL"), val(ds, "NK (CD27-)", "CALCRL")])
        else:
            r1, cl = val(ds, ct, "RAMP1"), val(ds, ct, "CALCRL")
        ax.barh(yi + h / 2, r1, h, color=c_r, ec=INK, lw=0.3)
        ax.barh(yi - h / 2, cl, h, color=c_c, ec=INK, lw=0.3)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows] if k == 0 else [])
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlabel(f"{'Mouse' if k == 0 else 'Human'} level ({unit})")
    ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=c_r, ec=INK, lw=0.3, label=gene("Ramp1" if k == 0 else "RAMP1")),
                       Rectangle((0, 0), 1, 1, fc=c_c, ec=INK, lw=0.3, label=gene("Calcrl" if k == 0 else "CALCRL"))],
              # mouse panel: in the open space right of the NK and regulatory T-cell bars, clear of the dendritic-cell bar
              loc="center right" if k == 0 else "lower right", bbox_to_anchor=(1.02, 0.235) if k == 0 else (1.02, 0.0))
    panel_letter(fig, ax, "B" if k == 0 else "C", dx_mm=-27 if k == 0 else -4)

# ------------------------------------------------------------------ D: percentile rank, every dataset
rk = pd.read_csv(RES / "rank_contrast.tsv", sep="\t")
drows = ["Neutrophils", "Classical monocytes", "CD4 T cells", "CD8 T cells", "Regulatory T cells", "NK cells"]
ax = mm_axes(fig, 27, 10, 40, 40)
style_axes(ax)
rng = np.random.default_rng(1)
for i, r in enumerate(drows):
    yi = len(drows) - 1 - i
    for sp, c, off in [("mouse", MOUSE, 0.17), ("human", HUMAN, -0.17)]:
        s = rk[(rk.row == r) & (rk.species == sp)].sort_values("dataset")
        ax.scatter(s.pct_rank, yi + off + rng.uniform(-0.08, 0.08, len(s)), s=9, fc=c, ec=INK, lw=0.3, zorder=3)
ax.set_yticks(range(len(drows)))
ax.set_yticklabels(drows[::-1])
ax.set_xlim(0, 1)
ax.set_ylim(-0.6, len(drows) - 0.4)
ax.set_xlabel(f"Percentile rank of {gene('RAMP1')}")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.2, mfc=MOUSE, mec=INK, mew=0.3, label="Mouse"),
                   Line2D([], [], marker="o", ls="", ms=3.2, mfc=HUMAN, mec=INK, mew=0.3, label="Human")],
          loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=0.8)
panel_letter(fig, ax, "D", dx_mm=-26)

# ------------------------------------------------------------------ E: fraction of the NK level, human datasets
rat = pd.read_csv(RES / "ratio_to_nk.tsv", sep="\t")
erows = drows[:-1]
ax = mm_axes(fig, 76, 10, 34, 40)
style_axes(ax)
floor = 3e-4
markers = {"HPA": "o", "Monaco": "s", "Schmiedel": "D", "Haemopedia (human)": "^", "GSE60424": "v", "AIDA": "P",
           "OneK1K": "X", "Hao": "h"}
for i, r in enumerate(erows):
    yi = len(drows) - 1 - i
    s = rat[rat.row == r]
    for j, (_, q) in enumerate(s.sort_values("dataset").iterrows()):
        x = max(q.ratio, floor)
        jitter = (j - (len(s) - 1) / 2) * 0.07
        ax.scatter([x], [yi + jitter], s=10, marker=markers[q.dataset], fc=HUMAN if q.ratio > 0 else "white",
                   ec=INK if q.ratio > 0 else HUMAN, lw=0.4, zorder=3)
ax.axvline(1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(2e-4, 1.6)
ax.set_xticks([1e-3, 1e-2, 1e-1, 1])
ax.set_xticklabels(["0.001", "0.01", "0.1", "1"])
ax.set_yticks(range(len(drows)))
ax.set_yticklabels([])
ax.set_ylim(-0.6, len(drows) - 0.4)
ax.set_xlabel(f"Human {gene('RAMP1')} / NK cells")
ax.legend(handles=[Line2D([], [], marker=m, ls="", ms=3, mfc=HUMAN, mec=INK, mew=0.3, label=d.replace(" (human)", ""))
                   for d, m in markers.items()], loc="upper left", bbox_to_anchor=(1.0, 1.04), handletextpad=0.2,
          labelspacing=0.25)
panel_letter(fig, ax, "E", dx_mm=-4)

# ------------------------------------------------------------------ F: RAMP1 against CALCRL, single cells and mouse bulk
ax = mm_axes(fig, 139, 10, 31, 35)
style_axes(ax)
fl = 0.05
groups = [("NK", ["NK", "NK CD56bright"], PAL["violet"]), ("cDC1", ["cDC1"], PAL["sage"]),
          ("cDC2, pDC", ["cDC2", "pDC"], PAL["dusty"]),
          ("Monocytes", ["classical monocyte", "non-classical monocyte"], PAL["peach"]),
          ("T, B cells", ["naive CD4 T", "naive CD8 T", "Treg", "naive B"], PAL["mid"])]
for lab, cts, c in groups:
    for ds in ["AIDA", "OneK1K", "Hao"]:
        for ct in cts:
            s = L[(L.dataset == ds) & (L.celltype == ct)]
            r1 = float(s[s.gene == "RAMP1"].pooled_cpm.iloc[0])
            cl = float(s[s.gene == "CALCRL"].pooled_cpm.iloc[0])
            ax.scatter(max(cl, fl), max(r1, fl), s=9, fc=c, ec=INK, lw=0.3, zorder=3)
mouse_cts = ["neutrophil", "classical monocyte", "naive CD4 T", "naive CD8 T", "Treg", "cDC1", "cDC2"]
for ct in mouse_cts:
    ax.scatter(val("ImmGen RNA-seq", ct, "CALCRL"), val("ImmGen RNA-seq", ct, "RAMP1"), s=10, marker="s", fc="white",
               ec=MOUSE, lw=0.7, zorder=2)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.035, 500)
ax.set_ylim(0.035, 500)
ax.set_xticks([0.1, 1, 10, 100])
ax.set_xticklabels(["0.1", "1", "10", "100"])
ax.set_yticks([0.1, 1, 10, 100])
ax.set_yticklabels(["0.1", "1", "10", "100"])
ax.set_xlabel(f"{gene('CALCRL')} (CPM)")
ax.set_ylabel(f"{gene('RAMP1')} (CPM)")
hl = [Line2D([], [], marker="o", ls="", ms=3, mfc=c, mec=INK, mew=0.3, label=lab) for lab, _, c in groups]
hl.append(Line2D([], [], marker="s", ls="", ms=3, mfc="white", mec=MOUSE, mew=0.7, label="Mouse"))
ax.legend(handles=hl, loc="lower left", bbox_to_anchor=(-0.3, 1.0), ncol=2, columnspacing=0.6, handletextpad=0.2)
panel_letter(fig, ax, "F", dx_mm=-12, dy_mm=10)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = REPO / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
print("wrote figures/fig1.png")
