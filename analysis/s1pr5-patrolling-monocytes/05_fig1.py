"""Figure 1: S1PR5 in human and mouse non-classical monocytes and NK cells.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
L = pd.read_csv(RES / "expression_long.tsv", sep="\t")
R = pd.read_csv(RES / "ratio_to_nk.tsv", sep="\t")
P = pd.read_csv(RES / "proteome_s1pr5.tsv", sep="\t")
MOUSE, HUMAN = PAL["blue"], PAL["magenta"]
MOUSE_L, HUMAN_L = PAL["blue_light"], PAL["magenta_light"]
val = lambda ds, ct, g, col="value": float(L[(L.dataset == ds) & (L.celltype == ct) & (L.gene == g)][col].iloc[0])

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A, B: one mouse and one human atlas
panels = [("ImmGen RNA-seq", "mouse", 30, "Mouse", "CPM",
           [("Ly6C-low monocytes", "non-classical monocyte"), ("Ly6C-high monocytes", "classical monocyte"),
            ("NK cells, CD27-", "NK"), ("NK cells, CD27+", "NK (CD27+)")]),
          ("HPA", "human", 88, "Human", "nTPM",
           [("CD16 monocytes", "non-classical monocyte"), ("Intermediate monocytes", "intermediate monocyte"),
            ("CD14 monocytes", "classical monocyte"), ("NK cells", "NK")])]
for k, (ds, sp, x0, lab, unit, rows) in enumerate(panels):
    ax = mm_axes(fig, x0, 64, 28, 30)
    style_axes(ax)
    y = np.arange(len(rows))[::-1]
    c = MOUSE if sp == "mouse" else HUMAN
    for yi, (_, ct) in zip(y, rows):
        ax.barh(yi, val(ds, ct, "S1PR5"), 0.6, color=c if "NK" not in ct else (MOUSE_L if sp == "mouse" else HUMAN_L),
                ec=INK, lw=0.3)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel(f"{lab} {gene('S1pr5' if sp == 'mouse' else 'S1PR5')} ({unit})")
    panel_letter(fig, ax, "A" if k == 0 else "B", dx_mm=-29)

# ------------------------------------------------------------------ C: non-classical monocytes / NK, every dataset
ax = mm_axes(fig, 134, 64, 34, 30)
style_axes(ax)
order = ["ImmGen RNA-seq", "ImmGen array", "Flu lung (mouse)", "HPA", "Monaco", "Schmiedel", "Haemopedia (human)",
         "AIDA", "OneK1K", "Hao"]
labels = {"ImmGen RNA-seq": "ImmGen RNA-seq", "ImmGen array": "ImmGen arrays", "Flu lung (mouse)": "Mouse lung atlas",
          "HPA": "HPA", "Monaco": "Monaco", "Schmiedel": "Schmiedel", "Haemopedia (human)": "Haemopedia",
          "AIDA": "AIDA", "OneK1K": "OneK1K", "Hao": "Hao"}
nc = R[R.celltype == "non-classical monocyte"].set_index("dataset")
y = np.arange(len(order))[::-1]
for yi, ds in zip(y, order):
    sp = nc.at[ds, "species"]
    ax.scatter([nc.at[ds, "ratio"]], [yi], s=14, fc=MOUSE if sp == "mouse" else HUMAN, ec=INK, lw=0.35, zorder=3)
ax.axvline(1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(5e-4, 4)
ax.set_xticks([1e-3, 1e-2, 1e-1, 1])
ax.set_xticklabels(["0.001", "0.01", "0.1", "1"])
ax.set_yticks(y)
ax.set_yticklabels([labels[d] for d in order])
ax.set_ylim(-0.6, len(order) - 0.4)
ax.set_xlabel("Non-classical monocytes / NK")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.2, mfc=MOUSE, mec=INK, mew=0.3, label="Mouse"),
                   Line2D([], [], marker="o", ls="", ms=3.2, mfc=HUMAN, mec=INK, mew=0.3, label="Human")],
          loc="lower left", bbox_to_anchor=(-0.05, 1.0), ncol=2, columnspacing=0.8)
panel_letter(fig, ax, "C", dx_mm=-30)

# ------------------------------------------------------------------ D: fraction of cells with counts, single-cell data
ax = mm_axes(fig, 30, 11, 52, 34)
style_axes(ax)
sets = [("AIDA", "AIDA", "human"), ("OneK1K", "OneK1K", "human"), ("Hao", "Hao", "human"),
        ("Flu lung (mouse)", "Mouse lung", "mouse")]
w = 0.36
for i, (ds, lab, sp) in enumerate(sets):
    c, cl = (MOUSE, MOUSE_L) if sp == "mouse" else (HUMAN, HUMAN_L)
    ax.bar(i - w / 2, 100 * val(ds, "non-classical monocyte", "S1PR5", "frac_detected"), w, color=c, ec=INK, lw=0.3)
    ax.bar(i + w / 2, 100 * val(ds, "NK", "S1PR5", "frac_detected"), w, color=cl, ec=INK, lw=0.3)
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s[1] for s in sets])
ax.set_ylim(0, 100)
ax.set_ylabel(f"Cells with {gene('S1PR5')} counts (%)")
ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=PAL["mid"], ec=INK, lw=0.3, label="Non-classical monocytes"),
                   Rectangle((0, 0), 1, 1, fc=PAL["light"], ec=INK, lw=0.3, label="NK cells")],
          loc="upper left", bbox_to_anchor=(0.0, 1.04))
panel_letter(fig, ax, "D", dx_mm=-14)

# ------------------------------------------------------------------ E: protein in sorted human cells, per donor
ax = mm_axes(fig, 112, 11, 56, 34)
style_axes(ax)
prows = [("NK.dim", "NK cells (CD56dim)"), ("T8.EMRA", "CD8 T cells (EMRA)"), ("MO.nonclassical", "CD16 monocytes"),
         ("MO.intermediate", "Intermediate monocytes"), ("MO.classical", "CD14 monocytes")]
floor = 1e6
y = np.arange(len(prows))[::-1]
for yi, (ct, _) in zip(y, prows):
    s = P[P.celltype == ct].sort_values("replicate")
    n = len(s)
    for j, x in enumerate(s.S1PR5.values):
        jit = (j - (n - 1) / 2) * 0.12
        if x > 0:
            ax.scatter([x], [yi + jit], s=11, fc=HUMAN, ec=INK, lw=0.35, zorder=3)
        else:
            ax.scatter([floor * 1.3], [yi + jit], s=11, fc="white", ec=HUMAN, lw=0.6, zorder=3)
ax.set_xscale("log")
ax.set_xlim(floor, 1e9)
ax.set_yticks(y)
ax.set_yticklabels([p[1] for p in prows])
ax.set_ylim(-0.6, len(prows) - 0.4)
ax.set_xlabel("S1PR5 protein (LFQ intensity)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3, mfc=HUMAN, mec=INK, mew=0.3, label="Detected"),
                   Line2D([], [], marker="o", ls="", ms=3, mfc="white", mec=HUMAN, mew=0.6, label="Not detected")],
          loc="lower right", bbox_to_anchor=(1.02, 0.0))
panel_letter(fig, ax, "E", dx_mm=-32)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = REPO / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
print("wrote figures/fig1.png")
