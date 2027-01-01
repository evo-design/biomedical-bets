"""Figure 1: DPEP1 in mouse and human lung fibroblasts, other cell types, adult hearts, and whole organs.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
MOUSE, HUMAN = PAL["blue"], PAL["magenta"]
RAT, MACAQUE = PAL["blue_light"], PAL["magenta_light"]

fig = new_figure(height_mm=96)

# ------------------------------------------------------------------ A: lung fibroblasts, two datasets, health and fibrosis
ax = mm_axes(fig, 15, 56, 86, 34)
style_axes(ax, grid=True)
ts = pd.read_csv(RES / "tsukui_by_sample.tsv", sep="\t")
fib = ts[(ts.cls == "fibroblast") & (ts.n >= 100)]
groups = [  # (label, species, Tsukui condition, Tsukui sort, atlas class)
    ("Mouse\nhealthy", "mouse", "untreated", "GFPp", "mouse_lung_mesenchyme"),
    ("Human\nhealthy", "human", "normal", "Lin", "human_lung_fibroblast"),
    ("Mouse\nbleomycin", "mouse", "bleomycin", "GFPp", None),
    ("Human\nIPF", "human", "IPF", "Lin", None),
    ("Human\nSSc-ILD", "human", "SSc-ILD", "Lin", None),
]
for i, (lab, sp, cond, sort, atlas) in enumerate(groups):
    c = MOUSE if sp == "mouse" else HUMAN
    v = fib[(fib.condition == cond) & (fib["sort"] == sort)].F_dpep1.values * 100
    xs = i + np.linspace(-0.12, 0.12, len(v)) if len(v) > 1 else np.array([i])
    dx = 0.12 if atlas else 0.0  # shift right only where an atlas square sits to the left
    ax.scatter(xs + dx, v, s=14, marker="o", fc=c, ec=INK, lw=0.4, zorder=3)
    if atlas:
        ax.scatter([i - 0.22], [N["atlas"][atlas]["pct"]], s=16, marker="s", fc="white", ec=c, lw=1.0, zorder=3)
ax.axvline(1.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[0] for g in groups])
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(-3, 103)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel(f"Lung fibroblasts with\n{gene('DPEP1')} reads (%)")
ax.scatter([], [], s=16, marker="s", fc="white", ec=INK, lw=1.0, label="Atlas (pooled)")
ax.scatter([], [], s=14, marker="o", fc=PAL["mid"], ec=INK, lw=0.4, label="Tsukui et al., per sample")
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.02))
panel_letter(fig, ax, "A", dx_mm=-13)

# ------------------------------------------------------------------ B: other cell types
ax = mm_axes(fig, 128, 56, 40, 34)
style_axes(ax)
rows = [  # (label, species, percent)
    ("Prostate fibroblasts", "mouse", N["atlas"]["mouse_prostate_fibroblast"]["pct"]),
    ("", "human", N["atlas"]["human_prostate_fibroblast"]["pct"]),
    ("Lung endothelium", "mouse", N["tsukui"]["mouse_gfpneg_endothelial"]["pooled_pct"]),
    ("", "human", N["tsukui"]["human_normal_endothelial"]["pooled_pct"]),
    ("Lung plasma cells", "human", N["atlas"]["human_lung_plasma"]["pct"]),
]
ypos = [0, 0.8, 2.1, 2.9, 4.2]
for y, (lab, sp, v) in zip(ypos, rows):
    ax.barh(y, v, height=0.7, color=MOUSE if sp == "mouse" else HUMAN, ec=INK, lw=0.4)
    ax.text(v + 0.5, y, f"{v:g}", va="center", ha="left", fontsize=6)
ax.set_yticks([0.4, 2.5, 4.2])
ax.set_yticklabels(["Prostate\nfibroblasts", "Lung\nendothelium", "Lung plasma\ncells"])
ax.invert_yaxis()
ax.set_xlim(0, 25)
ax.set_xticks([0, 10, 20])
ax.set_xlabel(f"Cells with {gene('DPEP1')} reads (%)")
ax.tick_params(axis="y", length=0)
ax.legend(handles=[Patch(fc=MOUSE, ec=INK, lw=0.4, label="Mouse"), Patch(fc=HUMAN, ec=INK, lw=0.4, label="Human")],
          loc="lower right")
panel_letter(fig, ax, "B", dx_mm=-26)

# ------------------------------------------------------------------ C: adult heart, one laboratory, four species
ax = mm_axes(fig, 15, 9, 58, 34)
style_axes(ax, grid=True)
cs = pd.read_csv(RES / "cm2019_heart_samples.tsv", sep="\t")
cm = pd.read_csv(RES / "cm2019_heart.tsv", sep="\t").set_index("species")
order = [("Mouse", MOUSE), ("Rat", RAT), ("Rhesus macaque", MACAQUE), ("Human", HUMAN)]
for i, (sp, c) in enumerate(order):
    v = cs[cs.species == sp].rpkm.values
    xs = i + np.linspace(-0.15, 0.15, len(v)) if len(v) > 1 else np.array([i])
    ax.scatter(xs, v, s=10, fc=c, ec=INK, lw=0.4, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [cm.at[sp, "median_rpkm"]] * 2, color=INK, lw=0.9, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.03, 200)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(["Mouse", "Rat", "Macaque", "Human"])
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel(f"Adult heart {gene('DPEP1')}\n(RPKM)")
panel_letter(fig, ax, "C", dx_mm=-13)

# ------------------------------------------------------------------ D: whole organs, GTEx against Tabula Muris Senis
ax = mm_axes(fig, 100, 9, 68, 34)
style_axes(ax, grid=True)
gm = N["gtex_tms"]
organs = [("lung", "Lung"), ("heart", "Heart"), ("kidney", "Kidney")]
w = 0.36
for i, (k, lab) in enumerate(organs):
    ax.bar(i - w / 2, gm[k]["mouse_cpm"], width=w, color=MOUSE, ec=INK, lw=0.4)
    ax.bar(i + w / 2, gm[k]["human_tpm"], width=w, color=HUMAN, ec=INK, lw=0.4)
ax.set_yscale("log")
ax.set_ylim(0.01, 1000)
ax.set_xticks(range(len(organs)))
ax.set_xticklabels([o[1] for o in organs])
ax.set_xlim(-0.6, len(organs) - 0.4)
ax.set_ylabel(f"Median {gene('DPEP1')}\n(mouse CPM, human TPM)")
ax.legend(handles=[Patch(fc=MOUSE, ec=INK, lw=0.4, label="Mouse"), Patch(fc=HUMAN, ec=INK, lw=0.4, label="Human")],
          loc="upper left", ncol=2)
panel_letter(fig, ax, "D", dx_mm=-16)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
dest = REPO / "site" / "assets" / "figures" / "dpep1-mouse-lung"
dest.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dest / "fig1.png")
print("wrote", out)
