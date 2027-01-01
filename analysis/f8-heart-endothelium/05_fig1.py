"""Figure 1: F8 in human and mouse endothelial cells of heart and skeletal muscle, with controls and bulk RNA.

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
LEG = [Patch(fc=MOUSE, ec=INK, lw=0.4, label="Mouse"), Patch(fc=HUMAN, ec=INK, lw=0.4, label="Human")]


def pair_bars(ax, groups, w=0.36, labels=True):
    for i, (lab, h, m) in enumerate(groups):
        bars = ((-w / 2, m, MOUSE), (w / 2, h, HUMAN)) if (h is not None and m is not None) else ((0, m, MOUSE), (0, h, HUMAN))
        for dx, v, c in bars:
            if v is None:
                continue
            ax.bar(i + dx, v, width=w, color=c, ec=INK, lw=0.4)
            if labels:
                ax.text(i + dx, v + 1.5, f"{v:.1f}", ha="center", va="bottom", fontsize=5.5)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups])
    ax.set_xlim(-0.6, len(groups) - 0.4)


fig = new_figure(height_mm=96)

# ------------------------------------------------------------------ A: Tabula Sapiens against Tabula Muris Senis
ax = mm_axes(fig, 15, 56, 72, 34)
style_axes(ax, grid=True)
T = N["ts_tms"]
pair_bars(ax, [("Heart", T["human_heart"]["pct"], T["mouse_heart"]["pct"]),
               ("Skeletal\nmuscle", T["human_muscle"]["pct"], T["mouse_muscle"]["pct"]),
               ("Liver", T["human_liver"]["pct"], T["mouse_liver"]["pct"]),
               ("Kidney", T["human_kidney"]["pct"], T["mouse_kidney"]["pct"])])
ax.axvline(1.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_ylim(0, 110)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel(f"Endothelial cells with\n{gene('F8')} reads (%)")
ax.legend(handles=LEG, loc="upper right", ncol=2, bbox_to_anchor=(1.0, 1.08))
panel_letter(fig, ax, "A", dx_mm=-13)

# ------------------------------------------------------------------ B: independent datasets
ax = mm_axes(fig, 104, 56, 64, 34)
style_axes(ax, grid=True)
I = N["independent"]
pair_bars(ax, [("Muscle", I["muscle_human"]["pct"], I["muscle_mouse"]["pct"]),
               ("Lung", I["lung_human"]["pct"], I["lung_mouse"]["pct"]),
               ("Heart", None, I["mi_mouse_heart"]["pct"]),
               ("Liver", None, I["mi_mouse_liver"]["pct"]),
               ("Kidney", None, I["mi_mouse_kidney"]["pct"])])
ax.axvline(1.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_ylim(0, 110)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel(f"Endothelial cells with\n{gene('F8')} reads (%)")
panel_letter(fig, ax, "B", dx_mm=-13)

# ------------------------------------------------------------------ C: mouse endothelial translatome (EC-TRAP)
ax = mm_axes(fig, 15, 9, 62, 34)
style_axes(ax, grid=True)
E = N["ectrap"]
order = ["heart", "lung", "brain", "kidney", "liver"]
ax.bar(range(len(order)), [E[t]["ectrap"] for t in order], width=0.6, color=MOUSE, ec=INK, lw=0.4)
ax.set_yscale("log")
ax.set_ylim(0.03, 60)
ax.set_xticks(range(len(order)))
ax.set_xticklabels([t.capitalize() for t in order])
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel(f"Mouse endothelial {gene('F8')}\n(ribosome-bound RNA)")
panel_letter(fig, ax, "C", dx_mm=-13)

# ------------------------------------------------------------------ D: adult heart, one laboratory, four species
ax = mm_axes(fig, 104, 9, 64, 34)
style_axes(ax, grid=True)
cs = pd.read_csv(RES / "cm2019_heart_samples.tsv", sep="\t")
cm = pd.read_csv(RES / "cm2019_heart.tsv", sep="\t").set_index("species")
sp_order = [("Mouse", MOUSE), ("Rat", RAT), ("Rhesus macaque", MACAQUE), ("Human", HUMAN)]
for i, (sp, c) in enumerate(sp_order):
    v = cs[cs.species == sp].rpkm.values
    xs = i + np.linspace(-0.15, 0.15, len(v)) if len(v) > 1 else np.array([i])
    ax.scatter(xs, v, s=10, fc=c, ec=INK, lw=0.4, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [cm.at[sp, "median_rpkm"]] * 2, color=INK, lw=0.9, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.1, 100)
ax.set_xticks(range(len(sp_order)))
ax.set_xticklabels(["Mouse", "Rat", "Macaque", "Human"])
ax.set_xlim(-0.6, len(sp_order) - 0.4)
ax.set_ylabel(f"Adult heart {gene('F8')}\n(RPKM)")
panel_letter(fig, ax, "D", dx_mm=-13)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
dest = REPO / "site" / "assets" / "figures" / "f8-heart-endothelium"
dest.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dest / "fig1.png")
print("wrote", out)
