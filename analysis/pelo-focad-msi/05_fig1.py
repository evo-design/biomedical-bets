#!/usr/bin/env python3
"""Figure 1: as groups, FOCAD-deleted models depend more on PELO than MSI-high models. Reads results/ and numbers.json."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
dm = N["depmap (02_depmap.py)"]
sg = N["sanger (03_sanger.py)"]
M = pd.read_csv(R / "depmap_models.tsv", sep="\t", index_col=0)
GW = pd.read_csv(R / "depmap_genomewide.tsv", sep="\t", index_col=0)
HP = pd.read_csv(R / "sanger_heldout_patients.tsv", sep="\t", index_col=0)   # one row per patient

C_NEI, C_FOC, C_MSI = PAL["mid"], PAL["magenta"], PAL["blue"]
C_LOST, C_INT = PAL["violet"], PAL["blue_light"]
rng = np.random.default_rng(7)


def strip(ax, x, y, color, size=5, width=0.2, box=True, ec="none"):
    y = np.asarray(y, dtype=float)
    jit = rng.uniform(-width, width, len(y))
    if box and len(y) >= 5:
        q1, med, q3 = np.percentile(y, [25, 50, 75])
        ax.add_patch(FancyBboxPatch((x - 0.32, q1), 0.64, q3 - q1, boxstyle="square,pad=0", fc="none", ec=INK,
                                    lw=0.5, zorder=4))
        ax.plot([x - 0.32, x + 0.32], [med, med], color=INK, lw=0.9, zorder=5)
    elif box:
        med = np.median(y)
        ax.plot([x - 0.32, x + 0.32], [med, med], color=INK, lw=0.9, zorder=5)
    ax.scatter(x + jit, y, s=size, color=color, lw=0.3 if ec != "none" else 0, edgecolors=ec, alpha=0.95, zorder=3)


fig = new_figure(height_mm=56)
Y0, HAX = 11, 40

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 3, Y0, 33, HAX)
ax.set_xlim(0, 33)
ax.set_ylim(0, HAX)
ax.axis("off")
rows = [(34.0, C_FOC, "FOCAD deleted\n(9p21.3)", "SKI lost"),
        (20.0, C_LOST, "MSI-high,\nTTC37 lost", "SKI lost"),
        (7.0, C_INT, "MSI-high,\nTTC37 intact", "SKI kept")]
for y, c, lab, ski in rows:
    ax.scatter([2.4], [y], s=36, color=c, lw=0.4, edgecolors=INK if c == C_INT else "none", zorder=3)
    ax.text(4.5, y, lab, ha="left", va="center", fontsize=6)
    ax.add_patch(FancyArrowPatch((18.9, y), (22.6, y), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=INK))
    ax.text(23.1, y, ski, ha="left", va="center", fontsize=6)
# bracket marking the MSI-high label, which pools the two lower rows
ax.plot([1.0, 0.4, 0.4, 1.0], [24.0, 24.0, 3.0, 3.0], color=INK, lw=0.5, clip_on=False)
ax.text(-1.0, 13.5, "MSI-high", rotation=90, ha="center", va="center", fontsize=6)
# bracket marking the rows that need PELO
ax.plot([31.3, 31.9, 31.9, 31.3], [36.0, 36.0, 18.0, 18.0], color=INK, lw=0.5, clip_on=False)
ax.text(33.3, 27.0, "PELO needed", rotation=90, ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-2.5)

# ---------------------------------------------------------------- B: DepMap PELO effect by route
ax = mm_axes(fig, 49, Y0, 24, HAX)
style_axes(ax)
for i, (g, c, s) in enumerate([("neither", C_NEI, 1.6), ("FOCAD_only", C_FOC, 5), ("MSI_only", C_MSI, 5)]):
    strip(ax, i, M.loc[M.route == g, "PELO"], c, size=s, width=0.22 if g == "neither" else 0.18)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["Neither", "FOCAD\ndeleted", "MSI-\nhigh"])
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel(f"{gene('PELO')} gene effect (Chronos)")
ax.axhline(0, color=PAL["mid2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: effects vs neither, by split
ax = mm_axes(fig, 88, Y0, 20, HAX)
style_axes(ax)
splits = [("discovery", "Discovery"), ("held_out", "Held-out"), ("all", "All")]
for j, (s, lab) in enumerate(splits):
    y = 2 - j
    for off, route, c in [(0.13, "FOCAD_only", C_FOC), (-0.13, "MSI_only", C_MSI)]:
        f = dm[f"{s}_{route}_vs_neither"]
        ax.plot([f["lo95"], f["hi95"]], [y + off, y + off], color=c, lw=1.0, solid_capstyle="butt", zorder=2)
        ax.scatter([f["estimate"]], [y + off], s=12, color=c, lw=0, zorder=3)
ax.axvline(0, color=PAL["mid2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks([2, 1, 0])
ax.set_yticklabels([lab for _, lab in splits])
ax.set_ylim(-0.6, 3.4)
ax.set_xlim(-1.6, 0.15)
ax.set_xticks([-1.5, -1.0, -0.5, 0])
ax.set_xticklabels(["−1.5", "−1", "−0.5", "0"])
ax.set_xlabel("Effect vs neither (Chronos)")
ax.scatter([], [], s=12, color=C_FOC, label="FOCAD deleted")
ax.scatter([], [], s=12, color=C_MSI, label="MSI-high")
ax.legend(loc="upper left", ncol=1, fontsize=6, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "C", dx_mm=-13)

# ---------------------------------------------------------------- D: genome-wide
ax = mm_axes(fig, 118.5, Y0, 19, HAX)
style_axes(ax)
ax.scatter(GW.route_t, GW.either_t, s=0.6, color=PAL["mid"], lw=0, rasterized=True, zorder=2)
lab = {"PELO": (C_FOC, (0.7, 0.0), "left"), "HBS1L": (C_FOC, (0.7, -0.9), "left"),
       "WRN": (C_MSI, (0.0, 1.1), "center")}
for gname, (c, (dx, dy), ha) in lab.items():
    r = GW.loc[gname]
    ax.scatter([r.route_t], [r.either_t], s=10, color=c, lw=0, zorder=4)
    ax.text(r.route_t + dx, r.either_t + dy, gene(gname), ha=ha, va="center", fontsize=6)
ax.axvline(0, color=PAL["mid2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.axhline(0, color=PAL["mid2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xlabel("FOCAD minus MSI (t)")
ax.set_ylabel("Either marker vs neither (t)")
xlo, xhi = min(-8, GW.route_t.min() - 1), max(8, GW.route_t.max() + 1)   # every gene inside the panel
ax.set_xlim(xlo, xhi)
ax.set_ylim(-10.8, 9)
if not (GW.either_t.between(-10.8, 9).all() and GW.route_t.between(xlo, xhi).all()):
    raise SystemExit("Fig. 1D axis limits hide genes")
ax.set_yticks([-10, -5, 0, 5])
ax.set_yticklabels(["−10", "−5", "0", "5"])
ax.set_xticks([-5, 0, 5, 10])
ax.set_xticklabels(["−5", "0", "5", "10"])
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------------------------------------------------------- E: held-out Sanger organoids and lines, one point per patient
ax = mm_axes(fig, 148, Y0, 22, HAX)
style_axes(ax)
K = HP
for i, (g, c, s) in enumerate([("neither", C_NEI, 2.5), ("FOCAD_only", C_FOC, 9), ("MSI_only", C_MSI, 6)]):
    strip(ax, i, K.loc[K.group == g, "PELO"], c, size=s, width=0.22 if g == "neither" else 0.15)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["Neither", "FOCAD\ndel.", "MSI-\nhigh"])
ax.set_xlim(-0.5, 2.5)
ax.set_ylabel(f"{gene('PELO')} fold change (log2)")
ax.axhline(0, color=PAL["mid2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
panel_letter(fig, ax, "E", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "pelo-focad-msi"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
