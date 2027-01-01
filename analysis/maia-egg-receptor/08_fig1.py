"""Figure 1: human eggs show no FCRL3 RNA or protein (reads results/ only)."""
import shutil
import sys

import numpy as np
from matplotlib.ticker import NullLocator
import pandas as pd

from common import FIG, HERE, RES, SITE

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import MM, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

rng = np.random.default_rng(1)
fig = new_figure(height_mm=58)
COL = {"FCRL3": PAL["magenta"], "IZUMO1R": PAL["blue"], "CR2": PAL["sage"]}
LAB = {"FCRL3": gene("FCRL3"), "IZUMO1R": "JUNO (" + gene("IZUMO1R") + ")", "CR2": gene("CR2")}
FLOOR = 0.01
Y0, H = 10, 42

# A: per-oocyte expression in four GEO sets
s = pd.read_csv(RES / "oocyte_samples.tsv", sep="\t")
sets = [("GSE107746", "Follicle stages"), ("GSE95477", "GV and MII"), ("GSE155179", "MII"), ("GSE158802", "GV and MII")]
ax = mm_axes(fig, 13, Y0, 66, H)
style_axes(ax)
for i, (d, lab) in enumerate(sets):
    sub = s[s.dataset == d]
    for j, g in enumerate(["FCRL3", "IZUMO1R", "CR2"]):
        x = i * 4 + j + rng.uniform(-0.3, 0.3, len(sub))
        ax.scatter(x, sub[g].clip(lower=0) + FLOOR, s=2.2, color=COL[g], lw=0, alpha=0.85, zorder=3)
    ax.text(i * 4 + 1, 0.0058, f"{d}\n{lab}\n{len(sub)} oocytes", ha="center", va="top", fontsize=5.5)
ax.axhline(1 + FLOOR, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_yscale("log")
ax.set_ylim(0.007, 900)
ax.set_yticks([FLOOR, 0.1 + FLOOR, 1 + FLOOR, 10 + FLOOR, 100 + FLOOR])
ax.set_yticklabels(["0", "0.1", "1", "10", "100"])
ax.yaxis.set_minor_locator(NullLocator())
ax.set_xticks([])
ax.set_xlim(-0.7, 14.7)
ax.spines["bottom"].set_visible(False)
ax.set_ylabel("Expression per oocyte")
for j, g in enumerate(["FCRL3", "IZUMO1R", "CR2"]):
    ax.scatter([[0.0, 3.2, 8.9][j]], [500], s=7, color=COL[g], lw=0)
    ax.text([0.0, 3.2, 8.9][j] + 0.35, 500, LAB[g], va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-11)

# B: the oocyte array cited for egg FCRL3 RNA (GDS3256)
g = pd.read_csv(RES / "gds3256_probes.tsv", sep="\t")
probes = [("FCRL3", "1553196_a_at"), ("FCRL3", "231093_at"), ("ZP2", "207933_at")]
ax = mm_axes(fig, 93, Y0, 25, H)
style_axes(ax)
for i, (gn, pr) in enumerate(probes):
    for k, (grp, col) in enumerate([("oocyte", PAL["blue"]), ("control", PAL["mid"])]):
        v = np.sort(g[(g.probe == pr) & (g.group == grp)].signal.values)
        ax.scatter(i + (k - 0.5) * 0.4 + np.array([-0.07, 0, 0.07]), v, s=7, color=col, lw=0, zorder=3)
ax.set_yscale("log")
ax.set_ylim(4, 60000)
ax.set_xticks(range(3))
ax.set_xticklabels([gene("FCRL3") + "\nprobe 1", gene("FCRL3") + "\nprobe 2", gene("ZP2")], fontsize=5.5)
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Microarray signal")
ax.yaxis.set_minor_locator(NullLocator())
ax.set_yticks([10, 100, 1000, 10000])
ax.set_yticklabels(["10", "100", "1,000", "10,000"])
ax.scatter([-0.35], [33000], s=7, color=PAL["blue"], lw=0)
ax.text(-0.15, 33000, "Oocyte pools", va="center", fontsize=5.5)
ax.scatter([-0.35], [15000], s=7, color=PAL["mid"], lw=0)
ax.text(-0.15, 15000, "Reference pools", va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-11)

# C: proteomes (filled = found, open = not found)
pp = pd.read_csv(RES / "proteome_presence.tsv", sep="\t")
cc = pd.read_csv(RES / "ccle_fcrl3.tsv", sep="\t")
rows = [("single MII oocytes (2026)", "Single MII oocytes"),
        ("single GV, IVM, and IVO oocytes (2022)", "Single GV and MII oocytes"),
        ("granulosa cells (2021)", "Granulosa cells"),
        ("follicular-fluid vesicles (2026)", "Follicular-fluid vesicles"),
        ("small antral follicular fluid (2021)", "Small-follicle fluid, study 1"),
        ("small antral follicular fluid (2022)", "Small-follicle fluid, study 2")]
cols = ["JUNO", "CD9", "ZP2", "FCRL3"]
ax = mm_axes(fig, 152, Y0, 18, H - 10)
for i, (t, lab) in enumerate(rows):
    y = len(rows) - i
    for j, c in enumerate(cols):
        n = pp[(pp.table == t) & (pp.target == c)].matching_rows.iloc[0]
        col = PAL["magenta"] if c == "FCRL3" else PAL["blue"]
        ax.scatter(j, y, s=16, facecolor=col if n > 0 else "white", edgecolor=col, lw=0.7, zorder=3)
    ax.text(-0.8, y, lab, ha="right", va="center", fontsize=5.5)
ax.scatter(3, 0, s=16, facecolor=PAL["magenta"] if len(cc) > 0 else "white", edgecolor=PAL["magenta"], lw=0.7,
           zorder=3)
ax.text(-0.8, 0, f"Cancer cell lines ({len(cc)} of {int(cc.n_lines_total.iloc[0])})", ha="right", va="center",
        fontsize=5.5)
for yl in (0.5, 4.5):
    ax.axhline(yl, xmin=-1.9, color=PAL["light"], lw=0.5, clip_on=False)
ax.set_xlim(-0.5, 3.5)
ax.set_ylim(-0.6, len(rows) + 0.6)
ax.set_xticks(range(4))
ax.set_xticklabels(cols, rotation=90, fontsize=5.5)
ax.xaxis.set_ticks_position("top")
ax.tick_params(length=0, pad=2)
ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)
W, HH = fig.get_size_inches() / MM
fig.text(132 / W, (Y0 + H + 1.5) / HH, "C", fontsize=9, fontweight="bold", ha="left", va="bottom")

FIG.mkdir(exist_ok=True)
audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1")
