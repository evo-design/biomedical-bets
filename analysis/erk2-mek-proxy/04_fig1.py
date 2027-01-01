#!/usr/bin/env python3
"""Figure 1: ERK2 dependence predicts MEK-inhibitor sensitivity, but adds little once upstream dependencies are known.

Reads results/ (step 02) only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/erk2-mek-proxy/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "erk2-mek-proxy"
ERK2 = PAL["magenta"]
ERK1 = PAL["blue"]
UP = PAL["violet"]
GREY = PAL["mid"]

scan = pd.read_csv(RES / "scan_gdsc2.tsv", sep="\t")
ct = pd.read_csv(RES / "contrasts.tsv", sep="\t").set_index(["screen", "label"])
ho = pd.read_csv(RES / "holdout.tsv", sep="\t").set_index(["screen", "label"])
perm = pd.read_csv(RES / "holdout_perm.tsv", sep="\t").gain_pct

fig = new_figure(height_mm=122)


def dots(ax, y, k2, k1, color, field, lo="lo", hi="hi", tab=None, dy=0.17):
    """GDSC2 filled (upper) and GDSC1 open (lower) point estimates with 95% intervals."""
    for key, off, filled in ((k2, -dy, True), (k1, dy, False)):
        if key is None:
            continue
        r = tab.loc[key]
        yy = y + off
        ax.plot([r[lo], r[hi]], [yy, yy], color=color, lw=0.8, solid_capstyle="butt", zorder=2)
        ax.scatter([r[field]], [yy], s=11, zorder=3, lw=0.8,
                   facecolor=color if filled else "white", edgecolor=color)


# ---------------------------------------------------------------- (A) schematic
ax = mm_axes(fig, 2, 64, 40, 54)
ax.set_xlim(0, 40)
ax.set_ylim(0, 54)
ax.axis("off")


def box(x, y, w, text, fc, ec):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - 2.6), w, 5.2, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc,
                                ec=ec, lw=0.7))
    ax.text(x, y, text, ha="center", va="center", fontsize=6.5)


def arrow(p0, p1):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.7, shrinkA=0, shrinkB=0))


up_fc = PAL["violet_light"]
box(14, 50, 13, "KRAS", up_fc, UP)
arrow((14, 47.0), (14, 43.4))
box(14, 40.5, 13, "SHOC2", up_fc, UP)   # SHOC2 relays RAS to RAF
arrow((14, 37.5), (14, 33.9))
box(14, 31, 17, "BRAF, RAF1", up_fc, UP)
arrow((14, 28.0), (14, 24.4))
box(14, 21.5, 17, "MEK1, MEK2", up_fc, UP)
# MEK inhibitor: blunt-ended bar onto MEK
ax.plot([24.5, 30.5], [21.5, 21.5], color=INK, lw=0.8)
ax.plot([24.5, 24.5], [19.6, 23.4], color=INK, lw=0.8)
ax.text(31.2, 21.5, "MEK\ninhibitor", ha="left", va="center", fontsize=6.5, linespacing=1.0)
arrow((10, 18.5), (7, 14.4))
arrow((18, 18.5), (21, 14.4))
box(6.5, 11.5, 10.5, "ERK1", PAL["blue_light"], ERK1)
box(21.5, 11.5, 10.5, "ERK2", PAL["magenta_light"], ERK2)
arrow((6.5, 8.5), (12.5, 4.6))
arrow((21.5, 8.5), (15.5, 4.6))
ax.text(14, 2.2, "Growth", ha="center", va="center", fontsize=6.5)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-2)

# ---------------------------------------------------------------- (B) genome-wide scan
ax = mm_axes(fig, 58, 72, 44, 44)
style_axes(ax)
ax.plot(scan["rank"], scan.rho, color=GREY, lw=1.2, zorder=1)
ax.set_xscale("log")
lab = {  # gene: (colour, label x, label y)
    "MAPK1": (ERK2, 2.6, 0.262), "SHOC2": (UP, 9, 0.236), "RAF1": (UP, 25, 0.212), "BRAF": (UP, 60, 0.188),
    "KRAS": (UP, 1400, 0.135), "MAP2K1": (UP, 3000, 0.105), "MAPK3": (ERK1, 1500, -0.115)}
for g, (c, lx, ly) in lab.items():
    r = scan.loc[scan.gene == g].iloc[0]
    ax.scatter([r["rank"]], [r.rho], s=11, color=c, lw=0, zorder=3)
    ax.annotate(gene(g), xy=(r["rank"], r.rho), xytext=(lx, ly), fontsize=6, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
ax.axhline(0, color=PAL["ink2"], lw=0.4, zorder=0)
ax.set_xlim(0.7, 30000)
ax.set_ylim(min(-0.16, scan.rho.min() - 0.012), 0.28)  # lower limit covers every gene
ax.set_xticks([1, 10, 100, 1000, 10000])
ax.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
ax.set_xlabel(f"Rank among {len(scan):,} genes")
ax.set_ylabel("Partial Spearman correlation with\nMEK-inhibitor sensitivity")
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- (C) ERK2 coefficient under added dependencies
ax = mm_axes(fig, 135, 72, 34, 44)
style_axes(ax)
rows = [("full", "Base model"), ("plus_KRAS", f"+ {gene('KRAS')}"), ("plus_MAP2K1", f"+ {gene('MAP2K1')}"),
        ("plus_MAP2K2", f"+ {gene('MAP2K2')}"), ("plus_BRAF", f"+ {gene('BRAF')}"), ("plus_RAF1", f"+ {gene('RAF1')}"),
        ("plus_SHOC2", f"+ {gene('SHOC2')}"), ("plus_five", "+ five upstream")]
for i, (lbl, _) in enumerate(rows):
    dots(ax, i, ("GDSC2", lbl), ("GDSC1", lbl), ERK2, "b_erk2", "b_erk2_lo", "b_erk2_hi", tab=ct)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
ax.axvline(ct.loc[("GDSC2", "full"), "b_erk2"], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([t for _, t in rows])
ax.set_ylim(len(rows) - 0.4, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.03, 0.27)
ax.set_xticks([0, 0.1, 0.2])
ax.set_xlabel("ERK2 dependence coefficient")
panel_letter(fig, ax, "C", dx_mm=-31)

# ---------------------------------------------------------------- (D) held-out-lineage prediction
ax = mm_axes(fig, 30, 10, 62, 44)
style_axes(ax)
rows = [("add_ERK2", f"ERK2 ({gene('MAPK1')})", ERK2), ("add_ERK1", f"ERK1 ({gene('MAPK3')})", ERK1),
        ("add_KRAS", gene("KRAS"), UP), ("add_MAP2K1", gene("MAP2K1"), UP), ("add_MAP2K2", gene("MAP2K2"), UP),
        ("add_BRAF", gene("BRAF"), UP), ("add_RAF1", gene("RAF1"), UP), ("add_SHOC2", gene("SHOC2"), UP),
        ("add_five", "Five upstream", UP), ("add_ERK2_after_five", "ERK2 after five", ERK2),
        ("add_five_after_ERK2", "Five after ERK2", UP)]
for i, (lbl, _, c) in enumerate(rows):
    dots(ax, i, ("GDSC2", lbl), ("GDSC1", lbl), c, "gain_pct", tab=ho)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
ax.axhline(8.5, color=PAL["light"], lw=0.5, zorder=0)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([t for _, t, _ in rows])
ax.set_ylim(len(rows) - 0.4, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlim(-4.5, 12)
ax.set_xticks([-4, 0, 4, 8, 12])
ax.set_xlabel("Lower prediction error when added (%)")
h = [Line2D([], [], marker="o", ls="", ms=3.2, color=INK, mew=0.8, label="GDSC2"),
     Line2D([], [], marker="o", ls="", ms=3.2, mfc="white", mec=INK, mew=0.8, label="GDSC1")]
ax.legend(handles=h, loc="lower right", bbox_to_anchor=(1.02, 0.0), handletextpad=0.2)
panel_letter(fig, ax, "D", dx_mm=-28)

# ---------------------------------------------------------------- (E) controls (GDSC2)
ax = mm_axes(fig, 127, 10, 38, 44)
style_axes(ax)
rows = [(("GDSC2", "add_ERK2"), "MEK inhibitors, ERK2"), (("GDSC2", "add_ERK2_after_five"), "after five"),
        ("perm", "shuffled ERK2"),
        (("GDSC2_erk", "add_ERK2"), "ERK inhibitors, ERK2"), (("GDSC2_erk", "add_ERK2_after_five"), "after five"),
        (("GDSC2_cyto", "add_ERK2"), "Cytotoxic drugs, ERK2"), (("GDSC2_cyto", "add_ERK2_after_five"), "after five")]
ypos = [0, 1, 2, 3.4, 4.4, 5.8, 6.8]
for y, (key, _) in zip(ypos, rows):
    if key == "perm":
        q = perm.quantile([0.025, 0.5, 0.975]).values
        ax.plot([q[0], q[2]], [y, y], color=GREY, lw=2.2, solid_capstyle="butt", zorder=2)
        ax.scatter([q[1]], [y], s=11, color=PAL["ink2"], lw=0, zorder=3)
        continue
    r = ho.loc[key]
    ax.plot([r.lo, r.hi], [y, y], color=ERK2, lw=0.8, zorder=2)
    ax.scatter([r.gain_pct], [y], s=11, color=ERK2, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
ax.set_yticks(ypos)
ax.set_yticklabels([t for _, t in rows])
ax.set_ylim(7.4, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlim(-1.5, 8)
ax.set_xticks([0, 4, 8])
ax.set_xlabel("Lower error with ERK2 (%)")
panel_letter(fig, ax, "E", dx_mm=-31)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig1.png")
print("wrote", out)
