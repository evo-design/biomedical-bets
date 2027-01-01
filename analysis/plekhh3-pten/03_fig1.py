#!/usr/bin/env python3
"""Figure 1: PLEKHH3, PLEKHA1 (TAPP1) and PTEN are each other's strongest partners in DepMap CRISPR screens.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse, FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, SEQ_BLUE, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "plekhh3-pten"
MAG, BLUE, GREY, DARK = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["ink2"]
N = json.loads((HERE / "numbers.json").read_text())
row = pd.read_csv(RES / "depmap24_plekhh3_row.tsv", sep="\t")
lines = pd.read_csv(RES / "lines.tsv", sep="\t", index_col=0)
rng = np.random.default_rng(7)   # jitter only

fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- (A) schematic
ax = mm_axes(fig, 2, 56, 54, 44)
ax.set_xlim(0, 54)
ax.set_ylim(0, 44)
ax.axis("off")
ax.add_patch(Rectangle((1, 33), 52, 4.5, fc=PAL["faint"], ec=DARK, lw=0.5))
ax.text(52.5, 39.0, "Plasma membrane", ha="right", va="bottom", fontsize=6)
# PI(3,4)P2 head group in the inner leaflet
ax.plot([18, 18], [33, 29.5], color=DARK, lw=0.7)
ax.add_patch(Ellipse((18, 28.0), 4.2, 3.2, fc=PAL["wheat"], ec=DARK, lw=0.5))
ax.text(21.0, 30.3, r"PI(3,4)P$_2$", ha="left", va="center", fontsize=6)
# PTEN removes the 3-phosphate
ax.add_patch(Ellipse((8.5, 18.5), 11, 6.5, fc=PAL["blue_light"], ec=DARK, lw=0.5))
ax.text(8.5, 18.5, "PTEN", ha="center", va="center", fontsize=6.5)
ax.add_patch(FancyArrowPatch((10.5, 22.0), (16.2, 26.6), arrowstyle="-|>", mutation_scale=6, color=DARK, lw=0.6))
ax.text(1.0, 25.5, "removes the\n3-phosphate", ha="left", va="bottom", fontsize=5.5, linespacing=1.0)
# TAPP1 binds PI(3,4)P2
ax.add_patch(Ellipse((31.5, 18.5), 15, 6.5, fc=PAL["violet_light"], ec=DARK, lw=0.5))
ax.text(31.5, 18.5, "TAPP1\n(" + gene("PLEKHA1") + ")", ha="center", va="center", fontsize=6, linespacing=1.0)
ax.add_patch(FancyArrowPatch((28.5, 22.0), (20.0, 26.6), arrowstyle="-|>", mutation_scale=6, color=DARK, lw=0.6))
ax.text(25.8, 25.2, "binds", ha="left", va="bottom", fontsize=5.5)
# PLEKHH3, linked to both by co-essentiality only
ax.add_patch(Ellipse((20.0, 5.5), 15, 6.0, fc=PAL["magenta_light"], ec=DARK, lw=0.5))
ax.text(20.0, 5.5, "PLEKHH3", ha="center", va="center", fontsize=6.5)
for x0, y0, x1, y1 in ((14.0, 7.6, 9.5, 15.3), (26.0, 7.6, 30.0, 15.3)):
    ax.plot([x0, x1], [y0, y1], color=MAG, lw=0.9, ls=(0, (2, 1.2)))
ax.text(36.0, 5.5, "same CRISPR\nprofile; role\nuntested", ha="left", va="center", fontsize=5.5, linespacing=1.0)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-1.0)

# ---------------------------------------------------------------- (B) PLEKHH3's partners ranked
ax = mm_axes(fig, 72, 61, 46, 37)
style_axes(ax)
x = row.gls_rank.values
y = row.gls_z.values
ax.plot(x, y, color=GREY, lw=0.9, zorder=1)
ax.scatter(x[2:10], y[2:10], s=5, color=GREY, lw=0, zorder=2)
for g, dx, dy in (("PLEKHA1", 1.6, -0.2), ("PTEN", 1.6, 0.0)):
    r = row[row.gene == g].iloc[0]
    ax.scatter([r.gls_rank], [r.gls_z], s=16, color=MAG, lw=0, zorder=3)
    ax.text(r.gls_rank * dx, r.gls_z + dy, gene(g), ha="left", va="center", fontsize=6)
ax.set_xscale("log")
ax.set_xlim(0.7, 3e4)
ax.set_ylim(-5, 15)
ax.set_yticks([-5, 0, 5, 10, 15])
ax.set_xticks([1, 10, 100, 1000, 10000])
ax.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
ax.minorticks_off()
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlabel(f"Rank among {N['dm24_n_partners']:,} genes")
ax.set_ylabel("Co-essentiality with " + gene("PLEKHH3") + " (z)")
panel_letter(fig, ax, "B", dx_mm=-9.5)

# ---------------------------------------------------------------- (C) the three genes are each other's top partners
ax = mm_axes(fig, 138, 61, 31, 31)
G3 = ["PLEKHH3", "PLEKHA1", "PTEN"]
zkey = {("PLEKHH3", "PLEKHA1"): "dm24_gls_PLEKHA1", ("PLEKHH3", "PTEN"): "dm24_gls_PTEN",
        ("PLEKHA1", "PLEKHH3"): "dm24_gls_in_PLEKHA1_row_PLEKHH3", ("PLEKHA1", "PTEN"): "dm24_gls_in_PLEKHA1_row_PTEN",
        ("PTEN", "PLEKHH3"): "dm24_gls_in_PTEN_row_PLEKHH3", ("PTEN", "PLEKHA1"): "dm24_gls_in_PTEN_row_PLEKHA1"}
cmap_lo, cmap_hi = 0.0, 14.0
for i, q in enumerate(G3):
    for j, p in enumerate(G3):
        if q == p:
            ax.add_patch(Rectangle((j, 2 - i), 1, 1, fc="white", ec=PAL["light"], lw=0.5))
            continue
        z = N[zkey[(q, p)] + "_z"]
        rk = N[zkey[(q, p)] + "_rank"]
        k = int(np.clip(round((z - cmap_lo) / (cmap_hi - cmap_lo) * (len(SEQ_BLUE) - 1)), 0, len(SEQ_BLUE) - 1))
        fc = SEQ_BLUE[min(k, 4)]
        ax.add_patch(Rectangle((j, 2 - i), 1, 1, fc=fc, ec="white", lw=1.0))
        ax.text(j + 0.5, 2 - i + 0.62, f"{z:.1f}", ha="center", va="center", fontsize=6.5)
        ax.text(j + 0.5, 2 - i + 0.30, f"rank {rk}", ha="center", va="center", fontsize=5.5)
ax.set_xlim(0, 3)
ax.set_ylim(0, 3)
ax.set_xticks([0.5, 1.5, 2.5])
ax.set_xticklabels([gene(g) for g in G3], fontsize=6, rotation=30, ha="right", rotation_mode="anchor")
ax.set_yticks([2.5, 1.5, 0.5])
ax.set_yticklabels([gene(g) for g in G3], fontsize=6)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_xlabel("Partner", labelpad=1)
ax.set_ylabel("Gene", labelpad=1)
panel_letter(fig, ax, "C", dx_mm=-13.5, dy_mm=4.5)

# ---------------------------------------------------------------- (D, E) PLEKHH3 against PTEN and PLEKHA1, line by line
alt = lines.pten_altered.astype(bool).values


def cover(v, lo, hi, pad=0.1):
    """Axis limits: at least (lo, hi), widened so that every value in v lies inside with a margin."""
    v = np.asarray(v, dtype=float)
    v = v[np.isfinite(v)]
    return min(lo, v.min() - pad), max(hi, v.max() + pad)


for k, (p, letter, x0) in enumerate((("PTEN", "D", 13), ("PLEKHA1", "E", 66))):
    ax = mm_axes(fig, x0, 11, 40, 36)
    style_axes(ax)
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.scatter(lines[p].values[~alt], lines.PLEKHH3.values[~alt], s=3, color=GREY, alpha=0.6, lw=0, zorder=1,
               label="PTEN intact")
    ax.scatter(lines[p].values[alt], lines.PLEKHH3.values[alt], s=4, color=MAG, alpha=0.85, lw=0, zorder=2,
               label="PTEN altered")
    ax.set_xlabel(gene(p) + " knockout effect")
    if k == 0:
        ax.set_ylabel(gene("PLEKHH3") + " knockout effect")
        ax.legend(loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0, markerscale=1.8)
    ax.set_ylim(*cover(lines.PLEKHH3.values, -0.6, 0.8))
    ax.set_yticks([-0.5, 0, 0.5])
    if p == "PTEN":
        ax.set_xlim(*cover(lines[p].values, -1.0, 2.8))
        ax.set_xticks([-1, 0, 1, 2])
    else:
        ax.set_xlim(*cover(lines[p].values, -0.6, 1.3))
        ax.set_xticks([-0.5, 0, 0.5, 1.0])
    panel_letter(fig, ax, letter, dx_mm=-10.5 if k == 0 else -6.5)

# ---------------------------------------------------------------- (F) knockout effects by PTEN status
ax = mm_axes(fig, 122, 11, 47, 36)
style_axes(ax)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
for i, g in enumerate(["PLEKHH3", "PLEKHA1", "PTEN"]):
    for j, (mask, col) in enumerate(((~alt, GREY), (alt, MAG))):
        v = lines[g].values[mask]
        xpos = i * 1.0 + (j - 0.5) * 0.38
        xj = xpos + rng.uniform(-0.12, 0.12, len(v))
        ax.scatter(xj, v, s=1.6, color=col, alpha=0.45 if j == 0 else 0.8, lw=0, zorder=1)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([xpos - 0.16, xpos + 0.16], [med, med], color=INK, lw=0.9, zorder=3)
        ax.add_patch(Rectangle((xpos - 0.16, q1), 0.32, q3 - q1, fc="none", ec=INK, lw=0.5, zorder=3))
ax.set_xticks([0, 1, 2])
ax.set_xticklabels([gene(g) for g in ["PLEKHH3", "PLEKHA1", "PTEN"]])
ax.set_xlim(-0.5, 2.5)
ax.set_ylim(*cover(lines[["PLEKHH3", "PLEKHA1", "PTEN"]].values.ravel(), -1.0, 2.0))
ax.set_ylabel("Knockout effect")
panel_letter(fig, ax, "F", dx_mm=-9.5)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
