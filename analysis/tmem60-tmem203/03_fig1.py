#!/usr/bin/env python3
"""Figure 1: TMEM60, TMEM203 and JKAMP are each other's top CRISPR partners in Broad and Sanger screens.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse, FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, SEQ_BLUE, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "tmem60-tmem203"
MAG, BLUE, GREY, DARK, VIO = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["ink2"], PAL["violet"]
N = json.loads((HERE / "numbers.json").read_text())
row = pd.read_csv(RES / "depmap_tmem60_row.tsv", sep="\t")
lib = pd.read_csv(RES / "lines_by_library.tsv", sep="\t")

fig = new_figure(height_mm=108)

# ---------------------------------------------------------------- (A) schematic
ax = mm_axes(fig, 2, 58, 54, 46)
ax.set_xlim(0, 54)
ax.set_ylim(0, 46)
ax.axis("off")
ax.add_patch(Rectangle((1, 21), 52, 7, fc=PAL["faint"], ec=DARK, lw=0.5))
ax.text(35.8, 24.5, "ER\nmembrane", ha="center", va="center", fontsize=5.0, linespacing=1.0)
for name, x, fc in (("TMEM60", 10, PAL["magenta_light"]), ("TMEM203", 27, PAL["blue_light"])):
    for k in range(4):
        ax.add_patch(FancyBboxPatch((x - 4.2 + k * 2.3, 20), 1.4, 9, boxstyle="round,pad=0.1,rounding_size=0.6",
                                    fc=fc, ec=DARK, lw=0.4))
ax.add_patch(Ellipse((46, 24.5), 9, 9.5, fc=PAL["violet_light"], ec=DARK, lw=0.4))
for name, x in (("TMEM60", 10), ("TMEM203", 27), ("JKAMP", 46)):
    ax.text(x, 32.5, name, ha="center", va="bottom", fontsize=6.5)
ax.text(10, 38.5, "unknown", ha="center", va="bottom", fontsize=5.5)
ax.text(27, 38.5, "ER calcium, STING", ha="center", va="bottom", fontsize=5.5)
ax.text(46, 38.5, "ER-associated\ndegradation", ha="center", va="bottom", fontsize=5.5, linespacing=1.0)
ax.plot([10, 10, 27, 27], [19.0, 15.0, 15.0, 19.0], color=DARK, lw=0.6)
ax.text(18.5, 14.3, "distant homologs", ha="center", va="top", fontsize=5.5)
ax.plot([6, 6, 31, 31], [19.0, 7.5, 7.5, 19.0], color=MAG, lw=0.9, ls=(0, (2, 1.2)))
ax.plot([31, 46, 46], [7.5, 7.5, 19.0], color=MAG, lw=0.9, ls=(0, (2, 1.2)))
ax.text(26, 6.5, "each other's top CRISPR partners", ha="center", va="top", fontsize=5.5, color=INK)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-1.5)

# ---------------------------------------------------------------- (B) TMEM60's partners ranked (integrated DepMap)
ax = mm_axes(fig, 70, 63, 46, 37)
style_axes(ax)
x, y = row["rank"].values, row.rho.values
ax.plot(x, y, color=GREY, lw=0.9, zorder=1)
ax.scatter(x[2:10], y[2:10], s=5, color=GREY, lw=0, zorder=2)
for g, col in (("TMEM203", BLUE), ("JKAMP", VIO)):
    r = row[row.gene == g].iloc[0]
    ax.scatter([r["rank"]], [r.rho], s=16, color=col, lw=0, zorder=3)
    ax.text(r["rank"] * 1.6, r.rho, gene(g), ha="left", va="center", fontsize=6)
ax.set_xscale("log")
ax.set_xlim(0.7, 3e4)
ax.set_xticks([1, 10, 100, 1000, 10000])
ax.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
ax.minorticks_off()
ax.set_ylim(-0.3, 0.5)
ax.set_yticks([-0.2, 0, 0.2, 0.4])
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlabel(f"Rank among {N['dm_row_TMEM60_n_partners']:,} genes")
ax.set_ylabel("Correlation with " + gene("TMEM60") + " (ρ)")
panel_letter(fig, ax, "B", dx_mm=-10.5)

# ---------------------------------------------------------------- (C) each gene's top two partners are the other two
ax = mm_axes(fig, 138, 63, 31, 31)
G3 = ["TMEM60", "TMEM203", "JKAMP"]
for i, q in enumerate(G3):
    for j, p in enumerate(G3):
        if q == p:
            ax.add_patch(Rectangle((j, 2 - i), 1, 1, fc="white", ec=PAL["light"], lw=0.5))
            continue
        rho, rk = N[f"dm_row_{q}_{p}_rho"], N[f"dm_row_{q}_{p}_rank"]
        ax.add_patch(Rectangle((j, 2 - i), 1, 1, fc=SEQ_BLUE[4] if rk == 1 else SEQ_BLUE[3], ec="white", lw=1.0))
        ax.text(j + 0.5, 2 - i + 0.62, f"{rho:.2f}", ha="center", va="center", fontsize=6.5)
        ax.text(j + 0.5, 2 - i + 0.30, f"rank {rk}", ha="center", va="center", fontsize=5.5)
ax.set_xlim(0, 3)
ax.set_ylim(0, 3)
ax.set_xticks([0.5, 1.5, 2.5])
ax.set_xticklabels([gene(g) for g in G3], fontsize=6)
ax.set_yticks([2.5, 1.5, 0.5])
ax.set_yticklabels([gene(g) for g in G3], fontsize=6)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_xlabel("Partner", labelpad=1)
ax.set_ylabel("Gene", labelpad=1)
panel_letter(fig, ax, "C", dx_mm=-14.5, dy_mm=4.5)

# ---------------------------------------------------------------- (D) the two links across screen sets
ax = mm_axes(fig, 37, 11, 50, 40)
style_axes(ax)
sets = [("DepMap, all lines", "dm"), ("Broad library", "av"), ("Sanger library", "ky"),
        ("Sanger library, no Broad screen", "kyonly"), ("Project Score", "ps"), ("Project Score, no Broad screen", "psnonav"),
        ("RNAi", "rnai"), ("Tumor organoids", "org")]
for i, (lab, key) in enumerate(sets):
    yv = len(sets) - 1 - i
    if i % 2 == 0:
        ax.axhspan(yv - 0.5, yv + 0.5, color=PAL["faint"], lw=0, zorder=0)
    for p, col, dy in (("TMEM203", BLUE, 0.15), ("JKAMP", VIO, -0.15)):
        rho = N[f"{key}_TMEM60_{p}_rho"]
        lo, hi = N[f"{key}_TMEM60_{p}_ci"]
        ax.plot([lo, hi], [yv + dy] * 2, color=col, lw=0.8, zorder=1)
        ax.scatter([rho], [yv + dy], s=12, color=col, lw=0, zorder=2)
ax.axvline(0, color=DARK, lw=0.5, zorder=0)
ax.set_yticks(range(len(sets)))
ax.set_yticklabels([s[0] for s in sets][::-1], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(sets) - 0.4)
ax.set_xlim(-0.25, 0.7)
ax.set_xticks([0, 0.2, 0.4, 0.6])
ax.set_xlabel("Correlation with " + gene("TMEM60") + " (ρ)")
ax.scatter([], [], s=12, color=BLUE, lw=0, label=gene("TMEM203"))
ax.scatter([], [], s=12, color=VIO, lw=0, label=gene("JKAMP"))
ax.legend(loc="lower right", fontsize=6, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-35.0)

# ---------------------------------------------------------------- (E, F) lines screened only with the Sanger library
ky = lib[lib.library == "KY"].set_index("ModelID")
av_ids = set(lib.loc[lib.library == "AV", "ModelID"])
kyo = ky.loc[[m for m in ky.index if m not in av_ids]]
for k, (p, col, letter, x0) in enumerate((("TMEM203", BLUE, "E", 102), ("JKAMP", VIO, "F", 140))):
    ax = mm_axes(fig, x0, 11, 29, 40)
    style_axes(ax)
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.scatter(kyo[p], kyo["TMEM60"], s=5, color=col, alpha=0.8, lw=0, zorder=2)
    ax.set_xlabel(gene(p) + " effect")
    if k == 0:
        ax.set_ylabel(gene("TMEM60") + " effect")
    ax.set_ylim(-0.75, 0.75)
    ax.set_yticks([-0.5, 0, 0.5])
    lim = (-0.5, 0.7) if p == "TMEM203" else (-0.6, 0.6)
    ax.set_xlim(*lim)
    panel_letter(fig, ax, letter, dx_mm=-9.5 if k == 0 else -5.5)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
