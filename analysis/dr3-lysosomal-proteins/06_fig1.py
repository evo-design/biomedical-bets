#!/usr/bin/env python3
"""Figure 1: asparagine 77 of HLA-DRB1 (DR3) raises plasma IGF2R, ADA2, RNASE6 and RNASET2 on Olink in UK Biobank, and
the DR3 tag rs2187668 raises them on SomaScan in AGES, INTERVAL and Fenland; CTSC and CPVL do not replicate cleanly.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "dr3-lysosomal-proteins"
NUM = json.load(open(HERE / "numbers.json"))
CORE = ["IGF2R", "ADA2", "RNASE6", "RNASET2"]
C_CORE, C_OTH = PAL["magenta"], PAL["mid"]
C_AGES, C_INT, C_FEN = PAL["blue"], PAL["violet"], PAL["sage"]

fig = new_figure(64)

# ------------------------------------------------------------------ (A) schematic
ax = mm_axes(fig, 1, 4, 44, 54)
ax.set_xlim(0, 44); ax.set_ylim(0, 54); ax.axis("off")
ax.plot([3, 41], [47, 47], color=INK, lw=1.6, solid_capstyle="round")
ax.add_patch(Rectangle((17, 44.6), 10, 4.8, fc=PAL["magenta_light"], ec=INK, lw=0.5, zorder=3))
ax.text(22, 47, "DRB1", ha="center", va="center", fontsize=6, zorder=4, style="italic")
ax.text(22, 52, "DR3 haplotype (DRB1*03:01)", ha="center", va="center", fontsize=6)
ax.text(22, 41.2, "asparagine at position 77", ha="center", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((22, 39), (22, 32.5), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
ax.add_patch(FancyBboxPatch((4, 4), 36, 27, boxstyle="round,pad=0,rounding_size=2", fc=PAL["faint"], ec="none"))
ax.text(22, 27.5, "higher in plasma", ha="center", va="center", fontsize=6)
for i, p in enumerate(CORE):
    y = 22 - i * 4.6
    ax.add_patch(FancyArrowPatch((12, y - 1.5), (12, y + 1.6), arrowstyle="-|>", mutation_scale=5, color=C_CORE, lw=0.8))
    ax.text(15, y, p, ha="left", va="center", fontsize=6)
ax.text(22, 1.5, "Olink and SomaScan", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0.5, dy_mm=-2)

# ------------------------------------------------------------------ (B) Olink, UK Biobank
o = NUM["olink_combined"]
order_b = ["RNASET2", "ADA2", "IGF2R", "RNASE6", "CPVL", "PLA2G15", "CTSC"]
ax = mm_axes(fig, 63, 10, 37, 44)
style_axes(ax)
for i, p in enumerate(order_b):
    y = len(order_b) - 1 - i
    d = o[p]
    col = C_CORE if p in CORE else C_OTH
    ax.plot([d["ci_low_n77"], d["ci_high_n77"]], [y, y], color=col, lw=1.0, zorder=2)
    ax.scatter([d["beta_n77"]], [y], s=14, color=col, lw=0, zorder=3)
    ax.text(0.445, y, f"{d['mlog10p1']:.0f}", ha="right", va="center", fontsize=5.5)
ax.text(0.445, len(order_b) - 0.35, "−log$_{10}$P", ha="right", va="bottom", fontsize=5.5)
ax.set_yticks(range(len(order_b)))
ax.set_yticklabels(order_b[::-1])
ax.tick_params(axis="y", length=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_xlim(0, 0.45)
ax.set_xticks([0, 0.1, 0.2, 0.3])
ax.set_ylim(-0.6, len(order_b) - 0.4)
ax.set_xlabel("Olink effect of N77 (SD per SD of dosage)")
ax.text(0.19, len(order_b) - 0.35, "UK Biobank, Olink", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-17, dy_mm=3.0)

# ------------------------------------------------------------------ (C) SomaScan, rs2187668 T allele
s = NUM["somascan"]
fl = NUM["fenland"]
order_c = ["RNASET2", "ADA2", "IGF2R", "RNASE6", "CPVL", "CTSC"]
ax = mm_axes(fig, 117, 10, 53, 44)
style_axes(ax)
off = {"AGES": 0.22, "INTERVAL": 0.0, "Fenland": -0.22}
col = {"AGES": C_AGES, "INTERVAL": C_INT, "Fenland": C_FEN}
for i, p in enumerate(order_c):
    y = len(order_c) - 1 - i
    if p in CORE:
        ax.add_patch(Rectangle((-6.2, y - 0.45), 14.1, 0.9, fc=PAL["faint"], ec="none", zorder=0))
    for v in s.values():
        if v["protein"] == p:
            c = col[v["cohort"]]
            ax.scatter([v["rs2187668_z_T"]], [y + off[v["cohort"]]], s=13, marker="o",
                       facecolor=c if v["cis_valid"] else "white", edgecolor=c, lw=0.7, zorder=3)
    # Fenland cis status was not assessed; an aptamer that is the same SOMAmer as an INTERVAL aptamer without a cis
    # association (CPVL, CTSC) is drawn open like it
    fen_open = fl[p].get("interval_cis_valid") is False
    ax.scatter([fl[p]["z"]], [y + off["Fenland"]], s=13, marker="o", facecolor="white" if fen_open else C_FEN,
               edgecolor=C_FEN, lw=0.7, zorder=3)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(order_c)))
ax.set_yticklabels(order_c[::-1])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-6.2, 7.9)
ax.set_xticks([-6, -4, -2, 0, 2, 4, 6])
ax.set_xticklabels(["−6", "−4", "−2", "0", "2", "4", "6"])
ax.set_ylim(-0.6, len(order_c) - 0.4)
ax.set_xlabel("DR3 tag rs2187668 T allele (z)")
ax.text(0.85, len(order_c) - 0.35, "SomaScan, three cohorts", ha="center", va="bottom", fontsize=6)
hand = [Line2D([], [], marker="o", ls="", markersize=3.6, markerfacecolor=col[k], markeredgecolor=col[k], label=k)
        for k in ["AGES", "INTERVAL", "Fenland"]]
hand.append(Line2D([], [], marker="o", ls="", markersize=3.6, markerfacecolor="white", markeredgecolor=INK,
                   markeredgewidth=0.7, label="no cis association"))
ax.legend(handles=hand, loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=5.5, handletextpad=0.1,
          borderaxespad=0.2, labelspacing=0.25)
panel_letter(fig, ax, "C", dx_mm=-15, dy_mm=3.0)

audit_text(fig)
SITE.mkdir(parents=True, exist_ok=True)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
