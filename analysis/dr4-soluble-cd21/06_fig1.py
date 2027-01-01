#!/usr/bin/env python3
"""Figure 1: HLA-DR4 carriers have lower soluble CD21 in UK Biobank Olink data, in every sensitivity analysis, and on
SomaScan and mass spectrometry in four other cohorts; DR4 also lowers a few other B-cell proteins.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

RES, FIG = HERE / "results", HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "dr4-soluble-cd21"
NUM = json.load(open(HERE / "numbers.json"))
K = pd.read_csv(RES / "krishna_cr2.tsv", sep="\t", dtype={"conditioned_on": str}).fillna({"conditioned_on": ""})
LED = pd.read_csv(RES / "krishna_dr4_led.tsv", sep="\t", dtype={"conditioned_on": str}).fillna({"conditioned_on": ""})
C_DR4, C_OTH, C_OL, C_SS, C_MS = PAL["magenta"], PAL["mid"], PAL["violet"], PAL["blue"], PAL["sage"]

fig = new_figure(118)

# ------------------------------------------------------------------ (A) schematic
ax = mm_axes(fig, 2, 62, 52, 46)
ax.set_xlim(0, 52); ax.set_ylim(0, 46); ax.axis("off")
rng = np.random.default_rng(7)
for x0, n_free, lab in [(13, 11, "other DRB1 alleles"), (39, 6, "DR4 carrier")]:
    ax.add_patch(Circle((x0, 30), 6.2, fc=PAL["blue_light"], ec=INK, lw=0.6, zorder=2))
    ax.text(x0, 30, "B cell", ha="center", va="center", fontsize=6, zorder=3)
    for ang in np.linspace(0, 2 * np.pi, 10, endpoint=False):
        x1, y1 = x0 + 6.2 * np.cos(ang), 30 + 6.2 * np.sin(ang)
        x2, y2 = x0 + 8.0 * np.cos(ang), 30 + 8.0 * np.sin(ang)
        ax.plot([x1, x2], [y1, y2], color=C_DR4, lw=0.8, zorder=1)
        ax.add_patch(Circle((x2, y2), 0.55, fc=C_DR4, ec="none", zorder=1))
    pts = []
    while len(pts) < n_free:
        x, y = rng.uniform(x0 - 10, x0 + 10), rng.uniform(9.5, 18.5)
        if all((x - a) ** 2 + (y - b) ** 2 > 6 for a, b in pts):
            pts.append((x, y))
    for x, y in pts:
        ax.plot([x - 0.9, x + 0.9], [y, y], color=C_DR4, lw=0.8)
        ax.add_patch(Circle((x + 0.9, y), 0.55, fc=C_DR4, ec="none"))
    ax.text(x0, 43.5, lab, ha="center", va="center", fontsize=6)
ax.add_patch(Rectangle((1, 8), 50, 12, fc=PAL["faint"], ec="none", zorder=0))
ax.text(26, 5.5, "soluble CD21 in blood", ha="center", va="center", fontsize=6)
ax.text(26, 1.5, "lower in DR4 carriers on three assays", ha="center", va="center", fontsize=6)
ax.annotate("CD21", (13 + 8.2 * np.cos(np.pi / 5 * 2), 30 + 8.2 * np.sin(np.pi / 5 * 2)), xytext=(3.5, 40.5),
            fontsize=6, ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=1, shrinkB=1))
panel_letter(fig, ax, "A", dx_mm=-0.5)

# ------------------------------------------------------------------ (B) Olink analyses
o = NUM["olink"]
rows_b = [
    ("discovery_pos33", "Discovery, position 33 His/Thr", "ST1"),
    ("combined_pos_minus24", "Discovery and replication, position −24 Phe", "ST11"),
    ("eur_replication", "European replication subset", "ST6"),
    ("classical_drb1_04", "Classical allele DRB1*04", "ST19"),
    ("without_hla_disease", "Without HLA-linked diseases", "ST4"),
    ("class1_adjusted", "Adjusted for class I alleles", "ST13"),
]
ax = mm_axes(fig, 118, 66, 50, 42)
style_axes(ax)
for i, (key, lab, tab) in enumerate(rows_b):
    d = o[key]
    y = len(rows_b) - 1 - i
    row = K[(K["table"] == tab) & (K["allele"] == d["allele"]) & (K["conditioned_on"] == "")].iloc[0]
    ax.plot([row["beta_CI_low"], row["beta_CI_high"]], [y, y], color=C_OL, lw=1.0, zorder=2)
    ax.scatter([row["beta"]], [y], s=14, color=C_OL, lw=0, zorder=3)
ax.set_yticks(range(len(rows_b)))
ax.set_yticklabels([f"{lab} ({o[k]['n']:,})" for k, lab, _ in rows_b][::-1])
ax.tick_params(axis="y", length=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_xlim(-0.16, 0.02)
ax.set_xticks([-0.15, -0.1, -0.05, 0])
ax.set_xticklabels(["−0.15", "−0.10", "−0.05", "0"])
ax.set_ylim(-0.6, len(rows_b) - 0.4)
ax.set_xlabel("CD21 effect of DR4, Olink (standardized)")
panel_letter(fig, ax, "B", dx_mm=-62)

# ------------------------------------------------------------------ (C) other assays, standardized
c = NUM["cohorts"]
rows_c = [
    ("UK Biobank, Olink, discovery", o["discovery_pos33"]["sd_per_allele"], o["discovery_pos33"]["sd_ci_low"],
     o["discovery_pos33"]["sd_ci_high"], o["discovery_pos33"]["n"], C_OL),
    ("UK Biobank, Olink, replication", o["eur_replication"]["sd_per_allele"], o["eur_replication"]["sd_ci_low"],
     o["eur_replication"]["sd_ci_high"], o["eur_replication"]["n"], C_OL),
    ("Fenland, SomaScan, plasma", c["fenland"]["sd_per_allele"], c["fenland"]["sd_ci_low"], c["fenland"]["sd_ci_high"],
     c["fenland"]["n"], C_SS),
    ("SomaScan, plasma", c["yang"]["sd_per_allele"], c["yang"]["sd_ci_low"], c["yang"]["sd_ci_high"], c["yang"]["n"], C_SS),
    ("SomaScan, spinal fluid", c["csf"]["sd_per_allele"], c["csf"]["sd_ci_low"], c["csf"]["sd_ci_high"], c["csf"]["n"], C_SS),
    ("Mass spectrometry, children", c["ms"]["sd_per_allele"], c["ms"]["sd_ci_low"], c["ms"]["sd_ci_high"], c["ms"]["n"], C_MS),
]
ax = mm_axes(fig, 46, 12, 36, 38)
style_axes(ax)
for i, (lab, m, lo, hi, n, col) in enumerate(rows_c):
    y = len(rows_c) - 1 - i
    ax.plot([lo, hi], [y, y], color=col, lw=1.0, zorder=2)
    ax.scatter([m], [y], s=14, color=col, lw=0, zorder=3)
ax.set_yticks(range(len(rows_c)))
ax.set_yticklabels([f"{r[0]} ({r[4]:,})" for r in rows_c][::-1])
ax.tick_params(axis="y", length=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_xlim(-0.32, 0.02)
ax.set_xticks([-0.3, -0.2, -0.1, 0])
ax.set_xticklabels(["−0.3", "−0.2", "−0.1", "0"])
ax.set_ylim(-0.6, len(rows_c) - 0.4)
ax.set_xlabel("CD21 change per DR4 allele (SD)")
panel_letter(fig, ax, "C", dx_mm=-43)

# ------------------------------------------------------------------ (D) other proteins whose first classical allele is DR4
first = LED[LED["conditioned_on"] == ""].copy()
first = first[first["allele"].str.startswith("HLA_DRB1_04")].sort_values("beta").reset_index(drop=True)
BCELL = {"CR2": "CD21 (CR2)", "FCRL1": "FCRL1"}
ax = mm_axes(fig, 118, 12, 50, 38)
style_axes(ax)
y = np.arange(len(first))[::-1]
cols = [C_DR4 if p in BCELL else C_OTH for p in first["protein"]]
ax.barh(y, first["beta"], height=0.7, color=cols, lw=0, zorder=2)
ax.set_yticks(y)
ax.set_yticklabels([BCELL.get(p, p) + ("" if a == "HLA_DRB1_04" else " (*" + a[-5:].replace("_", ":") + ")") for p, a in
                    zip(first["protein"], first["allele"])], fontsize=5.5)
for t, p in zip(ax.get_yticklabels(), first["protein"]):
    t.set_fontstyle("normal")
ax.tick_params(axis="y", length=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_xlim(-0.2, 0.2)
ax.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
ax.set_xticklabels(["−0.2", "−0.1", "0", "0.1", "0.2"])
ax.set_ylim(-0.7, len(first) - 0.3)
ax.set_xlabel("Effect of DRB1*04 allele, Olink (standardized)")
panel_letter(fig, ax, "D", dx_mm=-22)

audit_text(fig)
SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
