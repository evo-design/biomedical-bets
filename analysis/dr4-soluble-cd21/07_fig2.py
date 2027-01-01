#!/usr/bin/env python3
"""Figure 2: the CD21 signal is HLA-DR4 itself. The residues of the Olink lead markers occur only in DRB1*04 alleles,
and in three cohorts measured on other assays the CD21 association of each MHC SNP tracks that SNP's correlation with
DR4. Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

RES, FIG = HERE / "results", HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "dr4-soluble-cd21"
NUM = json.load(open(HERE / "numbers.json"))
RESID = pd.read_csv(RES / "drb1_residues.tsv", sep="\t", dtype=str)
RESID["eur_freq"] = RESID["eur_freq"].astype(float)
SNP = pd.read_csv(RES / "xplat_snps.tsv.gz", sep="\t")
C_DR4 = PAL["magenta"]
MIN_FREQ = 0.01

fig = new_figure(66)

# ------------------------------------------------------------------ (A) residues of common DRB1 groups
r = RESID[(RESID["eur_freq"] >= MIN_FREQ) & ~RESID[["pos_minus24", "pos13", "pos33"]].isin(["?"]).any(axis=1)]
r = r.reset_index(drop=True)
ax = mm_axes(fig, 14, 8, 22, 52)
ax.set_xlim(-0.5, 3.6); ax.set_ylim(len(r) - 0.5, -1.6); ax.axis("off")
for i, row in r.iterrows():
    dr4 = row["drb1_group"].startswith("04:")
    for j, col in enumerate(["pos_minus24", "pos13", "pos33"]):
        if dr4:
            ax.add_patch(Rectangle((j - 0.45, i - 0.42), 0.9, 0.84, fc=PAL["magenta_light"], ec="none", zorder=1))
        ax.text(j, i, row[col], ha="center", va="center", fontsize=5.5, zorder=2)
    ax.text(-0.75, i, f"*{row['drb1_group']}", ha="right", va="center", fontsize=5.5)
    ax.add_patch(Rectangle((2.65, i - 0.3), 0.9 * row["eur_freq"] / r["eur_freq"].max(), 0.6,
                           fc=C_DR4 if dr4 else PAL["mid"], ec="none"))
for j, lab in enumerate(["−24", "13", "33"]):
    ax.text(j, -1.0, lab, ha="center", va="center", fontsize=5.5)
ax.text(3.1, -1.0, "freq.", ha="center", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-12, dy_mm=-1.0)

# ------------------------------------------------------------------ (B-D) z against correlation with DR4
coh = [("yang", "SomaScan, plasma"), ("csf", "SomaScan, spinal fluid"), ("ms", "Mass spectrometry, children")]
x0, w, gap = 50, 33, 10
for k, (key, title) in enumerate(coh):
    ax = mm_axes(fig, x0 + k * (w + gap), 12, w, 44)
    style_axes(ax)
    d = SNP[SNP["cohort"] == key]
    ax.scatter(d["r_alt_dr4"], d["z_alt"], s=1.2, color=PAL["mid"], lw=0, rasterized=True, zorder=2)
    zt = NUM["cohorts"][key]["tag_z"]
    xs = np.array([-1, 1])
    ax.plot(xs, xs * zt, color=C_DR4, lw=0.8, zorder=3)
    ax.scatter([1.0], [zt], s=10, color=C_DR4, lw=0, zorder=4)
    lim = max(4.5, abs(d["z_alt"]).max() * 1.05)
    ax.set_ylim(-lim, lim)
    ax.set_xlim(-1.05, 1.05)
    ax.set_xticks([-1, 0, 1]); ax.set_xticklabels(["−1", "0", "1"])
    ax.axhline(0, color=INK, lw=0.4, zorder=1)
    ax.axvline(0, color=INK, lw=0.4, zorder=1)
    ax.text(0, lim * 1.08, title, ha="center", va="bottom", fontsize=6)
    if k == 0:
        ax.set_ylabel("CD21 association (z)")
    ax.set_xlabel("Correlation with DR4")
    panel_letter(fig, ax, "BCD"[k], dx_mm=-8, dy_mm=3.2)

audit_text(fig)
SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
