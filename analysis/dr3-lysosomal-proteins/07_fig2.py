#!/usr/bin/env python3
"""Figure 2: on SomaScan, the MHC associations of IGF2R, ADA2 and RNASE6 follow each SNP's correlation with DR3, and
this holds for the aptamers with a cis association but much less for CPVL and the CTSC aptamer without one.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

RES, FIG = HERE / "results", HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "dr3-lysosomal-proteins"
NUM = json.load(open(HERE / "numbers.json"))
SNP = pd.read_csv(RES / "zr_dr3_snps.tsv.gz", sep="\t")
TAGS = pd.read_csv(RES / "dr3_tags_1000g.tsv.gz", sep="\t")
R_TAG = float(TAGS.loc[TAGS["rsid"] == "rs2187668", "r_alt_dr3"].iloc[0])
CORE = ["IGF2R", "ADA2", "RNASE6"]
C_CORE, C_AGES, C_INT = PAL["magenta"], PAL["blue"], PAL["violet"]

fig = new_figure(62)

# ------------------------------------------------------------------ (A-C) z against correlation with DR3, AGES
x0, w, gap = 13, 30, 9
for k, prot in enumerate(CORE):
    key = [a for a, v in NUM["somascan"].items() if v["protein"] == prot and v["cohort"] == "AGES"][0]
    v = NUM["somascan"][key]
    name = f"{prot}__AGES_Soma__{v['accession']}"
    d = SNP[SNP["aptamer"] == name]
    if d.empty:
        raise RuntimeError(f"no SNPs for {name}")
    ax = mm_axes(fig, x0 + k * (w + gap), 12, w, 42)
    style_axes(ax)
    ax.scatter(d["r_alt_dr3"], d["z_alt"], s=1.2, color=PAL["mid"], lw=0, rasterized=True, zorder=2)
    slope = v["rs2187668_z_T"] / R_TAG
    xs = np.array([-1, 1])
    ax.plot(xs, xs * slope, color=C_CORE, lw=0.8, zorder=3)
    t = d[d["rsid"] == "rs2187668"].iloc[0]
    ax.scatter([t["r_alt_dr3"]], [t["z_alt"]], s=10, color=C_CORE, lw=0, zorder=4)
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(-8, 8)
    ax.set_xticks([-1, 0, 1]); ax.set_xticklabels(["−1", "0", "1"])
    ax.set_yticks([-8, -4, 0, 4, 8]); ax.set_yticklabels(["−8", "−4", "0", "4", "8"])
    ax.axhline(0, color=INK, lw=0.4, zorder=1)
    ax.axvline(0, color=INK, lw=0.4, zorder=1)
    ax.text(0, 8.6, f"{prot}, AGES", ha="center", va="bottom", fontsize=6)
    ax.text(-0.95, 6.6, f"r = {v['corr_z_r_dr3']:.2f}", ha="left", va="center", fontsize=5.5)
    if k == 0:
        ax.set_ylabel("Association with protein (z)")
    ax.set_xlabel("Correlation with DR3")
    panel_letter(fig, ax, "ABC"[k], dx_mm=-9, dy_mm=3.6)

# ------------------------------------------------------------------ (D) the same correlation for every aptamer file
order = ["IGF2R", "ADA2", "RNASE6", "CPVL", "CTSC"]
ax = mm_axes(fig, 136, 12, 34, 42)
style_axes(ax)
col = {"AGES": C_AGES, "INTERVAL": C_INT}
off = {"AGES": 0.15, "INTERVAL": -0.15}
for i, p in enumerate(order):
    y = len(order) - 1 - i
    seen = 0
    for v in NUM["somascan"].values():
        if v["protein"] != p:
            continue
        c = col[v["cohort"]]
        yy = y + off[v["cohort"]] + (0.12 if (p == "CTSC" and v["cohort"] == "AGES" and not v["cis_valid"]) else 0)
        ax.scatter([v["corr_z_r_dr3"]], [yy], s=13, facecolor=c if v["cis_valid"] else "white", edgecolor=c, lw=0.7,
                   zorder=3)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order[::-1])
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 0.85)
ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8])
ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8"])
ax.set_ylim(-0.6, len(order) - 0.4)
ax.set_xlabel("Fit to DR3 (r)")
hand = [Line2D([], [], marker="o", ls="", markersize=3.6, markerfacecolor=col[k], markeredgecolor=col[k], label=k)
        for k in ["AGES", "INTERVAL"]]
hand.append(Line2D([], [], marker="o", ls="", markersize=3.6, markerfacecolor="white", markeredgecolor=INK,
                   markeredgewidth=0.7, label="no cis association"))
ax.legend(handles=hand, loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=5.5, handletextpad=0.1,
          borderaxespad=0.2, labelspacing=0.25)
ax.text(0.425, len(order) - 0.35, "SomaScan, all files", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-13, dy_mm=3.6)

audit_text(fig)
SITE.mkdir(parents=True, exist_ok=True)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
