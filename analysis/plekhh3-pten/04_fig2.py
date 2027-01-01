#!/usr/bin/env python3
"""Figure 2: the PLEKHH3 link across datasets, and what it is not.

Reads results/ and numbers.json only. Writes figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "plekhh3-pten"
MAG, BLUE, GREY, DARK = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["ink2"]
N = json.loads((HERE / "numbers.json").read_text())
nb = pd.read_csv(RES / "neighbours.tsv", sep="\t")
k1 = pd.read_csv(RES / "k562_plekhh3_row.tsv", sep="\t")
kp = pd.read_csv(RES / "k562_pten_row.tsv", sep="\t")
rng = np.random.default_rng(11)   # jitter only

fig = new_figure(height_mm=58)

# ---------------------------------------------------------------- (A) PTEN and PLEKHA1 in PLEKHH3's row, five datasets
ax = mm_axes(fig, 26, 12, 30, 40)
style_axes(ax)
sets = [("DepMap 24Q4", "dm24_gls"), ("DepMap 26Q1", "dm26_gls"), ("Sanger screens", "ps"),
        ("K562 Perturb-seq", "k562"), ("HAP1 interactions", "qgi")]
for i, (lab, key) in enumerate(sets):
    yv = len(sets) - 1 - i
    ax.axhline(yv, color=PAL["faint"], lw=3.5, zorder=0)
    for g, col, dy in (("PLEKHA1", BLUE, 0.13), ("PTEN", MAG, -0.13)):
        k = f"{key}_{g}_z"
        if k in N:
            ax.scatter([N[k]], [yv + dy], s=14, color=col, lw=0, zorder=2)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_yticks(range(len(sets)))
ax.set_yticklabels([s[0] for s in sets][::-1])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.5, 14.5)
ax.set_xticks([0, 5, 10])
ax.set_ylim(-0.6, len(sets) - 0.4)
ax.set_xlabel("Similarity to " + gene("PLEKHH3") + " (z)")
ax.scatter([], [], s=14, color=BLUE, lw=0, label=gene("PLEKHA1"))
ax.scatter([], [], s=14, color=MAG, lw=0, label=gene("PTEN"))
ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.36), fontsize=6, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, ax, "A", dx_mm=-24.5, dy_mm=1.0)

# ---------------------------------------------------------------- (B) genes within 1 Mb of PLEKHH3
ax = mm_axes(fig, 70, 12, 26, 40)
style_axes(ax)
for i, p in enumerate(["PTEN", "PLEKHA1"]):
    v = nb[f"gls_z_{p}"].values
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=4, color=GREY, lw=0, zorder=1)
    ax.plot([i - 0.3, i + 0.3], [N[f"bg_z_{p}_p99"]] * 2, color=DARK, lw=0.6, ls=(0, (2, 1.5)), zorder=2)
    ax.scatter([i], [N[f"nb_focal_z_{p}"]], s=16, color=MAG, lw=0, zorder=3)
ax.text(0.0, N["nb_focal_z_PTEN"] + 0.9, gene("PLEKHH3"), ha="center", va="bottom", fontsize=6)
ax.text(1.0, N["nb_focal_z_PLEKHA1"] - 0.9, gene("PLEKHH3"), ha="center", va="top", fontsize=6)
ax.set_xticks([0, 1])
ax.set_xticklabels([gene("PTEN"), gene("PLEKHA1")])
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(-4, 15)
ax.set_yticks([0, 5, 10, 15])
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_ylabel("Co-essentiality with partner (z)")
panel_letter(fig, ax, "B", dx_mm=-9.5, dy_mm=1.0)

# ---------------------------------------------------------------- (C) K562: perturbations most similar to PLEKHH3 knockdown
ax = mm_axes(fig, 116, 12, 20, 40)
style_axes(ax)
top = k1.head(8).iloc[::-1]
signalling = {"SHC1", "SHOC2", "MAPK1", "INPPL1", "PTPN11", "GAB2"}
cols = [MAG if g == "PTEN" else (BLUE if g in signalling else GREY) for g in top.gene]
ax.barh(range(len(top)), top.z, color=cols, height=0.7, lw=0)
ax.set_yticks(range(len(top)))
ax.set_yticklabels([gene(g) for g in top.gene], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 5)
ax.set_xticks([0, 2, 4])
ax.set_xlabel("Similarity to\n" + gene("PLEKHH3") + " knockdown (z)")
panel_letter(fig, ax, "C", dx_mm=-13.0, dy_mm=1.0)

# ---------------------------------------------------------------- (D) K562: PLEKHH3 in PTEN's own row
ax = mm_axes(fig, 148, 12, 21, 40)
style_axes(ax)
ax.plot(kp["rank"], kp.z, color=GREY, lw=0.9, zorder=1)
sig = kp[kp.gene.isin(signalling)]
ax.scatter(sig["rank"], sig.z, s=8, color=BLUE, lw=0, zorder=2)
r = kp[kp.gene == "PLEKHH3"].iloc[0]
ax.scatter([r["rank"]], [r.z], s=16, color=MAG, lw=0, zorder=3)
ax.text(r["rank"] / 1.6, r.z - 0.35, gene("PLEKHH3"), ha="right", va="top", fontsize=6)
ax.set_xscale("log")
ax.set_xlim(0.7, 8000)
ax.set_xticks([1, 10, 100, 1000])
ax.set_xticklabels(["1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_ylim(-4, 6)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlabel("Rank in " + gene("PTEN") + "\nknockdown row")
ax.set_ylabel("Similarity (z)", labelpad=1)
panel_letter(fig, ax, "D", dx_mm=-8.5, dy_mm=1.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", SITE / "fig2.png")
print("fig2 written")
