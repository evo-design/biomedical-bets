#!/usr/bin/env python3
"""Figure 1: the 1p32 risk allele raises hyperparathyroidism and calcium in several cohorts and ancestries, but not
renal secondary hyperparathyroidism, and parathyroid endpoints are its only strong associations in FinnGen.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

R = A / "results"
N = json.load(open(A / "numbers.json"))
SITE = A.parents[1] / "site" / "assets" / "figures" / "parathyroid-1p32"
EUR_C, AFR_C = PAL["blue"], PAL["violet"]

fig = new_figure(height_mm=118)


# (A) Expected direction of each blood measure under three causes of high calcium or PTH, and the risk allele.
ax = mm_axes(fig, 21, 64, 31, 30)
ax.set_xlim(-0.5, 3.5)
ax.set_ylim(-0.6, 3.6)
ax.axis("off")
rows = ["PTH", "Calcium", "Phosphate", "Kidney function"]
cols = ["Parathyroid-driven", "Kidney-driven", "Calcium from\nelsewhere", "1p32 risk allele"]
expected = [  # +1 up, -1 down, 0 unchanged; rows top to bottom; the three causes (schematic)
    [1, 1, -1],
    [1, -1, 1],
    [-1, 1, 1],
    [0, -1, 0],
]


def observed(x):  # sign of the risk allele's effect when p < 0.05, else unchanged
    return int(np.sign(x["beta"])) if x["p"] < 0.05 else 0


obs = [observed(N["pth"]["ukb_olink"]), observed(N["calcium"]["ukb_eur"]), observed(N["phosphate"]["ukb"]),
       observed(N["other"]["egfr_mvp"])]  # kidney function: eGFR in MVP European-ancestry veterans
pattern = [e + [o] for e, o in zip(expected, obs)]
ax.axvspan(2.55, 3.45, color=PAL["magenta_light"], lw=0, zorder=0)
for i, rname in enumerate(rows):
    y = 3 - i
    ax.text(-0.6, y, rname, ha="right", va="center", fontsize=6)
    for j in range(4):
        v = pattern[i][j]
        col = PAL["magenta"] if j == 3 else PAL["ink2"]
        if v == 0:
            ax.plot([j - 0.17, j + 0.17], [y, y], color=col, lw=1.2, solid_capstyle="butt")
        else:
            ax.plot(j, y, marker="^" if v > 0 else "v", ms=5.5, color=col, mec="none", ls="none")
for j, c in enumerate(cols):
    ax.text(j, 3.75, c, rotation=55, ha="left", va="bottom", fontsize=6, rotation_mode="anchor")
panel_letter(fig, ax, "A", dx_mm=-19, dy_mm=14)


# (B) Regional association: FinnGen hyperparathyroidism and MVP African-ancestry calcium.
T = pd.read_csv(R / "region_tracks.tsv", sep="\t")
lead_mb = N["lead_pos38"] / 1e6
tracks = [("FinnGen hyperparathyroidism", "FinnGen, hyperparathyroidism", EUR_C),
          ("MVP AFR calcium", "MVP African ancestry, calcium", AFR_C)]
axes_b = []
for k, (tname, label, col) in enumerate(tracks):
    a = mm_axes(fig, 66, 89 - k * 23, 52, 19)
    style_axes(a)
    d = T[T.track == tname]
    a.scatter(d.pos / 1e6, d.mlogp, s=1.2, color=PAL["mid"], lw=0, rasterized=True, zorder=2)
    top = d.loc[d.mlogp.idxmax()]
    a.scatter([top.pos / 1e6], [top.mlogp], s=10, color=col, lw=0, zorder=3)
    a.axvline(lead_mb, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    a.set_xlim(48.0, 54.0)
    a.set_ylim(0, max(d.mlogp) * 1.32)
    a.set_ylabel("$-$log$_{10}$ p")
    a.text(48.15, max(d.mlogp) * 1.32, label, fontsize=6, va="top")
    if k == 0:
        a.set_xticklabels([])
    else:
        a.set_xlabel("Chromosome 1 position (Mb, GRCh38)")
    axes_b.append(a)
panel_letter(fig, axes_b[0], "B", dx_mm=-10)


def forest(ax, items, xlabel, log=False, xlim=None, ref=0.0):
    """items: list of (label, estimate, lo, hi, color, marker)."""
    n = len(items)
    for i, (lab, est, lo, hi, col, mk) in enumerate(items):
        y = n - 1 - i
        ax.plot([lo, hi], [y, y], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
        ax.plot(est, y, marker=mk, ms=4.2, color=col, mec="none", zorder=3)
    ax.axvline(ref, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.set_yticks(range(n))
    ax.set_yticklabels([it[0] for it in items][::-1])
    ax.set_ylim(-0.6, n - 0.4)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    if log:
        ax.set_xscale("log")
    if xlim:
        ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel)


# (C) Hyperparathyroidism odds ratios.
h = N["hpt"]
ax = mm_axes(fig, 141, 66, 28, 42)
style_axes(ax)
items = [
    ("FinnGen", h["finngen"], EUR_C, "o"),
    ("UK Biobank", h["ukb_e21"], EUR_C, "o"),
    ("MVP European", h["mvp_eur"], EUR_C, "o"),
    ("MVP African", h["mvp_afr"], AFR_C, "D"),
    ("MVP Hispanic", h["mvp_amr"], AFR_C, "D"),
]
forest(ax, [(l, d["or"], d["or_lo95"], d["or_hi95"], c, m) for l, d, c, m in items], "Odds ratio per allele",
       log=True, xlim=(0.8, 6.5), ref=1.0)
ax.set_xticks([1, 2, 4])
ax.set_xticklabels(["1", "2", "4"])
ax.minorticks_off()
panel_letter(fig, ax, "C", dx_mm=-22)


# (D) Calcium.
c = N["calcium"]
ax = mm_axes(fig, 27, 12, 30, 40)
style_axes(ax)
items = [
    ("UK Biobank", c["ukb_eur"], EUR_C, "o"),
    ("MVP European", c["mvp_eur"], EUR_C, "o"),
    ("BioVU", c["biovu"], EUR_C, "o"),
    ("MVP African", c["mvp_afr"], AFR_C, "D"),
    ("UK Biobank African", c["ukb_afr"], AFR_C, "D"),
    ("MVP Hispanic", c["mvp_amr"], AFR_C, "D"),
]
forest(ax, [(l, d["beta"], d["lo95"], d["hi95"], col, m) for l, d, col, m in items], "Calcium (SD per allele)",
       xlim=(-0.05, 0.4))
ax.set_xticks([0, 0.1, 0.2, 0.3])
panel_letter(fig, ax, "D", dx_mm=-24)


# (E) Non-renal (phecode 252.1) against renal secondary hyperparathyroidism (phecode 588.2) in MVP.
rs = N["renal_split"]
ax = mm_axes(fig, 76, 12, 34, 40)
style_axes(ax)
groups = [("European", rs["eur"], EUR_C, "o"), ("African", rs["afr"], AFR_C, "D"), ("All", rs["all"], EUR_C, "o")]
for g, (lab, d, col, mk) in enumerate(groups):
    for k, (b, s, filled) in enumerate([(d["logor_252_1"], d["se_252_1"], True), (d["logor_588_2"], d["se_588_2"], False)]):
        x = g + (-0.15 if k == 0 else 0.15)
        ax.plot([x, x], [np.exp(b - 1.96 * s), np.exp(b + 1.96 * s)], color=col, lw=0.9, solid_capstyle="butt")
        ax.plot(x, np.exp(b), marker=mk, ms=4.2, color=col if filled else "white", mec=col, mew=0.8)
ax.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yscale("log")
ax.set_ylim(0.75, 2.2)
ax.set_yticks([0.8, 1, 1.5, 2])
ax.set_yticklabels(["0.8", "1", "1.5", "2"])
ax.minorticks_off()
ax.set_xticks(range(3))
ax.set_xticklabels([g[0] for g in groups])
ax.set_xlim(-0.5, 2.5)
ax.set_ylabel("Odds ratio per allele")
ax.set_xlabel("MVP ancestry group")
ax.plot([], [], marker="o", ms=4, color=PAL["ink2"], ls="none", label="Non-renal (252.1)")
ax.plot([], [], marker="o", ms=4, color="white", mec=PAL["ink2"], mew=0.8, ls="none", label="Renal secondary (588.2)")
ax.legend(loc="upper right", fontsize=6, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, ax, "E", dx_mm=-11)


# (F) FinnGen phenome-wide associations of the lead.
P = pd.read_csv(R / "finngen_phewas.tsv", sep="\t")   # the browser reports values only where p < 0.05
cats = sorted(P.category.unique(), key=lambda s: (s.split(" ")[0], s))
order = {k: i for i, k in enumerate(cats)}
P["ci"] = P.category.map(order)
P = P.sort_values(["ci", "phenocode"]).reset_index(drop=True)
P["x"] = np.arange(len(P))
para = P.phenocode.isin(["E4_HYPERPARA", "E4_PARATHYRO", "CD2_BENIGN_PARATHYROID", "E4_PARANAS"])
sig = P.pval < 1e-5
ax = mm_axes(fig, 126, 12, 43, 40)
style_axes(ax)
shade = np.where(P.ci % 2 == 0, PAL["mid"], PAL["mid2"])
base = ~(para | sig) & P.pval.notna()
ax.scatter(P.x[base], P.mlogp[base], s=2.0, c=shade[base], lw=0, rasterized=True)
ax.scatter(P.x[sig & ~para], P.mlogp[sig & ~para], s=8, color=PAL["ink2"], lw=0)
para = para & P.pval.notna()
ax.scatter(P.x[para], P.mlogp[para], s=10, color=PAL["magenta"], lw=0, zorder=3)
ax.axhline(5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xlim(-20, len(P) + 20)
ax.set_ylim(0, P.mlogp.max() * 1.1)
ax.set_xticks([])
ax.set_xlabel("FinnGen endpoints by category")
ax.set_ylabel("$-$log$_{10}$ p")
panel_letter(fig, ax, "F", dx_mm=-10)

audit_text(fig)
save(fig, str(A / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(A / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
