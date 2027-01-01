#!/usr/bin/env python3
"""Figure 1: the census of paralog dependencies after one-copy arm loss and the four pairs of the bet."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
SITE = A.parents[1] / "site" / "assets" / "figures" / "arm-loss-paralogs"
sl = pd.read_csv(R / "sl_pairs.tsv", sep="\t")
foc = pd.read_csv(R / "focus_pairs.tsv", sep="\t").set_index(["A", "B"])
per = pd.read_csv(R / "title_pairs_per_line.tsv", sep="\t")
pa = pd.read_csv(A / "prior_art_status.tsv", sep="\t")

TITLE = [("CRKL", "CRK", "22q"), ("RBBP4", "RBBP7", "1p"), ("RBM26", "RBM27", "13q"), ("CUL4A", "CUL4B", "13q")]
PUB = [("PPP2CB", "PPP2CA", "8p"), ("NDEL1", "NDE1", "17p"), ("VPS4B", "VPS4A", "18q"), ("BTRC", "FBXW11", "10q")]
NEG = [("MTAP", "PRMT5", "9p"), ("FOCAD", "PELO", "9p")]
C_TITLE, C_PUB, C_NEW, C_FAIL = PAL["magenta"], PAL["blue"], PAL["violet_mid"], PAL["mid2"]
published = set(zip(pa.loc[pa["status"] == "published", "A"], pa.loc[pa["status"] == "published", "B"]))
title_set = {(a, b) for a, b, _ in TITLE}


def colour_of(a, b, passed):
    if (a, b) in title_set:
        return C_TITLE
    if not passed:
        return C_FAIL
    return C_PUB if (a, b) in published else C_NEW


fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 4, 60, 40, 38)
ax.set_xlim(0, 40)
ax.set_ylim(0, 38)
ax.axis("off")


def chrom(x, y, w, h, fc, ls="-", ec=INK):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.6", fc=fc, ec=ec, lw=0.6, ls=ls))


# two copies of the arm carrying the partner; one is lost
chrom(2, 27, 15, 3.4, PAL["light"])
chrom(2, 21.5, 15, 3.4, "white", ls=(0, (2, 1.5)), ec=PAL["ink2"])
for yy, fc in ((27, C_TITLE), (21.5, "white")):
    ax.add_patch(FancyBboxPatch((9, yy), 2.2, 3.4, boxstyle="square,pad=0", fc=fc, ec=INK if fc != "white" else PAL["ink2"],
                                lw=0.5, ls="-" if fc != "white" else (0, (2, 1.5))))
ax.text(10.1, 32.0, gene("CRKL"), ha="center", va="bottom", fontsize=6.5)
ax.text(18.2, 28.7, "22q", ha="left", va="center", fontsize=6)
ax.text(18.2, 23.2, "lost", ha="left", va="center", fontsize=6)
# paralog on another chromosome, both copies kept
chrom(2, 9, 15, 3.4, PAL["light"])
chrom(2, 3.5, 15, 3.4, PAL["light"])
for yy in (9, 3.5):
    ax.add_patch(FancyBboxPatch((6, yy), 2.2, 3.4, boxstyle="square,pad=0", fc=C_PUB, ec=INK, lw=0.5))
ax.text(7.1, 14.0, gene("CRK"), ha="center", va="bottom", fontsize=6.5)
ax.text(18.2, 7.0, "paralog", ha="left", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((25.5, 23.5), (25.5, 10.5), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=INK))
ax.text(27, 17.0, "more\ndependent", ha="left", va="center", fontsize=6, linespacing=1.15)
panel_letter(fig, ax, "A", dx_mm=-3.5, dy_mm=-1.0)

# ---------------------------------------------------------------- B: volcano of the 218 reference pairs
ax = mm_axes(fig, 58, 63, 46, 34)
style_axes(ax)
y = -np.log10(sl["fdr_loss"].clip(lower=1e-20))
order = np.argsort([0 if not p else (2 if (a, b) in title_set else 1) for a, b, p in zip(sl["A"], sl["B"], sl["pass"])], kind="stable")
for i in order:
    r = sl.iloc[i]
    ax.scatter(r["d_loss"], y.iloc[i], s=9 if (r["A"], r["B"]) in title_set else 5, c=colour_of(r["A"], r["B"], r["pass"]),
               lw=0.3 if (r["A"], r["B"]) in title_set else 0, edgecolors=INK, zorder=3)
ax.axvline(-0.05, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.axhline(-np.log10(0.05), color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
lab = {("CRKL", "CRK"): (-0.21, 9.0), ("RBBP4", "RBBP7"): (-0.24, 3.4), ("RBM26", "RBM27"): (-0.20, 13.5), ("CUL4A", "CUL4B"): (0.005, 7.2)}
for (a, b), (tx, ty) in lab.items():
    r = sl[(sl["A"] == a) & (sl["B"] == b)].iloc[0]
    ax.annotate(gene(b), (r["d_loss"], -np.log10(r["fdr_loss"])), (tx, ty), fontsize=6, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=1.5))
ax.set_xlim(-0.46, 0.25)
ax.set_xticks([-0.4, -0.2, 0, 0.2])
ax.set_xticklabels(["−0.4", "−0.2", "0", "0.2"])
ax.set_ylim(-0.4, 17.5)
ax.set_xlabel("Change in dependency on the paralog\n(one-copy loss minus diploid)")
ax.set_ylabel("−log$_{10}$ FDR")
h = [ax.scatter([], [], s=6, c=c, lw=0) for c in (C_PUB, C_NEW, C_FAIL)]
ax.legend(h, ["passes, published", "passes, not in\nmain text", "does not pass"], loc="upper right", bbox_to_anchor=(1.02, 1.04),
          fontsize=5.5, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-9.5)

# ---------------------------------------------------------------- C: forest of changes with 95% CI
ax = mm_axes(fig, 134, 63, 35, 34)
style_axes(ax)
rows = [(a, b, arm, C_TITLE) for a, b, arm in TITLE] + [(a, b, arm, C_PUB) for a, b, arm in PUB] + [(a, b, arm, PAL["mid"]) for a, b, arm in NEG]
ys = np.arange(len(rows))[::-1].astype(float)
ys[:4] += 1.0
ys[4:8] += 0.5
for yy, (a, b, arm, c) in zip(ys, rows):
    f = foc.loc[(a, b)]
    ax.plot([f["d_lo"], f["d_hi"]], [yy, yy], color=INK, lw=0.6, zorder=2)
    ax.scatter(f["d_loss"], yy, s=11, c=c, edgecolors=INK, lw=0.3, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(ys)
ax.set_yticklabels([f"{gene(a)} → {gene(b)} ({arm})" for a, b, arm, _ in rows], fontsize=5.6)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.42, 0.07)
ax.set_xticks([-0.4, -0.2, 0])
ax.set_xticklabels(["−0.4", "−0.2", "0"])
ax.set_xlabel("Change in dependency (95% CI)")
ax.set_ylim(-0.7, ys.max() + 0.7)
panel_letter(fig, ax, "C", dx_mm=-35.5)

# ---------------------------------------------------------------- D: per-line scores for the four pairs
rng = np.random.default_rng(1)
x0 = 14
ylo = np.floor(per.loc[per["state"].isin(["diploid", "loss"]), "resid_chronos_B"].min() * 10) / 10 - 0.05
for k, (a, b, arm) in enumerate(TITLE):
    ax = mm_axes(fig, x0 + k * 25.5, 11, 19, 34)
    style_axes(ax)
    d = per[(per["A"] == a) & (per["B"] == b)]
    for j, (state, c) in enumerate((("diploid", PAL["blue_light"]), ("loss", PAL["magenta_light"]))):
        v = d.loc[d["state"] == state, "resid_chronos_B"].dropna().values
        xj = j + rng.uniform(-0.22, 0.22, len(v))
        ax.scatter(xj, v, s=1.2, c=c, lw=0, zorder=2, rasterized=False)
        q1, q2, q3 = np.percentile(v, [25, 50, 75])
        ax.add_patch(FancyBboxPatch((j - 0.3, q1), 0.6, q3 - q1, boxstyle="square,pad=0", fc="none", ec=INK, lw=0.6, zorder=3))
        ax.plot([j - 0.3, j + 0.3], [q2, q2], color=INK, lw=1.0, zorder=4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["diploid", "one-copy\nloss"], fontsize=5.6)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(ylo, 0.65)
    ax.set_title(f"{gene(a)} ({arm}) → {gene(b)}", fontsize=6.2, pad=3)
    if k == 0:
        ax.set_ylabel("Dependency score of the paralog\n(adjusted Chronos)")
        panel_letter(fig, ax, "D", dx_mm=-11.5, dy_mm=3.5)
    else:
        ax.set_yticklabels([])

# ---------------------------------------------------------------- E: RNAi against CRISPR for the passing pairs
ax = mm_axes(fig, 129, 11, 40, 34)
style_axes(ax)
p = sl[sl["pass"] & sl["d_rnai"].notna()]
for _, r in p.iterrows():
    t = (r["A"], r["B"]) in title_set
    ax.scatter(r["d_loss"], r["d_rnai"], s=10 if t else 6, c=colour_of(r["A"], r["B"], True), edgecolors=INK, lw=0.3 if t else 0, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
lab = {("CRKL", "CRK"): (-0.135, -0.205), ("RBBP4", "RBBP7"): (-0.29, -0.06), ("CUL4A", "CUL4B"): (-0.075, 0.035)}
for (a, b), (tx, ty) in lab.items():
    r = sl[(sl["A"] == a) & (sl["B"] == b)].iloc[0]
    ax.annotate(gene(b), (r["d_loss"], r["d_rnai"]), (tx, ty), fontsize=6, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=1.5))
ax.set_xlim(-0.46, 0.03)
ax.set_ylim(-0.31, 0.06)
ax.set_xlabel("Change, CRISPR (Chronos)")
ax.set_ylabel("Change, RNAi (DEMETER2)")
panel_letter(fig, ax, "E", dx_mm=-10.5, dy_mm=3.5)

audit_text(fig)
save(fig, str(A / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
