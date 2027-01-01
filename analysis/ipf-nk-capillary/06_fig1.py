#!/usr/bin/env python3
"""Figure 1: the IPF NK-gene deficit in bulk lung follows the alveolar capillary score.
Reads results/scores/, results/decomposition.tsv, results/controls.tsv and numbers.json only."""
import shutil

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, Wedge, Rectangle
from matplotlib.lines import Line2D

from common import *
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene

N = json.load(open(HERE / "numbers.json"))
DEC = pd.read_csv(RES / "decomposition.tsv", sep="\t").set_index("stratum")
CTRL = pd.read_csv(RES / "controls.tsv", sep="\t").set_index("stratum")
C_IPF, C_HC = PAL["magenta"], PAL["mid"]
LABEL = {"GSE47460-GPL14550": "GSE47460 GPL14550", "GSE47460-GPL6480": "GSE47460 GPL6480", "GSE32537": "GSE32537",
         "GSE150910-LTRC": "GSE150910 LTRC", "GSE150910-nonLTRC": "GSE150910 other sites", "GSE134692": "GSE134692",
         "GSE10667": "GSE10667", "GSE110147": "GSE110147", "GSE124685": "GSE124685", "GSE213001": "GSE213001"}
ORDER = DECOMP_STRATA  # LTRC strata first, then the other sites

fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 2, 64, 50, 42)
ax.set_xlim(0, 100)
ax.set_ylim(0, 84)
ax.set_aspect("equal")
ax.axis("off")
rng = np.random.default_rng(3)


def alveolus(cx, cy, r, cap_arcs, n_nk, scar=False):
    if scar:
        ax.add_patch(Ellipse((cx + 2, cy - 3), 2.5 * r, 2.0 * r, color=PAL["wheat"], lw=0, zorder=1))
    for a0, a1 in cap_arcs:
        ax.add_patch(Wedge((cx, cy), r + 5, a0, a1, width=4.2, color=PAL["blue_light"], lw=0, zorder=2))
    ax.add_patch(Circle((cx, cy), r, facecolor="white", edgecolor=INK, lw=0.5, zorder=3))
    # NK cells inside the capillary band
    arcs = [(a0, a1) for a0, a1 in cap_arcs]
    tot = sum(a1 - a0 for a0, a1 in arcs)
    angles = np.sort(rng.uniform(0, tot, n_nk))
    for t in angles:
        for a0, a1 in arcs:
            if t <= a1 - a0:
                th = np.deg2rad(a0 + t)
                break
            t -= a1 - a0
        ax.add_patch(Circle((cx + (r + 2.9) * np.cos(th), cy + (r + 2.9) * np.sin(th)), 1.15, color=C_IPF, lw=0, zorder=4))


alveolus(24, 50, 14, [(0, 360)], 9)
alveolus(76, 50, 9, [(20, 95), (200, 250)], 2, scar=True)
ax.text(24, 26, "control lung", ha="center", va="top", fontsize=7)
ax.text(76, 26, "IPF lung", ha="center", va="top", fontsize=7)
# legend
items = [(PAL["blue_light"], "alveolar capillary", "s"), (C_IPF, "NK cell in capillary blood", "o"), (PAL["wheat"], "scar", "s")]
for i, (c, t, m) in enumerate(items):
    y = 15 - 6.5 * i
    if m == "s":
        ax.add_patch(Rectangle((8, y - 2), 4.5, 4, color=c, lw=0))
    else:
        ax.add_patch(Circle((10.25, y), 1.3, color=c, lw=0))
    ax.text(16, y, t, va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=0.5)


# ---------------------------------------------------------------- B, C: NK score against capillary score
def scatter(ax, stratum, label):
    S = pd.read_csv(RES / "scores" / f"{stratum}.tsv", sep="\t", index_col=0)
    S = S[S.label.isin(["IPF", "HC"])]
    hc, ipf = S[S.label == "HC"], S[S.label == "IPF"]
    ax.scatter(hc.CAP, hc.NK_CYTO, s=5, color=C_HC, lw=0, alpha=0.9, label="control", zorder=2)
    ax.scatter(ipf.CAP, ipf.NK_CYTO, s=5, color=C_IPF, lw=0, alpha=0.85, label="IPF", zorder=3)
    b = np.polyfit(hc.CAP, hc.NK_CYTO, 1)
    xs = np.array([S.CAP.min(), S.CAP.max()])
    ax.plot(xs, np.polyval(b, xs), color=INK, lw=0.6, ls="-", zorder=4)
    ax.axhline(NK_LOW, color=PAL["ink2"], lw=0.5, ls="--", zorder=1)
    ax.set_xlabel("Capillary score (control SD)")
    ax.set_ylabel("NK/cytotoxic score (control SD)")
    ax.text(0.03, 0.97, label, transform=ax.transAxes, ha="left", va="top", fontsize=6)
    style_axes(ax)


axB = mm_axes(fig, 70, 69, 38, 36)
scatter(axB, "GSE47460-GPL14550", "GSE47460 (array, LTRC)")
axB.legend(loc="lower right", fontsize=6, handletextpad=0.1, borderaxespad=0.1, markerscale=1.6)
panel_letter(fig, axB, "B", dx_mm=-12)
axC = mm_axes(fig, 128, 69, 38, 36)
scatter(axC, "GSE150910-full", "GSE150910 (RNA-seq)")
panel_letter(fig, axC, "C", dx_mm=-12)

# ---------------------------------------------------------------- D: decomposition of the IPF coefficient
y = np.arange(len(ORDER))[::-1].astype(float)
y[len(LTRC_STRATA):] -= 0.6  # gap between LTRC and other sites
axD = mm_axes(fig, 33, 12, 40, 40)
for yi, s in zip(y, ORDER):
    d = DEC.loc[s]
    axD.plot([d.coef_unadj, d.coef_CAP], [yi, yi], color=PAL["mid2"], lw=0.8, zorder=1)
    axD.scatter(d.coef_unadj, yi, s=13, color=PAL["blue"], lw=0, zorder=3)
    axD.scatter(d.coef_CAP, yi, s=13, color=C_IPF, lw=0, zorder=3)
    axD.scatter(d.coef_full, yi, s=13, facecolor="none", edgecolor=INK, lw=0.6, zorder=4)
axD.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
axD.set_yticks(y)
axD.set_yticklabels([LABEL[s] for s in ORDER])
axD.set_ylim(y.min() - 0.7, y.max() + 0.7)
axD.set_xlabel("IPF coefficient (control SD)")
axD.set_xlim(-2.6, 0.6)
handles = [Line2D([], [], marker="o", ls="", color=PAL["blue"], ms=3.5, label="unadjusted"),
           Line2D([], [], marker="o", ls="", color=C_IPF, ms=3.5, label="capillary only"),
           Line2D([], [], marker="o", ls="", mfc="none", mec=INK, mew=0.6, ms=3.5, label="all covariates")]
axD.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3, fontsize=6, columnspacing=0.6,
           handletextpad=0.1, borderaxespad=0.0)
style_axes(axD)
panel_letter(fig, axD, "D", dx_mm=-31, dy_mm=5.5)

# ---------------------------------------------------------------- E: share removed by one covariate, against random modules
axE = mm_axes(fig, 84, 12, 40, 40, sharey=axD)
for yi, s in zip(y, ORDER):
    c = CTRL.loc[s]
    if abs(DEC.loc[s, "coef_unadj"]) < 0.3:  # no IPF shift to decompose
        axE.text(0.05, yi, "no IPF shift", va="center", ha="left", fontsize=6)
        continue
    axE.plot([c.random_q025, c.random_q975], [yi, yi], color=PAL["light"], lw=2.6, solid_capstyle="butt", zorder=1)
    axE.scatter(c.random_median, yi, s=9, marker="|", color=PAL["ink2"], lw=0.8, zorder=2)
    d = DEC.loc[s]
    for col, colr, mk in [("share_FIB", PAL["peach"], "D"), ("share_AT1", PAL["violet_mid"], "s"), ("share_CAP", C_IPF, "o")]:
        v = d[col]
        if np.isfinite(v) and -0.6 <= v <= 1.4:
            axE.scatter(v, yi, s=11 if mk == "o" else 8, marker=mk, color=colr, lw=0, zorder=3)
        elif np.isfinite(v):
            axE.scatter(np.clip(v, -0.6, 1.4), yi, s=10, marker=">" if v > 1.4 else "<", color=colr, lw=0, zorder=3)
axE.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
axE.axvline(1, color=PAL["ink2"], lw=0.5, ls=":", zorder=0)
axE.set_xlim(-0.65, 1.45)
axE.set_xticks([0, 0.5, 1])
axE.set_xticklabels(["0", "50", "100"])
axE.set_xlabel("Share of IPF shift removed (%)")
plt.setp(axE.get_yticklabels(), visible=False)
handles = [Line2D([], [], marker="o", ls="", color=C_IPF, ms=3.5, label="capillary"),
           Line2D([], [], marker="s", ls="", color=PAL["violet_mid"], ms=3, label="AT1"),
           Line2D([], [], marker="D", ls="", color=PAL["peach"], ms=2.8, label="fibroblast"),
           Line2D([], [], color=PAL["light"], lw=2.6, label="random")]
axE.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=4, fontsize=6, columnspacing=0.8,
           handletextpad=0.1, borderaxespad=0.0, handlelength=0.9)
style_axes(axE)
panel_letter(fig, axE, "E", dx_mm=-4, dy_mm=5.5)

# ---------------------------------------------------------------- F: within-IPF correlation of the NK score
axF = mm_axes(fig, 132, 12, 36, 40, sharey=axD)
for yi, s in zip(y, ORDER):
    d = DEC.loc[s]
    axF.plot([d.rho_lo_CAP, d.rho_hi_CAP], [yi, yi], color=PAL["magenta_light"], lw=1.6, solid_capstyle="butt", zorder=1)
    axF.scatter(d.rho_NK_CAP, yi, s=11, color=C_IPF, lw=0, zorder=3)
    axF.scatter(d.rho_NK_AT1, yi, s=8, marker="s", color=PAL["violet_mid"], lw=0, zorder=2)
    axF.scatter(d.rho_NK_FIB, yi, s=8, marker="D", color=PAL["peach"], lw=0, zorder=2)
axF.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
axF.set_xlim(-0.65, 1.0)
axF.set_xlabel("Spearman ρ with NK score in IPF")
plt.setp(axF.get_yticklabels(), visible=False)
style_axes(axF)
panel_letter(fig, axF, "F", dx_mm=-4, dy_mm=5.5)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
