#!/usr/bin/env python3
"""Figure 1: the SEMA6A cassette exon, its usage in metastatic melanoma and tibial nerve, read-count thresholds by local
depth, and the RNA window test. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from sema import ADRENAL, CORD, FIG, HERE, MET, NERVE, PRIM, RES, SITE  # noqa: E402

C_MEL, C_NERVE, C_CNS, C_GREY = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
N = json.load(open(HERE / "numbers.json"))
st, tg = N["structure"], N["tcga_gtex"]
P = pd.read_csv(RES / "persample_tcga_gtex.tsv.gz", sep="\t")
D = pd.read_csv(RES / "depth_bins.tsv", sep="\t")
rng = np.random.default_rng(7)


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def box_strip(ax, data, xs, colors, cap, size=2.2):
    for x, v, c in zip(xs, data, colors):
        v = np.asarray(v, float) * 100
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.add_patch(mpatches.Rectangle((x - 0.3, q1), 0.6, q3 - q1, fc=c, ec="none", alpha=0.28, zorder=1))
        ax.plot([x - 0.3, x + 0.3], [med, med], color=INK, lw=1.2, zorder=4)
        jit = rng.uniform(-0.22, 0.22, len(v))
        inside = v <= cap
        ax.scatter(x + jit[inside], v[inside], s=size, color=c, lw=0, alpha=0.75, zorder=3)
        if (~inside).any():
            ax.scatter(x + jit[~inside], np.full((~inside).sum(), cap), s=9, marker="^", facecolor="white",
                       edgecolor=c, lw=0.6, zorder=3, clip_on=False)


fig = new_figure(height_mm=100)

# ---- A: schematic ----
ax = mm_axes(fig, 6, 52, 98, 44)
ax.set_xlim(0, 100)
ax.set_ylim(0, 44)
ax.axis("off")
yg = 34
ax.plot([4, 96], [yg, yg], color=INK, lw=0.6, zorder=0)
for x0, w, c, lab in [(6, 20, PAL["light"], f"Exon {st['exon_up']}"), (44, 9, C_MEL, f"{st['cassette_len']}-nt exon"),
                      (72, 22, PAL["light"], f"Exon {st['exon_dn']}")]:
    ax.add_patch(mpatches.FancyBboxPatch((x0, yg - 2.6), w, 5.2, boxstyle="round,pad=0,rounding_size=0.8", fc=c,
                                         ec=INK, lw=0.5, zorder=2))
    ax.text(x0 + w / 2, yg - 4.4, lab, ha="center", va="top", fontsize=6)


def arc(x1, x2, y, h, color, up=True, lw=0.9, ls="-"):
    t = np.linspace(0, np.pi, 60)
    xs = x1 + (x2 - x1) * (1 - np.cos(t)) / 2
    ys = y + (h if up else -h) * np.sin(t)
    ax.plot(xs, ys, color=color, lw=lw, ls=ls, zorder=1)
    return (x1 + x2) / 2, y + (h if up else -h)


mx, my = arc(26, 44, yg + 2.6, 5, C_MEL)
ax.text(mx, my + 0.6, "J1", ha="center", va="bottom", fontsize=6)
mx, my = arc(53, 72, yg + 2.6, 5, C_MEL)
ax.text(mx, my + 0.6, "J2", ha="center", va="bottom", fontsize=6)
mx, my = arc(26, 72, yg - 7.6, 4, PAL["ink2"], up=False)
ax.text(mx, my - 0.6, "S (skips the exon)", ha="center", va="top", fontsize=6)
# protein bar (residues 1..1030 mapped to x 4..96)
L = 1030


def px(aa):
    return 4 + 92 * (aa - 1) / (L - 1)


yp = 7
ex, tm = st["extracellular"][0], st["transmembrane"][0]
ax.add_patch(mpatches.Rectangle((px(1), yp - 1.6), px(ex[0]) - px(1), 3.2, fc=PAL["mid2"], ec="none"))
ax.add_patch(mpatches.Rectangle((px(ex[0]), yp - 1.6), px(ex[1]) - px(ex[0]), 3.2, fc=PAL["blue_light"], ec="none"))
ax.add_patch(mpatches.Rectangle((px(tm[0]), yp - 2.6), px(tm[1]) - px(tm[0]), 5.2, fc=PAL["ink2"], ec="none"))
ax.add_patch(mpatches.Rectangle((px(tm[1]), yp - 1.6), px(L) - px(tm[1]), 3.2, fc=PAL["mid2"], ec="none"))
xi = px(st["replaced_ref_first"])
ax.plot([xi, xi], [yp + 1.6, yp + 4.6], color=C_MEL, lw=0.9)
ax.scatter([xi], [yp + 4.9], s=14, marker="v", color=C_MEL, lw=0)
ax.text(xi - 1.5, yp + 4.4, f"G{st['replaced_ref_first']} replaced by {st['n_inserted']} residues", ha="right", va="center", fontsize=6)
ax.text(px((ex[0] + ex[1]) / 2) - 8, yp - 2.6, "Extracellular", ha="center", va="top", fontsize=6)
ax.text(px(tm[0]) + 1, yp - 3.4, "Membrane", ha="center", va="top", fontsize=6)
ax.text(px(880), yp - 2.6, "Cytoplasmic", ha="center", va="top", fontsize=6)
ax.text(4, yp + 2.6, "SEMA6A protein", ha="left", va="bottom", fontsize=6)
ax.text(4, yg + 9.5, f"{gene('SEMA6A')} RNA (5′ to 3′)", ha="left", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=-3)

# ---- B: usage per library ----
ax = mm_axes(fig, 118, 55, 50, 38)
style_axes(ax, grid=True)
groups = [(MET, "Metastatic\nmelanoma", C_MEL), (PRIM, "Primary\nmelanoma", C_MEL),
          (NERVE, "Tibial\nnerve", C_NERVE), (CORD, "Spinal\ncord", C_CNS), (ADRENAL, "Adrenal", C_GREY)]
data = [P[P.grp == g].usage.dropna().values for g, _, _ in groups]
box_strip(ax, data, range(len(groups)), [c for _, _, c in groups], cap=40)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([l for _, l, _ in groups], fontsize=5.5)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(0, 40)
ax.set_ylabel("Exon usage, J1/(J1 + S) (%)")
ax.axvline(1.5, color=PAL["light"], lw=0.5, zorder=0)
ax.text(0.5, 41.5, "TCGA", ha="center", va="bottom", fontsize=6)
ax.text(3, 41.5, "GTEx", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-11, dy_mm=2.5)

# ---- C: libraries with >=5 J1 reads, overall and by local depth ----
ax = mm_axes(fig, 14, 9, 52, 36)
style_axes(ax, grid=True)
cm, cn = tg["counts_met"], tg["counts_nerve"]
cats = [("All", cm["J1_ge5"], cm["n"], cn["J1_ge5"], cn["n"])]
for r in D.itertuples(index=False):
    if r.lo >= 20:
        cats.append((r.bin.replace(">=", "≥").replace("-", "–"), r.met_J1_ge5, r.met_n, r.nerve_J1_ge5, r.nerve_n))
for i, (lab, km, nm, kn, nn) in enumerate(cats):
    xpos = i + (0.6 if i > 0 else 0)
    for dx, k, n, c in [(-0.14, km, nm, C_MEL), (0.14, kn, nn, C_NERVE)]:
        if n == 0:
            continue
        lo, hi = wilson(k, n)
        open_mark = n < 10
        ax.plot([xpos + dx] * 2, [lo * 100, hi * 100], color=c, lw=0.8)
        ax.scatter([xpos + dx], [100 * k / n], s=12, color="white" if open_mark else c, edgecolor=c, lw=0.7, zorder=3)
ax.set_xticks([i + (0.6 if i > 0 else 0) for i in range(len(cats))])
ax.set_xticklabels([c[0] for c in cats], fontsize=5.5)
ax.set_ylim(0, 100)
ax.set_xlim(-0.5, len(cats) - 0.2)
ax.set_ylabel("Libraries with ≥5 J1 reads (%)")
ax.set_xlabel("Reads across J1 and S", labelpad=1)
ax.scatter([], [], s=12, color=C_MEL, label="Metastatic melanoma")
ax.scatter([], [], s=12, color=C_NERVE, label="Tibial nerve")
ax.legend(loc="upper left", fontsize=5.5, frameon=False, borderaxespad=0.1)
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=2.5)

# ---- D: melanoma / nerve ratios (log scale) ----
w = tg["window"]
ax = mm_axes(fig, 80, 9, 36, 36)
style_axes(ax, grid=True)
feats = [("Junction\nJ1", "junction_ratio", C_MEL), (f"Total\n{gene('SEMA6A')}", "SEMA6A_ratio", PAL["ink2"]),
         (f"{gene('PMEL')}\n(control)", "PMEL_ratio", C_GREY)]
for i, (lab, key, c) in enumerate(feats):
    ax.scatter([i - 0.12], [w["tibial nerve_median"][key]], s=16, color=c, zorder=3)
    ax.scatter([i + 0.12], [w["tibial nerve_mean"][key]], s=16, facecolor="white", edgecolor=c, lw=0.8, zorder=3)
ax.set_yscale("log")
ax.set_ylim(0.5, 1e4)
ax.axhline(1, color=INK, lw=0.5)
ax.set_xticks(range(len(feats)))
ax.set_xticklabels([f[0] for f in feats], fontsize=5.5)
ax.set_xlim(-0.6, len(feats) - 0.4)
ax.set_ylabel("Melanoma / nerve")
ax.scatter([], [], s=12, color=PAL["ink2"], label="Medians")
ax.scatter([], [], s=12, facecolor="white", edgecolor=PAL["ink2"], lw=0.8, label="Means")
ax.legend(loc="upper left", fontsize=5.5, frameon=False, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-11, dy_mm=2.5)

# ---- E: junction ratio over total-SEMA6A ratio ----
ax = mm_axes(fig, 132, 9, 36, 36)
style_axes(ax)
rows = [("Nerve, medians", w["tibial nerve_median"]["junction_over_total"], w["nerve_median_ror_ci"], C_NERVE, True),
        ("Nerve, means", w["tibial nerve_mean"]["junction_over_total"], w["nerve_mean_ror_ci"], C_NERVE, False),
        ("Skin (suprapubic),\nmeans", w["skin suprapubic_mean"]["junction_over_total"], w["skin_sp_mean_ror_ci"], C_GREY, False),
        ("Skin (lower leg),\nmeans", w["skin lower leg_mean"]["junction_over_total"], w["skin_ll_mean_ror_ci"], C_GREY, False)]
XMAX_E = 8
for i, (lab, v, ci, c, filled) in enumerate(rows):
    y = len(rows) - 1 - i
    if ci[1] is None:  # no upper bound (resamples with a zero nerve median): run the bar to the edge with an arrowhead
        ax.plot([ci[0], XMAX_E], [y, y], color=c, lw=0.9)
        ax.plot([XMAX_E], [y], marker=">", ms=3.5, color=c, lw=0, clip_on=False, zorder=3)
    else:
        ax.plot(ci, [y, y], color=c, lw=0.9)
    ax.scatter([v], [y], s=16, color=c if filled else "white", edgecolor=c, lw=0.8, zorder=3)
for x in (1.25, 2):
    ax.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.axvline(1, color=INK, lw=0.5, zorder=0)
ax.set_xscale("log")
ax.set_xlim(0.5, XMAX_E)
ax.set_xticks([0.5, 1, 2, 4, 8])
ax.set_xticklabels(["0.5", "1", "2", "4", "8"])
ax.minorticks_off()
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.5)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Junction ratio / gene ratio")
panel_letter(fig, ax, "E", dx_mm=-26, dy_mm=2.5)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
