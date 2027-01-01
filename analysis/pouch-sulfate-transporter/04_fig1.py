#!/usr/bin/env python3
"""Figure 1: in paired biopsies, SLC13A1 RNA falls more than SLC10A2 RNA in the pouch, including pouches without
pouchitis, in two bulk cohorts and two single-cell datasets.
Reads results/gse65270_pairs.tsv, results/gse81266_pairs.tsv, results/gse81266_visits.tsv, results/sc_donors.tsv
and numbers.json only."""
import shutil

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Rectangle

from common import *
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene

N = json.load(open(HERE / "numbers.json"))
P = pd.read_csv(RES / "gse65270_pairs.tsv", sep="\t")
P81 = pd.read_csv(RES / "gse81266_pairs.tsv", sep="\t")
V81 = pd.read_csv(RES / "gse81266_visits.tsv", sep="\t")
SC = pd.read_csv(RES / "sc_donors.tsv", sep="\t")
C_FAP, C_NP, C_INF = PAL["magenta"], PAL["violet"], PAL["blue"]
C13, C10, CF6 = PAL["magenta"], PAL["blue"], PAL["ink2"]

fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 1, 60, 58, 47)
ax.set_xlim(0, 116)
ax.set_ylim(0, 94)
ax.axis("off")
# ileum descending into a J-shaped pouch (two parallel limbs joined at the bottom), drawn as a tube outline
t = np.linspace(0, np.pi, 60)
w = 4.0
# afferent ileum (left limb) from top, down to the bottom bend, up the blind limb
xl, xr, ytop, ybot = 14, 34, 90, 30
for off in (-w, w):
    ax.plot([xl + off, xl + off], [ytop, ybot], color=INK, lw=0.6)
    ax.plot([xr - off, xr - off], [62, ybot], color=INK, lw=0.6)
    r = (xr - xl) / 2 - off
    ax.plot((xl + xr) / 2 - r * np.cos(t), ybot - r * np.sin(t), color=INK, lw=0.6)
ax.plot([xr - w, xr + w], [62, 62], color=INK, lw=0.6)
# pouch region shaded
ax.add_patch(FancyBboxPatch((xl - w, ybot - (xr - xl) / 2 - w), xr - xl + 2 * w, 62 - (ybot - (xr - xl) / 2 - w),
                            boxstyle="round,pad=0,rounding_size=13", facecolor=PAL["violet_light"], edgecolor="none", zorder=0))
# biopsy marks
for (x, y) in [(xl, 78), (24, 34)]:
    ax.plot(x, y, marker="x", ms=4.5, mew=0.9, color=INK, zorder=3)
ax.text(xl + 7, 80, "prepouch\nileum", fontsize=6, va="center", ha="left")
ax.text(24, 13, "pouch", fontsize=6, va="top", ha="center")
ax.text(xl + 7, 90, "biopsy ×", fontsize=6, va="center", ha="left")
# enterocyte with two apical transporters
cx0, cy0, cw, ch = 62, 22, 46, 40
ax.add_patch(FancyBboxPatch((cx0, cy0), cw, ch, boxstyle="round,pad=0,rounding_size=4", facecolor="white",
                            edgecolor=INK, lw=0.6))
ax.text(cx0 + cw / 2, cy0 - 3, "enterocyte", fontsize=6, ha="center", va="top")
for x, col, lab1, lab2 in [(cx0 + 12, C13, "sulfate", "NaS1"), (cx0 + 34, C10, "bile acids", "ASBT")]:
    ax.add_patch(Rectangle((x - 3.2, cy0 + ch - 4), 6.4, 8, facecolor=col, edgecolor="none", zorder=3))
    ax.annotate("", xy=(x, cy0 + ch - 12), xytext=(x, cy0 + ch + 12),
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6, mutation_scale=6), zorder=4)
    ax.text(x, cy0 + ch - 15, lab2, fontsize=6, ha="center", va="top")
    ax.text(x, cy0 + ch + 13, lab1, fontsize=6, ha="center", va="bottom")
ax.text(cx0 + 12, cy0 + ch - 22, gene("SLC13A1"), fontsize=6, ha="center", va="top")
ax.text(cx0 + 34, cy0 + ch - 22, gene("SLC10A2"), fontsize=6, ha="center", va="top")
panel_letter(fig, ax, "A", dx_mm=1, dy_mm=-1)


def scatter_pairs(ax, x, y, cols, markers, lim):
    ax.plot(lim, lim, ls=(0, (3, 2)), color=PAL["mid"], lw=0.6, zorder=1)
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
    for xi, yi, c, m in zip(x, y, cols, markers):
        ax.scatter(xi, yi, s=11, color=c, marker=m, edgecolor="white", linewidth=0.4, zorder=3)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_aspect("equal")


# ---------------------------------------------------------------- B: GSE65270 scatter
ax = mm_axes(fig, 74, 62, 40, 40)
style_axes(ax)
grp = P.diagnosis.map(lambda d: "FAP" if d == "FAP" else ("NP" if d == "NP" else "inflamed"))
order = {"inflamed": 0, "NP": 1, "FAP": 2}
Ps = P.assign(g=grp, o=grp.map(order)).sort_values("o")
colmap = {"FAP": C_FAP, "NP": C_NP, "inflamed": C_INF}
mkmap = {"FAP": "o", "NP": "s", "inflamed": "^"}
scatter_pairs(ax, Ps.d_SLC10A2, Ps.d_SLC13A1, Ps.g.map(colmap), Ps.g.map(mkmap), (-7.2, 3.5))
ax.set_xticks([-6, -4, -2, 0, 2])
ax.set_yticks([-6, -4, -2, 0, 2])
ax.set_xlabel(f"{gene('SLC10A2')} change (log2)")
ax.set_ylabel(f"{gene('SLC13A1')} change (log2)")
g = N["bulk"]["gse65270"]
hand = [Line2D([], [], ls="", marker=mkmap[k], ms=3.6, color=colmap[k], mec="white", mew=0.4) for k in ["FAP", "NP", "inflamed"]]
labs = [f"FAP ({g['FAP']['rel']['down']}/{g['FAP']['rel']['n']})", f"no pouchitis ({g['NP']['rel']['down']}/{g['NP']['rel']['n']})",
        f"inflamed ({g['inflamed']['rel']['down']}/{g['inflamed']['rel']['n']})"]
ax.legend(hand, labs, loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------------------------------------------------------- C: group means with 95% CI
ax = mm_axes(fig, 126, 62, 44, 40)
style_axes(ax)
groups = [("FAP", "FAP"), ("NP", "NP"), ("AP", "AP"), ("CP", "CP"), ("CDL", "CDL")]
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
for i, (k, lab) in enumerate(groups):
    for j, (q, c, m) in enumerate([("SLC13A1", C13, "o"), ("SLC10A2", C10, "s"), ("FABP6", CF6, "D")]):
        r = g[k][q]
        x = i + (j - 1) * 0.24
        ax.plot([x, x], r["ci95"], color=c, lw=0.8, zorder=2)
        ax.scatter(x, r["mean"], s=12 if m != "D" else 9, color=c, marker=m, edgecolor="white", linewidth=0.3, zorder=3)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([lab for _, lab in groups])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(-5.6, 0.9)
ax.set_ylabel("Mean change (log2)")
hand = [Line2D([], [], ls="", marker=m, ms=3.4, color=c) for c, m in [(C13, "o"), (C10, "s"), (CF6, "D")]]
ax.legend(hand, [gene("SLC13A1"), gene("SLC10A2"), gene("FABP6")], loc="lower left", fontsize=6, ncol=3,
          columnspacing=0.6, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: GSE81266 scatter
ax = mm_axes(fig, 13, 10, 40, 40)
style_axes(ax)
c81 = {"Healthy": C_NP, "Pouchitis": C_INF, "FAP": C_FAP}
m81 = {"Healthy": "s", "Pouchitis": "^", "FAP": "o"}
P81s = P81.assign(o=P81.prognosis.map({"Pouchitis": 0, "Healthy": 1, "FAP": 2})).sort_values("o")
scatter_pairs(ax, P81s.SLC10A2, P81s.SLC13A1, P81s.prognosis.map(c81), P81s.prognosis.map(m81), (-4.6, 3.4))
ax.set_xticks([-4, -2, 0, 2])
ax.set_yticks([-4, -2, 0, 2])
ax.set_xlabel(f"{gene('SLC10A2')} change (log2)")
ax.set_ylabel(f"{gene('SLC13A1')} change (log2)")
h = N["bulk"]["gse81266"]
hand = [Line2D([], [], ls="", marker=m81[k], ms=3.6, color=c81[k], mec="white", mew=0.4) for k in ["Healthy", "Pouchitis", "FAP"]]
labs = [f"UC, healthy ({h['UC_prognosis_healthy']['rel']['down']}/{h['UC_prognosis_healthy']['rel']['n']})",
        f"UC, pouchitis ({h['UC_prognosis_pouchitis']['rel']['down']}/{h['UC_prognosis_pouchitis']['rel']['n']})",
        f"FAP ({h['FAP']['down']}/{h['FAP']['n']})"]
ax.legend(hand, labs, loc="center left", bbox_to_anchor=(0, 0.6), fontsize=6, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-9)

# ---------------------------------------------------------------- E: GSE81266 by visit
ax = mm_axes(fig, 72, 10, 34, 40)
style_axes(ax)
uv = V81[V81.diagnosis == "Ulcerative colitis"]
times = ["4mo", "8mo", "12mo", ">12mo"]
tl = ["4", "8", "12", ">12"]
rng = np.random.default_rng(7)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
for i, tm in enumerate(times):
    d = uv[uv.biopsytime == tm].sort_values("patient")
    xs = i + rng.uniform(-0.18, 0.18, len(d))
    ax.scatter(xs, d.rel, s=10, color=[c81[p] for p in d.prognosis], marker="o", edgecolor="white", linewidth=0.3, zorder=3)
    if len(d) > 2:
        ax.plot([i - 0.3, i + 0.3], [d.rel.median()] * 2, color=INK, lw=0.8, zorder=4)
ax.set_xticks(range(len(times)))
ax.set_xticklabels(tl)
ax.set_xlim(-0.6, len(times) - 0.4)
ax.set_xlabel("Months since pouch came into use")
ax.set_ylabel(f"Relative change, {gene('SLC13A1')} − {gene('SLC10A2')}")
panel_letter(fig, ax, "E", dx_mm=-9)

# ---------------------------------------------------------------- F: single cell, per donor
ax = mm_axes(fig, 120, 10, 50, 40)
style_axes(ax)
main = SC[(SC["filter"] == "absorptive_epithelial") & SC.enough_cells]
cols_sc = [("GSE242086", "no pouchitis", "GSE242086\nno pouchitis", C_NP, "s"),
           ("GSE246987", "normal pouch", "GSE246987\nnormal pouch", C_NP, "s"),
           ("GSE246987", "Crohn's-like disease", "GSE246987\nCrohn's-like", C_INF, "^")]
ylo = -6.2
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
for i, (st, gp, lab, c, m) in enumerate(cols_sc):
    d = main[(main.study == st) & (main.group == gp)].sort_values("donor")
    xs = i + np.linspace(-0.22, 0.22, len(d))
    for x, v in zip(xs, d.rel):
        if v < ylo:
            ax.scatter(x, ylo + 0.15, s=13, color=c, marker="v", edgecolor="white", linewidth=0.3, zorder=3)
        else:
            ax.scatter(x, v, s=11, color=c, marker=m, edgecolor="white", linewidth=0.3, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [d.rel.median()] * 2, color=INK, lw=0.8, zorder=4)
ax.set_xticks(range(len(cols_sc)))
ax.set_xticklabels([c[2] for c in cols_sc], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, len(cols_sc) - 0.4)
ax.set_ylim(ylo, 2.6)
ax.set_ylabel(f"Relative change, {gene('SLC13A1')} − {gene('SLC10A2')}")
panel_letter(fig, ax, "F", dx_mm=-9)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
