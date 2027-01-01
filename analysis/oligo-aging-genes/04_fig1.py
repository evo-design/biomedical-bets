"""Figure 1: genome-wide mouse-human agreement inside oligodendrocytes, two example genes, the held-out tests against
their base rates, and the direction of all 46 genes in each dataset.

Input:  results/*.tsv(.gz), numbers.json
Output: figures/fig1.{pdf,png}; copied to site/assets/figures/<slug>/fig1.png"""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

from common import HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

n = json.load(open(HERE / "numbers.json"))
J = pd.read_csv(RES / "mouse_human_olg.tsv.gz", sep="\t")
S = pd.read_csv(RES / "shared_set.tsv", sep="\t")
exh = pd.read_csv(RES / "examples_human.tsv", sep="\t")
exm = pd.read_csv(RES / "examples_mouse.tsv", sep="\t")
DOWN, UP = PAL["blue"], PAL["magenta"]

fig = new_figure(height_mm=104)

# A: genome-wide scatter
ax = mm_axes(fig, 11, 56, 42, 42)
style_axes(ax)
ax.scatter(J.t_mm, J.t_hs, s=1.2, c=PAL["mid2"], lw=0, rasterized=True, zorder=1)
both = J[(J.fdr_mm < 0.1) & (J.fdr_hs < 0.05)]
opp = both[np.sign(both.t_mm) != np.sign(both.t_hs)]
ax.scatter(opp.t_mm, opp.t_hs, s=3, c=PAL["ink2"], lw=0, zorder=2)
inset = set(S.ensg)
rest = both[(np.sign(both.t_mm) == np.sign(both.t_hs)) & ~both.ensg.isin(inset)]
ax.scatter(rest.t_mm, rest.t_hs, s=3, c=PAL["violet_mid"], lw=0, zorder=2)
ax.scatter(S.t_mm, S.t_hs, s=6, c=[UP if v > 0 else DOWN for v in S.t_hs], lw=0.3, edgecolors="white", zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.4, zorder=0)
ax.axvline(0, color=PAL["ink2"], lw=0.4, zorder=0)
ax.set_xlim(-9.6, 9.6)
ax.set_ylim(-11, 11)
ax.set_xlabel("Mouse age effect (t, old vs young)")
ax.set_ylabel("Human age effect (t, per year)")
# GAMT is labeled just to its left, in empty space, so no leader line runs past other points
for g, dx, dy, ha, va in [("SPOCK1", -1.0, 0.8, "left", "baseline"), ("PTPRM", 1.8, -1.6, "left", "baseline"),
                          ("GAMT", -0.3, -0.15, "right", "center"), ("SMURF1", -2.2, -2.9, "left", "baseline"),
                          ("LSAMP", 1.0, -1.9, "left", "baseline")]:
    r = S[S.hgnc_symbol == g].iloc[0]
    ax.annotate(gene(g), (r.t_mm, r.t_hs), (r.t_mm + dx, r.t_hs + dy), fontsize=6, ha=ha, va=va,
                arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
ax.scatter([], [], s=6, c=DOWN, label="Shared set, falls")
ax.scatter([], [], s=6, c=UP, label="Shared set, rises")
ax.scatter([], [], s=3, c=PAL["violet_mid"], label="Same sign, fewer cohorts")
ax.scatter([], [], s=3, c=PAL["ink2"], label="Opposite sign")
ax.legend(loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, ax, "A", dx_mm=-9)

# B: human examples (cohort-centered), C: mouse examples
for i, (g, mg, col) in enumerate([("GAMT", "Gamt", DOWN), ("SPOCK1", "Spock1", UP)]):
    axh = mm_axes(fig, 66, 79 - i * 23, 32, 19)
    style_axes(axh)
    axh.scatter(exh.age, exh[g], s=1.5, c=col, lw=0, alpha=0.6, rasterized=True)
    b = np.polyfit(exh.age, exh[g], 1)
    xx = np.array([exh.age.min(), exh.age.max()])
    axh.plot(xx, np.polyval(b, xx), color=PAL["ink"], lw=0.8)
    axh.set_ylabel(f"{gene(g)}, centered", labelpad=1)
    if i == 1:
        axh.set_xlabel("Donor age (years)")
    else:
        axh.set_xticklabels([])
        panel_letter(fig, axh, "B", dx_mm=-9)
    axm = mm_axes(fig, 112, 79 - i * 23, 16, 19)
    style_axes(axm)
    for k, a in enumerate(["young", "old"]):
        v = exm[exm.age == a][mg].values
        rng = np.random.default_rng(k)
        axm.scatter(k + rng.uniform(-0.15, 0.15, len(v)), v, s=5, c=col, lw=0)
        axm.plot([k - 0.25, k + 0.25], [np.mean(v)] * 2, color=PAL["ink"], lw=0.8)
    axm.set_xlim(-0.6, 1.6)
    axm.set_xticks([0, 1])
    axm.set_ylabel(f"{gene(mg)}, log2 CPM", labelpad=1)
    if i == 1:
        axm.set_xticklabels(["Young", "Old"])
    else:
        axm.set_xticklabels([])
        panel_letter(fig, axm, "C", dx_mm=-9)

# D: replication against base rates
ax = mm_axes(fig, 141, 56, 28, 42)
style_axes(ax, grid=True)
tests = [("Held-out\nhuman", n["heldout_human"]), ("Allen\nmouse", n["allen"]), ("TMS\nmouse", n["tms"])]
for i, (lab, d) in enumerate(tests):
    ax.bar(i - 0.19, d["frac"], width=0.36, color=PAL["violet"], zorder=2)
    ax.bar(i + 0.19, d["base_frac"], width=0.36, color=PAL["mid"], zorder=2)
ax.axhline(0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(range(3))
ax.set_xticklabels([t[0] for t in tests], fontsize=5.5)
ax.set_ylim(0, 1)
ax.set_ylabel("Share keeping direction")
ax.legend(handles=[Patch(color=PAL["violet"], label="46-gene set"), Patch(color=PAL["mid"], label="Base rate")],
          loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=2, fontsize=5.5, columnspacing=0.6)
panel_letter(fig, ax, "D", dx_mm=-9)

# E: direction of each gene in each dataset
cm = LinearSegmentedColormap.from_list("bm", [PAL["blue_dark"], PAL["blue"], "#f7f7f7", PAL["magenta"], "#7d3a60"])
rows = [("Mouse discovery", "t_mm"), ("Human discovery", "t_hs"), ("Held-out human", "heldout_z"),
        ("Allen mouse", "allen_t"), ("TMS mouse", "tms_t")]
M = np.array([S[c].values for _, c in rows], float)
ax = mm_axes(fig, 30, 14, 128, 26)
im = ax.imshow(np.clip(M, -4, 4), cmap=cm, vmin=-4, vmax=4, aspect="auto", interpolation="nearest")
for (yy, xx) in zip(*np.where(np.isnan(M))):
    ax.text(xx, yy, "×", ha="center", va="center", fontsize=5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows])
ax.set_xticks(range(len(S)))
ax.set_xticklabels([gene(g) for g in S.hgnc_symbol], rotation=90, fontsize=5.5)
ax.tick_params(length=0)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.axvline(n["discovery"]["set_down"] - 0.5, color=PAL["ink"], lw=0.6)
panel_letter(fig, ax, "E", dx_mm=-28)
cax = mm_axes(fig, 162, 19, 2.2, 16)
cb = fig.colorbar(im, cax=cax, ticks=[-4, 0, 4])
cb.ax.set_yticklabels(["≤−4", "0", "≥4"])
cb.outline.set_linewidth(0.4)
cb.set_label("Age effect (t or z)", fontsize=6, labelpad=3)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
print("fig1 written")
