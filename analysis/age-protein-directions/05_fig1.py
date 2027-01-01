#!/usr/bin/env python3
"""Figure 1: age-changing plasma proteins with a disease colocalization split about evenly between the genetically
harmful and the genetically protective direction.

Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies the PNG to the site.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
AL, OP, MX = PAL["blue"], PAL["magenta"], PAL["mid"]
AL_L, OP_L = PAL["blue_light"], PAL["magenta_light"]

fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: the 2 x 2 classification with discovery counts
Q = N["quadrants (02_tally.py)"]
ax = mm_axes(fig, 24, 60, 40, 36)
ax.set_xlim(0, 2)
ax.set_ylim(0, 2)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-22, dy_mm=3.5)
cells = [(0, 1, Q["rise_aligned"], "aligned", AL_L), (1, 1, Q["rise_opposed"], "opposed", OP_L),
         (0, 0, Q["fall_opposed"], "opposed", OP_L), (1, 0, Q["fall_aligned"], "aligned", AL_L)]
for x, y, n, lab, fc in cells:
    ax.add_patch(Rectangle((x + 0.03, y + 0.03), 0.94, 0.94, fc=fc, ec="none"))
    ax.text(x + 0.5, y + 0.58, str(n), ha="center", va="center", fontsize=9)
    ax.text(x + 0.5, y + 0.3, lab, ha="center", va="center", fontsize=6)
ax.text(0.5, 2.06, "raises risk", ha="center", va="bottom", fontsize=6)
ax.text(1.5, 2.06, "lowers risk", ha="center", va="bottom", fontsize=6)
ax.text(1.0, 2.32, "allele raising the protein", ha="center", va="bottom", fontsize=6)
ax.text(-0.06, 1.5, "rises\nwith age", ha="right", va="center", fontsize=6)
ax.text(-0.06, 0.5, "falls\nwith age", ha="right", va="center", fontsize=6)

# ---------------------------------------------------------------- B: each protein, age effect against genetic direction
P = pd.read_csv(RES / "discovery_proteins.tsv", sep="\t")
P = P[P.cls != "mixed"].copy()
P["x"] = np.sign(P.age_coef) * -np.log10(P.q_age)
ax = mm_axes(fig, 92, 60, 76, 36)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-24, dy_mm=3.5)
rng = np.random.default_rng(1)
P = P.sort_values("x").reset_index(drop=True)
LABEL = {"THBS2", "DLK1", "GRN", "TGFB1", "F2", "MXRA8", "EDA2R", "MPO", "CST6", "TIMP4", "F10", "LEPR", "IGFBP3", "KLK3"}
ax.set_xscale("symlog", linthresh=2, linscale=0.6)


def tx(v):  # position on the symlog axis, for label spacing
    return np.sign(v) * (np.log10(np.maximum(np.abs(v), 2) / 2) + 0.6 * np.minimum(np.abs(v), 2) / 2)


for s, y0 in [(1, 1.0), (-1, 0.0)]:
    d = P[P.beta_ratio_sign == s].sort_values("x").reset_index(drop=True)
    ys = y0 + np.where(np.arange(len(d)) % 2 == 0, 0.13, -0.13) + rng.uniform(-0.05, 0.05, len(d))
    cols = [AL if c == "aligned" else OP for c in d.cls]
    ax.scatter(d.x, ys, s=12, c=cols, lw=0, zorder=3)
    last = {1: -99.0, -1: -99.0}
    for x, y, g in zip(d.x, ys, d.gene):
        if g not in LABEL:
            continue
        side = 1 if y > y0 else -1
        if tx(x) - last[side] < 0.45:
            side = -side
        last[side] = tx(x)
        yl = y0 + side * 0.25
        ax.plot([x, x], [y + side * 0.03, yl], color=PAL["mid"], lw=0.4, zorder=2)
        ax.text(x, yl + side * 0.01, g, ha="center", va="bottom" if side > 0 else "top", fontsize=5, style="italic")
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks([0, 1])
ax.set_yticklabels(["lowers risk", "raises risk"])
ax.set_ylim(-0.6, 1.6)
ax.set_xlim(-150, 150)
ax.set_xticks([-100, -10, -2, 0, 2, 10, 100])
ax.set_xticklabels(["\u2212100", "\u221210", "\u22122", "0", "2", "10", "100"])
ax.minorticks_off()
ax.set_xlabel("Age effect, signed \u2212log$_{10}$ q (left, falls with age; right, rises)")
ax.set_ylabel("Allele raising\nthe protein", labelpad=2)
ax.scatter([], [], s=12, c=AL, lw=0, label="aligned (harmful direction)")
ax.scatter([], [], s=12, c=OP, lw=0, label="opposed (protective direction)")
ax.legend(loc="upper left", frameon=False, fontsize=6, handletextpad=0.2, borderaxespad=0.2, ncol=2,
          bbox_to_anchor=(0.0, 1.17))


# ---------------------------------------------------------------- C and D: aligned fraction with exact 95% CI
def forest(ax, rows, letter, xlab):
    style_axes(ax)
    panel_letter(fig, ax, letter, dx_mm=-44, dy_mm=2.5)
    for i, (lab, d, c) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.plot([d["ci_low"], d["ci_high"]], [y, y], color=c, lw=1.2, solid_capstyle="butt")
        ax.scatter([d["fraction_aligned"]], [y], s=14, color=c, zorder=3, lw=0)
        ax.text(1.03, y, f"{d['aligned']}/{d['aligned'] + d['opposed']}", ha="left", va="center", fontsize=6,
                transform=ax.get_yaxis_transform())
    ax.axvline(0.5, color=INK, lw=0.5, ls=(0, (2, 1.5)))
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows][::-1])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel(xlab)
    ax.tick_params(axis="y", length=0)


E = N["exploratory (02_tally.py)"]
rowsC = [("Olink \u00d7 FinnGen (primary)", N["discovery UKB-PPP x FinnGen R12 (02_tally.py)"], PAL["violet"]),
         ("SomaScan \u00d7 FinnGen", N["somascan INTERVAL x FinnGen R12 (02_tally.py)"], PAL["violet"]),
         ("Olink \u00d7 GWAS Catalog", N["gwas_catalog UKB-PPP x GWAS Catalog (02_tally.py)"], PAL["violet"]),
         ("Aging phenotypes, Bonferroni", N["cao2025 bonferroni (03_cao.py)"], PAL["dusty"]),
         ("Aging phenotypes, FDR", N["cao2025 fdr (03_cao.py)"], PAL["dusty"])]
ax = mm_axes(fig, 46, 9, 30, 36)
forest(ax, rowsC, "C", "Fraction aligned")
rowsD = [("Strong age effect (q < 10$^{\u221210}$)", E["expl_strong_age"], PAL["mid"]),
         ("No cardiovascular endpoints", E["expl_no_cardiovascular"], PAL["mid"]),
         ("No cancer endpoints", E["expl_no_cancer"], PAL["mid"]),
         ("Two or more endpoints", E["expl_two_endpoints"], PAL["mid"]),
         ("Strongest credible set only", E["expl_top_credible_set"], PAL["mid"]),
         ("Three doubtful calls removed", E["expl_minus_doubtful"], PAL["mid"]),
         ("Same class in both outcome sources", N["agreeing_subset (02_tally.py)"], PAL["mid"])]
ax = mm_axes(fig, 132, 9, 30, 36)
forest(ax, rowsD, "D", "Fraction aligned")

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "age-protein-directions"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
