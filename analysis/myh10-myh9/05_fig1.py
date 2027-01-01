#!/usr/bin/env python3
"""Figure 1: in DepMap, MYH9 is the dependency most tied to MYH10 RNA, and 17p arm loss does not explain the link.

Reads results/ (step 02) and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to
site/assets/figures/myh10-myh9/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "myh10-myh9"
N = json.load(open(HERE / "numbers.json"))
KEPT, LOST, GREY, HI = PAL["blue"], PAL["magenta"], PAL["mid"], PAL["magenta"]

lines = pd.read_csv(RES / "depmap_lines.tsv", sep="\t", index_col=0)
lines["kept"] = lines.arm17p >= 0.8
gw = pd.read_csv(RES / "genomewide_rna.tsv", sep="\t")
perm = pd.read_csv(RES / "perm_max_r.tsv", sep="\t")

fig = new_figure(height_mm=118)

# ---------------------------------------------------------------- (A) schematic
ax = mm_axes(fig, 1, 63, 46, 52)
ax.set_xlim(0, 46)
ax.set_ylim(0, 52)
ax.axis("off")
ax.add_patch(FancyBboxPatch((3, 31), 40, 12, boxstyle="round,pad=0.5", fc=PAL["magenta_light"], ec="none"))
ax.text(23, 39.6, f"{gene('MYH9')} (myosin IIA)", ha="center", va="center", fontsize=6.5)
ax.text(23, 34.2, "chromosome 22q", ha="center", va="center", fontsize=6)
ax.add_patch(FancyBboxPatch((3, 6), 40, 12, boxstyle="round,pad=0.5", fc=PAL["blue_light"], ec="none"))
ax.text(23, 14.6, f"{gene('MYH10')} (myosin IIB)", ha="center", va="center", fontsize=6.5)
ax.text(23, 9.2, "chromosome 17p", ha="center", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((23, 19.5), (23, 29.5), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.7,
                             shrinkA=0, shrinkB=0))
ax.text(25, 24.5, f"backup when\n{gene('MYH9')} is lost?", ha="left", va="center", fontsize=6, linespacing=1.1)
ax.text(23, 49, "Non-muscle myosin II heavy chains", ha="center", va="center", fontsize=6.5)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)

# ---------------------------------------------------------------- (B) genome-wide scan
ax = mm_axes(fig, 60, 72, 42, 40)
style_axes(ax)
bins = np.arange(-0.25, 0.4251, 0.0125)
ax.hist(gw.loc[gw.gene != "MYH9", "r"], bins=bins, color=GREY, lw=0)
ax.set_yscale("log")
ax.set_ylim(0.7, 8000)
r9 = N["gw_rna_MYH9_r"]
ax.scatter([r9], [1.4], s=10, color=HI, lw=0, zorder=3)
ax.annotate(gene("MYH9"), xy=(r9, 2.0), xytext=(r9 - 0.02, 40), ha="center", va="bottom", fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK))
# largest r in each within-lineage shuffle of MYH10 RNA
pm = perm.max_r.values
q1, q2, q3 = np.percentile(pm, [25, 50, 75])
yb = 3000
ax.plot([pm.min(), pm.max()], [yb, yb], color=PAL["violet"], lw=0.6, solid_capstyle="butt")
ax.add_patch(FancyBboxPatch((q1, yb / 1.35), q3 - q1, yb * (1.35 - 1 / 1.35), boxstyle="square,pad=0",
                            fc=PAL["violet_light"], ec=PAL["violet"], lw=0.5))
ax.plot([q2, q2], [yb / 1.35, yb * 1.35], color=PAL["violet"], lw=0.6)
ax.text(pm.max() + 0.015, yb, "shuffle maxima", ha="left", va="center", fontsize=6)
ax.set_xlim(-0.25, 0.43)
ax.set_xlabel(f"Partial r with {gene('MYH10')} RNA")
ax.set_ylabel("Genes")
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------------------------------------------------------- (C) scatter
ax = mm_axes(fig, 117, 72, 50, 40)
style_axes(ax)
for kept, col, lab, z in ((True, KEPT, "17p retained", 2), (False, LOST, "17p lost", 3)):
    d = lines[lines.kept == kept]
    ax.scatter(d.MYH10_rna, d.MYH9_effect, s=2.2, color=col, lw=0, alpha=0.75, zorder=z, label=lab, rasterized=True)
ax.axhline(-0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xlabel(f"{gene('MYH10')} RNA, log2(TPM + 1)")
ax.set_ylabel(f"{gene('MYH9')} gene effect")
ax.legend(loc="lower right", markerscale=2.5, handletextpad=0.2)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- (D) quintiles by 17p status
ax = mm_axes(fig, 12, 12, 84, 40)
style_axes(ax)
pos, data, cols = [], [], []
for q in range(1, 6):
    for j, (kept, col) in enumerate(((True, KEPT), (False, LOST))):
        d = lines[(lines.MYH10_quintile == q) & (lines.kept == kept)].MYH9_effect.dropna()
        pos.append(q + (j - 0.5) * 0.34)
        data.append(d.values)
        cols.append(col)
bp = ax.boxplot(data, positions=pos, widths=0.28, patch_artist=True, showfliers=False,
                medianprops=dict(color=INK, lw=0.7), whiskerprops=dict(lw=0.5, color=INK),
                capprops=dict(lw=0.5, color=INK), boxprops=dict(lw=0.5, color=INK))
for b, col in zip(bp["boxes"], cols):
    b.set_facecolor(col)
    b.set_alpha(0.8)
ax.axhline(-0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xticks(range(1, 6))
ax.set_xticklabels(["1 (lowest)", "2", "3", "4", "5 (highest)"])
ax.set_xlabel(f"{gene('MYH10')} RNA fifth")
ax.set_ylabel(f"{gene('MYH9')} gene effect")
ax.legend(handles=[Patch(fc=KEPT, ec=INK, lw=0.5, label="17p retained"), Patch(fc=LOST, ec=INK, lw=0.5, label="17p lost")],
          loc="lower right")
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------------------------------------------------------- (E) held-out comparison
ax = mm_axes(fig, 128, 12, 39, 40)
style_axes(ax)
rows = [(f"{gene('MYH10')} RNA", "r", "lo", "hi"), ("17p dosage", "r_17p", "r_17p_lo", "r_17p_hi"),
        (f"{gene('MYH10')} RNA,\ngiven 17p", "r_cond_17p", "r_cond_17p_lo", "r_cond_17p_hi"),
        (f"{gene('MYH10')} copy\nnumber", "r_cn_MYH10", "r_cn_MYH10_lo", "r_cn_MYH10_hi")]
for i, (lab, k, lo, hi) in enumerate(rows):
    for dy, split, mk, col in ((-0.15, "H1_test", "o", PAL["violet"]), (0.15, "H1_all", "s", PAL["mid"])):
        v = N[split]
        yy = i + dy
        ax.plot([v[lo], v[hi]], [yy, yy], color=col, lw=0.8)
        ax.scatter([v[k]], [yy], s=11, marker=mk, color=col, lw=0, zorder=3)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows], linespacing=1.0)
ax.set_ylim(len(rows) - 0.5, -0.6)
ax.set_xlim(-0.12, 0.55)
ax.set_xlabel(f"Partial r with {gene('MYH9')} effect")
ax.legend(handles=[Line2D([], [], marker="o", color=PAL["violet"], lw=0.8, ms=3, label="held-out patients"),
                   Line2D([], [], marker="s", color=PAL["mid"], lw=0.8, ms=3, label="all lines")],
          loc="lower right", handlelength=1.4)
panel_letter(fig, ax, "E", dx_mm=-24)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1 and the site copy")
