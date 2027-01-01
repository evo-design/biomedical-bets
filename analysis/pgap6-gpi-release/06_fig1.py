"""Figure 1: two PGAP6 haplotypes lower the same GPI-anchored plasma proteins in UK Biobank Olink data.
Reads results/ only; writes figures/fig1.{pdf,png} and the site copy."""
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site/assets/figures/pgap6-gpi-release"
NAMED = ["CNTN1", "CNTN3", "NCAM2", "LYPD3", "CFC1", "EFNA1", "EFNA4", "ART3", "UMOD", "PRSS8"]
LABEL = {"CNTN1": "Contactin-1", "CNTN3": "Contactin-3", "LYPD3": "LYPD3", "PRSS8": "Prostasin", "NCAM2": "NCAM2",
         "CFC1": "CFC1", "TDGF1": "CRIPTO", "NCAM1": "NCAM1"}
GPI_C, BG_C, OTHER_C = PAL["magenta"], PAL["mid"], PAL["blue"]


def swarm_x(vals, center, width=0.38, bin_w=0.5, step=0.05):
    vals = np.asarray(vals, float)
    order = np.argsort(vals, kind="stable")
    xs = np.zeros(len(vals))
    bins = {}
    for i in order:
        b = int(np.floor(vals[i] / bin_w))
        k = bins.get(b, 0)
        bins[b] = k + 1
        off = ((k + 1) // 2) * (1 if k % 2 else -1) * step
        xs[i] = center + max(-width, min(width, off))
    return xs


ps = pd.read_csv(RES / "plasma_scan.tsv", sep="\t")
ps["lee_class"] = ps.lee_class.fillna("")
fig = new_figure(height_mm=70)

# ---- A: schematic ---------------------------------------------------------------------------------------------------
ax = mm_axes(fig, 2, 4, 40, 60)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")
ax.add_patch(Rectangle((2, 44), 96, 9, fc=PAL["light"], ec="none"))
ax.add_patch(FancyBboxPatch((8, 37), 16, 23, boxstyle="round,pad=0,rounding_size=4", fc=PAL["blue_light"], ec="none",
                            zorder=3))
ax.text(16, 33, "PGAP6", ha="center", va="top", fontsize=6)
ax.plot([52, 52], [53, 63], color=INK, lw=0.7, zorder=3)
for y in (56, 59.5):
    ax.add_patch(Ellipse((52, y), 2.8, 2.8, fc=PAL["wheat"], ec="none", zorder=4))
ax.add_patch(Ellipse((52, 72), 16, 11, fc=PAL["magenta_light"], ec="none", zorder=3))
ax.text(52, 72, "GPI protein", ha="center", va="center", fontsize=5.5, zorder=5)
ax.add_patch(FancyArrowPatch((25, 50), (49, 55), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=INK,
                             linestyle=(0, (2, 1.5)), zorder=4))
ax.add_patch(FancyArrowPatch((60, 78), (72, 89), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=INK))
ax.add_patch(Ellipse((84, 92), 15, 10, fc=PAL["magenta"], ec="none", alpha=0.55))
ax.text(84, 92, "Plasma", ha="center", va="center", fontsize=5.5)
ax.text(4, 22, f"Common haplotype ({gene('PGAP6')} I310V)", ha="left", va="center", fontsize=6)
ax.text(4, 13, f"Low-frequency haplotype ({gene('PGAP6')} R567W)", ha="left", va="center", fontsize=6)
ax.text(4, 4, "Both lower the same plasma proteins", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=1.5)

# ---- B: z at the two haplotypes -------------------------------------------------------------------------------------
ax = mm_axes(fig, 52, 12, 38, 52)
style_axes(ax)
ax.axhline(0, color=PAL["mid2"], lw=0.5, zorder=1)
ax.axvline(0, color=PAL["mid2"], lw=0.5, zorder=1)
isgpi = ps.gpi_any | (ps.lee_class != "")   # GPI-anchored in UniProt or graded by Lee et al. 2020
bg = ps[~isgpi]
gp = ps[isgpi]
ax.scatter(bg.z_rs2071916, bg.z_rs3743887, s=5, color=BG_C, lw=0, zorder=2)
ax.scatter(gp.z_rs2071916, gp.z_rs3743887, s=7, color=GPI_C, lw=0, zorder=3)
off = {"CNTN1": (1.5, 1.4, "left"), "CNTN3": (-1.5, 0.0, "right"), "LYPD3": (-1.5, 0.0, "right"),
       "PRSS8": (1.5, 0.0, "left"), "NCAM2": (0.0, 1.4, "center"), "CFC1": (-1.5, 0.3, "right")}
for p, (dx, dy, ha) in off.items():
    r = ps[ps.protein == p].iloc[0]
    ax.text(r.z_rs2071916 + dx, r.z_rs3743887 + dy, LABEL[p], ha=ha, va="center", fontsize=5.5)
ax.set_ylim(-24, 6)
ax.set_xlabel("z, common haplotype (rs2071916-C)")
ax.set_ylabel("z, R567W (rs3743887-A)")
panel_letter(fig, ax, "B", dx_mm=-9)

# ---- C: Lee et al. 2020 classes -------------------------------------------------------------------------------------
order = ["High", "Medium", "Low", "Resistant"]
ax = mm_axes(fig, 102, 12, 30, 52)
style_axes(ax)
ax.axhline(0, color=PAL["mid2"], lw=0.5, zorder=1)
for i, c in enumerate(order):
    g = ps[ps.lee_class == c]
    col = OTHER_C if c != "Resistant" else BG_C
    ax.scatter(swarm_x(g.z_rs2071916, i, bin_w=1.2, step=0.09), g.z_rs2071916, s=7, color=col, lw=0, zorder=3)
for p, ha, dx in [("CNTN1", "left", 0.15), ("PRSS8", "left", 0.15), ("TDGF1", "left", 0.15), ("CFC1", "left", 0.15)]:
    r = ps[ps.protein == p].iloc[0]
    ax.text(order.index(r.lee_class) + dx, r.z_rs2071916, LABEL[p], ha=ha, va="center", fontsize=5.5)
ax.set_xticks(range(4))
ax.set_xticklabels(["High", "Medium", "Low", "Resistant"], rotation=35, ha="right")
ax.set_xlim(-0.5, 3.9)
ax.set_ylabel("z, common haplotype")
ax.set_xlabel("Release by PGAP6 in cells")
panel_letter(fig, ax, "C", dx_mm=-9)

# ---- D: candidate targets, other GPI-anchored, and random proteins --------------------------------------------------
ax = mm_axes(fig, 144, 12, 26, 52)
style_axes(ax)
ax.axhline(0, color=PAL["mid2"], lw=0.5, zorder=1)
groups = [(ps[ps.protein.isin(NAMED)].z_rs2071916, PAL["magenta"]),
          (ps[ps.gpi_any & ~ps.protein.isin(NAMED)].z_rs2071916, PAL["magenta_light"]),
          (ps[ps.background.astype(bool)].z_rs2071916, BG_C)]
for i, (v, c) in enumerate(groups):
    ax.scatter(swarm_x(v, i, bin_w=0.7, step=0.045), v, s=4, color=c, lw=0, zorder=3)
ax.set_xticks(range(3))
ax.set_xticklabels([f"Targets\n({len(groups[0][0])})", f"Other\nGPI ({len(groups[1][0])})",
                    f"Random\n({len(groups[2][0])})"])
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("z, common haplotype")
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
