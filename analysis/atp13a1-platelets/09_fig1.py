#!/usr/bin/env python3
"""Figure 1: truncating ATP13A1 variants and platelet count in UK Biobank exomes.

(A) schematic; (B) per-allele effect of the ATP13A1 pLoF burden on blood-cell traits and body mass index;
(C) platelet count against mean platelet volume for ATP13A1 and two reference macrothrombocytopenia genes;
(D) allelic series for plateletcrit. Reads results/ only.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import RES, TRAITS, SLUG  # noqa: E402

FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
B = pd.read_csv(RES / "burden_rows.tsv", sep="\t", dtype={"field": str})
R = pd.read_csv(RES / "reference_genes.tsv", sep="\t", dtype={"field": str})
S = pd.read_csv(RES / "allelic_series.tsv", sep="\t", dtype={"field": str}).set_index("field")
V = pd.read_csv(RES / "variants_30090.tsv", sep="\t")

PLT = PAL["magenta"]
fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 4, 56, 44, 42)
ax.set_xlim(0, 44)
ax.set_ylim(0, 42)
ax.axis("off")
# ER membrane (two leaflets) with ATP13A1 spanning it and a misinserted helix being pulled out
for y in (30.5, 33.5):
    ax.plot([2, 42], [y, y], color=PAL["mid"], lw=1.2, solid_capstyle="butt")
ax.add_patch(FancyBboxPatch((9, 27), 9, 10, boxstyle="round,pad=0.2,rounding_size=2", fc=PAL["violet_light"],
                            ec=PAL["violet"], lw=0.6))
ax.text(13.5, 38.8, gene("ATP13A1"), ha="center", va="bottom", fontsize=6.5)
ax.add_patch(Rectangle((24.5, 29.0), 1.6, 6.0, fc=PAL["peach"], ec="none"))
ax.annotate("", xy=(25.3, 40.5), xytext=(25.3, 36.0),
            arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK, mutation_scale=6))
ax.text(42, 27.6, "ER membrane", ha="right", va="center", fontsize=6)
ax.text(27.3, 39.5, "mistargeted\nhelix removed", ha="left", va="center", fontsize=6, linespacing=1.0)
# platelets: non-carriers vs carriers of one truncated copy (fewer, same size)
rng = np.random.default_rng(3)


def dots(y0, n):
    xs = np.linspace(4, 40, 14)
    keep = np.sort(rng.choice(len(xs), n, replace=False))
    for i in keep:
        ax.add_patch(Circle((xs[i], y0 + rng.uniform(-1.2, 1.2)), 0.95, fc=PAL["magenta_light"], ec=PLT, lw=0.5))


ax.text(2, 21.5, "Two intact copies", ha="left", va="bottom", fontsize=6)
dots(17.5, 13)
ax.text(2, 8.5, "One truncated copy", ha="left", va="bottom", fontsize=6)
dots(4.5, 11)
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=-1.5)

# ------------------------------------------------------------------ B: blood-cell traits, per-allele effect
order = ["30080", "30090", "30100", "30110", "30010", "30020", "30040", "30250", "30000", "30140", "30120", "30130",
         "21001"]
lab = {"30080": "Platelet count", "30090": "Plateletcrit", "30100": "Mean platelet volume",
       "30110": "Platelet distribution width", "30010": "Red cell count", "30020": "Hemoglobin",
       "30040": "Mean red cell volume", "30250": "Reticulocyte count", "30000": "White cell count",
       "30140": "Neutrophil count", "30120": "Lymphocyte count", "30130": "Monocyte count", "21001": "Body mass index"}
pl = B[B.burden_set == "pLoF"].set_index("field")
ax = mm_axes(fig, 84, 56, 35, 42)
style_axes(ax)
for i, f in enumerate(order):
    r = pl.loc[f]
    y = len(order) - 1 - i
    c = PLT if f in ("30080", "30090") else (PAL["blue"] if f == "21001" else PAL["ink2"])
    ax.plot([r.per_allele_lo, r.per_allele_hi], [y, y], color=c, lw=0.8, solid_capstyle="butt")
    ax.plot(r.per_allele, y, "o", ms=3.0, mfc=c, mec="none")
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([lab[f] for f in order][::-1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.7, len(order) - 0.3)
ax.set_xlim(-0.7, 0.6)
ax.set_xticks([-0.6, -0.3, 0, 0.3, 0.6])
ax.set_xlabel("Effect per truncating allele (SD)")
panel_letter(fig, ax, "B", dx_mm=-37, dy_mm=-1.5)

# ------------------------------------------------------------------ C: count vs MPV, ATP13A1 and reference genes
ax = mm_axes(fig, 141, 62, 28, 36)
style_axes(ax)
col = {"ATP13A1": PLT, "TUBB1": PAL["ink2"], "GP1BA": PAL["ink2"]}
offs = {"ATP13A1": (0.07, 0.10), "TUBB1": (0.07, -0.13), "GP1BA": (0.07, 0.06)}
for g in ["TUBB1", "GP1BA", "ATP13A1"]:
    x = R[(R.gene == g) & (R.field == "30080")].iloc[0]
    y = R[(R.gene == g) & (R.field == "30100")].iloc[0]
    c = col[g]
    ax.plot([x.per_allele_lo, x.per_allele_hi], [y.per_allele, y.per_allele], color=c, lw=0.8)
    ax.plot([x.per_allele, x.per_allele], [y.per_allele_lo, y.per_allele_hi], color=c, lw=0.8)
    ax.plot(x.per_allele, y.per_allele, "o", ms=3.2, mfc=c, mec="none")
    ax.text(x.per_allele + offs[g][0], y.per_allele + offs[g][1], gene(g), fontsize=6, ha="left", va="center")
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_xlim(-1.25, 0.2)
ax.set_ylim(-0.4, 1.4)
ax.set_xticks([-1.2, -0.8, -0.4, 0])
ax.set_xlabel("Platelet count (SD per allele)")
ax.set_ylabel("Platelet volume (SD per allele)")
panel_letter(fig, ax, "C", dx_mm=-14, dy_mm=-1.5)

# ------------------------------------------------------------------ D: allelic series, plateletcrit
s = S.loc["30090"]
a3 = V[V.AC >= 3].sort_values(["AC", "Pvalue"], ascending=[False, True])
rows = [(f"{r.protein} ({int(round(r.AC))})", r.BETA, r.se, "var", r.AC) for r in a3.itertuples()]
rows += [(f"{int(s.lt3_n)} variants with 1 or 2 alleles ({int(round(s.lt3_alleles))})", s.lt3_ivw_beta, s.lt3_ivw_se,
          "pool", s.lt3_alleles)]
rows += [(f"All {int(s.n_variants)} variants ({int(round(s.total_ac))})", s.ivw_beta, s.ivw_se, "all", s.total_ac)]
rows += [(f"All without {s.ac3_top_protein} ({int(round(s.total_ac - s.ac3_top_ac))})", s.lto_beta, s.lto_se, "lto",
          s.total_ac - s.ac3_top_ac)]
ax = mm_axes(fig, 52, 9, 56, 37)
style_axes(ax)
n = len(rows)
for i, (name, b, se, kind, ac) in enumerate(rows):
    y = n - 1 - i
    c = PLT if kind in ("all", "lto") else (PAL["violet"] if kind == "pool" else PAL["ink2"])
    lo, hi = b - 1.96 * se, b + 1.96 * se
    ax.plot([max(lo, -2.4), min(hi, 1.4)], [y, y], color=c, lw=0.8, solid_capstyle="butt")
    if lo < -2.4:
        ax.plot(-2.4, y, marker="<", ms=2.5, mfc=c, mec="none")
    if hi > 1.4:
        ax.plot(1.4, y, marker=">", ms=2.5, mfc=c, mec="none")
    mk = "D" if kind in ("all", "lto", "pool") else "o"
    ax.plot(b, y, mk, ms=2.2 + 0.9 * np.sqrt(ac) if kind == "var" else 3.4, mfc=c, mec="none")
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.axhline(2.5, color=PAL["light"], lw=0.5, zorder=0)
ax.set_yticks(range(n))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, n - 0.4)
ax.set_xlim(-2.4, 1.4)
ax.set_xticks([-2, -1, 0, 1])
ax.set_xlabel("Plateletcrit (SD per allele)")
panel_letter(fig, ax, "D", dx_mm=-48, dy_mm=-1.5)

# ------------------------------------------------------------------ E: burden masks as controls (z scores)
ax = mm_axes(fig, 126, 9, 43, 37)
style_axes(ax, grid=True)
sets = [("pLoF", "Truncating"), ("missenseLC", "Missense"), ("synonymous", "Synonymous")]
w = 0.36
for j, (code, cc) in enumerate([("30080", PLT), ("30090", PAL["magenta_light"])]):
    for i, (bs, _) in enumerate(sets):
        r = B[(B.burden_set == bs) & (B.field == code)].iloc[0]
        ax.bar(i + (j - 0.5) * w, r.z, width=w, color=cc, ec=PLT if j else "none", lw=0.5)
ax.axhline(0, color=INK, lw=0.5)
for yy in (-1.96, 1.96):
    ax.axhline(yy, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s for _, s in sets])
ax.tick_params(axis="x", length=0)
ax.set_ylim(-6, 2.5)
ax.set_ylabel("Burden z score")
h1 = Rectangle((0, 0), 1, 1, fc=PLT, ec="none")
h2 = Rectangle((0, 0), 1, 1, fc=PAL["magenta_light"], ec=PLT, lw=0.5)
ax.legend([h1, h2], ["Platelet count", "Plateletcrit"], loc="lower right", fontsize=6)
panel_letter(fig, ax, "E", dx_mm=-9, dy_mm=-1.5)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("09_fig1.py: done")
