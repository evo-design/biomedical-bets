"""Figure 1: PAFAH1B3 falls relative to PAFAH1B2 in senescent human fibroblasts.

    python3 analysis/pafah-subunit-switch/04_fig1.py

Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, Patch

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

R = A / "results"
N = json.load(open(A / "numbers.json"))
rc = pd.read_csv(R / "rna_contrasts.tsv", sep="\t")
fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 4, 63, 44, 43)
ax.set_xlim(0, 44)
ax.set_ylim(0, 44)
ax.axis("off")


def complex_(x0, left, right, label):
    for dx in (0, 7.4):
        ax.add_patch(Circle((x0 + 3.7 + dx, 33), 3.5, fc=PAL["light"], ec=INK, lw=0.5))
    ax.text(x0 + 7.4, 39.2, "LIS1 dimer", ha="center", va="bottom", fontsize=6)
    for dx, c in ((0, left), (7.4, right)):
        ax.add_patch(Circle((x0 + 3.7 + dx, 25), 3.5, fc=PAL[c], ec=INK, lw=0.5))
    ax.text(x0 + 3.7, 25, "α1" if left == "magenta_light" else "α2", ha="center", va="center", fontsize=6)
    ax.text(x0 + 11.1, 25, "α2", ha="center", va="center", fontsize=6)
    ax.text(x0 + 7.4, 18.6, label, ha="center", va="top", fontsize=6)


complex_(1, "magenta_light", "blue_light", "Proliferating")
complex_(26, "blue_light", "blue_light", "Senescent")
ax.add_patch(FancyArrowPatch((18.6, 25), (25.4, 25), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=INK))
ax.add_patch(Circle((4.5, 8.5), 1.6, fc=PAL["magenta_light"], ec=INK, lw=0.5))
ax.text(7.0, 8.5, "α1 = PAFAH1B3", va="center", fontsize=6)
ax.add_patch(Circle((4.5, 3.5), 1.6, fc=PAL["blue_light"], ec=INK, lw=0.5))
ax.text(7.0, 3.5, "α2 = PAFAH1B2", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=1.5)

# ---------------------------------------------------------------- B: 19 fibroblast contrasts and 2 endothelial
ax = mm_axes(fig, 62, 66, 62, 40)
style_axes(ax)
groups = [("Six\nmodels", (rc.dataset == "GSE130727") & (rc.cls == "fib_sen")),
          ("Five\nstrains", rc.dataset == "GSE63577"),
          ("LF1", (rc.dataset == "GSE268487") & (rc.cls == "fib_sen")),
          ("IMR-90 vs\nquiescent", (rc.dataset == "GSE227766") & (rc.cls == "fib_sen")),
          ("Three\nseries", rc.dataset.isin(["GSE56293", "GSE61130"]) | ((rc.dataset == "GSE19018") & (rc.cls == "fib_sen"))),
          ("Endo-\nthelial", rc.cls == "endo_sen")]
rng = np.random.default_rng(1)
for i, (lab, m) in enumerate(groups):
    v = rc[m].B3_B2.values
    x = i + rng.uniform(-0.18, 0.18, len(v))
    col = PAL["sage"] if lab.startswith("Endo") else PAL["blue"]
    ax.scatter(x, v, s=11, color=col, edgecolor=INK, linewidth=0.3, zorder=3)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[0] for g in groups], fontsize=6)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(-2.8, 0.6)
ax.set_ylabel(f"{gene('PAFAH1B3')}/{gene('PAFAH1B2')} RNA\n(log2 change)")
panel_letter(fig, ax, "B")

# ---------------------------------------------------------------- C: growth arrest versus senescence, RNA and footprints
ax = mm_axes(fig, 139, 66, 30, 40)
style_axes(ax)
r = N["imr90_ribo"]
labs = ["Q vs P", "S vs Q", "Q vs C", "IR vs Q", "Etop vs Q"]
rna = [N["lf1"]["q_vs_p"], N["lf1"]["s_vs_q"], r["RNA_quiescent_vs_cycling"], r["RNA_irradiated_vs_quiescent"],
       r["RNA_etoposide_vs_quiescent"]]
ribo = [np.nan, np.nan, r["Ribo_quiescent_vs_cycling"], r["Ribo_irradiated_vs_quiescent"], r["Ribo_etoposide_vs_quiescent"]]
x = np.array([0, 1, 2.6, 3.6, 4.6])
cols = [PAL["mid"], PAL["blue"], PAL["mid"], PAL["blue"], PAL["blue"]]
ax.bar(x - 0.19, rna, width=0.38, color=cols, edgecolor=INK, linewidth=0.3, label="RNA")
ax.bar(x[2:] + 0.19, ribo[2:], width=0.38, color=[PAL["mid2"], PAL["violet_mid"], PAL["violet_mid"]], edgecolor=INK,
       linewidth=0.3, hatch="////", label="Footprints")
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(x)
ax.set_xticklabels(labs, rotation=60, ha="right", fontsize=6)
ax.set_ylim(-1.6, 0.2)
ax.text(0.5, 0.12, "LF1", ha="center", va="bottom", fontsize=6)
ax.text(3.6, 0.12, "IMR-90", ha="center", va="bottom", fontsize=6)
ax.set_ylabel("log2 change")
ax.legend(handles=[Patch(fc="white", ec=INK, lw=0.3, label="RNA"), Patch(fc="white", ec=INK, lw=0.3, hatch="////", label="Footprints")],
          loc="lower left", fontsize=6, bbox_to_anchor=(0.0, 0.0))
panel_letter(fig, ax, "C", dx_mm=-8)

# ---------------------------------------------------------------- D: per-cell protein and the size prediction
ax = mm_axes(fig, 14, 12, 44, 38)
style_axes(ax)
p = N["protein"]
vals = [p["equal_cell_B3"], p["equal_cell_B2"], p["equal_cell_B3_B2"], p["hlf_predicted"], p["hlf_disattenuated"],
        p["rpe_disattenuated"]]
labs = ["B3", "B2", "B3/B2", "Size,\nHLF", "Size,\nHLF*", "Size,\nRPE-1*"]
cols = [PAL["magenta_light"], PAL["blue_light"], PAL["blue"], PAL["mid2"], PAL["mid2"], PAL["mid2"]]
xx = np.array([0, 1, 2, 3.3, 4.3, 5.3])
ax.bar(xx, vals, width=0.7, color=cols, edgecolor=INK, linewidth=0.3)
ax.axhline(0, color=INK, lw=0.5)
ax.axvline(2.65, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(xx)
ax.set_xticklabels(labs, fontsize=6)
ax.set_ylim(-0.65, 0.45)
ax.set_ylabel("Protein per cell, IMR-90\n(log2 change)")
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: cell-size slope in growing cells
ax = mm_axes(fig, 77, 12, 36, 38)
style_axes(ax)
sz = pd.read_csv(R / "size_slopes.tsv", sep="\t")
rows = [("HLF, rep. 1", "HLF_G1", "rep1"), ("HLF, rep. 2", "HLF_G1", "rep2"), ("RPE-1", "RPE_G1", "mean"),
        ("RPE-1, fixed\nploidy", "RPE_fixed_ploidy_G1size", "mean"), ("RPE-1, ploidy", "RPE_ploidy", "mean")]
v = [sz[(sz.cells == c) & (sz.slope == k)].B3_B2.iloc[0] for _, c, k in rows]
yy = np.arange(len(rows))[::-1]
ax.barh(yy, v, height=0.6, color=[PAL["dusty"]] * 4 + [PAL["mid2"]], edgecolor=INK, linewidth=0.3)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(yy)
ax.set_yticklabels([r[0] for r in rows], fontsize=6)
ax.set_xlim(-0.4, 0.05)
ax.set_xlabel("B3/B2 protein change per\ndoubling of volume (log2)")
panel_letter(fig, ax, "E", dx_mm=-17)

# ---------------------------------------------------------------- F: donor age, with and without size scores
# (every model adjusts for sex, BMI, and race; "unadjusted" in numbers.json means no size score)
ax = mm_axes(fig, 139, 12, 30, 38)
style_axes(ax)
d = N["donor"]
rows = [("No size score", d["unadjusted"]), ("+ size, HLF", d["adj_hlf"]), ("+ size, RPE-1", d["adj_rpe"]),
        ("+ size, fixed\nploidy", d["adj_fixed_ploidy"]), ("+ ploidy\n(control)", d["adj_ploidy"])]
yy = np.arange(len(rows))[::-1]
for y_, (lab, e) in zip(yy, rows):
    c = PAL["blue"] if lab == "No size score" else (PAL["mid"] if "control" in lab else PAL["dusty"])
    ax.plot([e["lo"], e["hi"]], [y_, y_], color=INK, lw=0.6, zorder=2)
    ax.scatter([e["slope"]], [y_], s=14, color=c, edgecolor=INK, linewidth=0.3, zorder=3)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(yy)
ax.set_yticklabels([r[0] for r in rows], fontsize=6)
ax.set_xlim(-0.045, 0.01)
ax.set_xticks([-0.04, -0.02, 0])
ax.set_xlabel("B3/B2 protein change\nper decade of donor age")
panel_letter(fig, ax, "F", dx_mm=-17)

audit_text(fig)
out = A / "figures" / "fig1"
save(fig, str(out))
site = A.parents[1] / "site" / "assets" / "figures" / A.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
