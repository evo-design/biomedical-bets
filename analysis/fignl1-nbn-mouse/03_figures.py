#!/usr/bin/env python3
"""Figure 1 of fignl1-nbn-mouse (reads results/ and numbers.json only)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

from common import HERE, RES, FIG, THRESH
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, SEQ_BLUE, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
LAW = pd.read_csv(RES / "mouse_lawson_last.tsv", sep="\t")
HTKO = pd.read_csv(RES / "human_tko_lines.tsv", sep="\t")
TKO = pd.read_csv(RES / "tko_mouse_vs_human.tsv", sep="\t")
DM24 = pd.read_csv(RES / "depmap24q4_summary.tsv", sep="\t")
DM26 = pd.read_csv(RES / "depmap26q1_calibrated.tsv", sep="\t").set_index("gene")
SANG = pd.read_csv(RES / "sanger_summary.tsv", sep="\t").set_index("gene")
HUMAG = pd.read_csv(RES / "humagne2d_summary.tsv", sep="\t").set_index("gene")
GW = pd.read_csv(RES / "tko_genomewide_medians.tsv", sep="\t")
IND = pd.read_csv(RES / "mouse_independent_lines.tsv", sep="\t").set_index("line")

SITE = HERE.parents[1] / "site/assets/figures/fignl1-nbn-mouse"
FIG.mkdir(exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)

HUM, MOU, VIO, DUSTY = PAL["blue"], PAL["mauve"], PAL["violet"], PAL["dusty"]

GENES_PLOT = ["FIGNL1", "NBN", "RAD50", "MRE11", "RNASEH2A", "RNASEH2B", "RNASEH2C", "RNASEH1", "XRCC5"]

fig = new_figure(129)

# ------------------------------------------------------------------ A. Platform-matched TKO/BAGEL screens
ax = mm_axes(fig, 21, 70, 68, 48)
rng = np.random.default_rng(7)
ngenes = len(GENES_PLOT)

# Horizontal subtle dividers between groups: [FIGNL1, NBN] | [RAD50, MRE11] | [RNASEH2A, 2B, 2C, H1] | [XRCC5]
for sep_idx in (1.5, 3.5, 7.5):
    ax.axhline(ngenes - 1 - sep_idx, color=PAL["light"], lw=0.6, zorder=0)

for i, g in enumerate(GENES_PLOT):
    y = ngenes - 1 - i
    hv = HTKO[g].dropna().values
    mv = LAW[g].dropna().values
    # Human lines (24) slightly below y; Mouse lines (6) slightly above y
    hjit = rng.uniform(-0.18, -0.02, len(hv))
    mjit = rng.uniform(0.05, 0.20, len(mv))
    ax.scatter(hv, y + hjit, s=9, facecolor=PAL["blue_light"], edgecolor=HUM, lw=0.45, alpha=0.85, zorder=2)
    ax.scatter(mv, y + mjit, s=14, facecolor=MOU, edgecolor=INK, lw=0.35, zorder=3)
    hmed, mmed = float(np.median(hv)), float(np.median(mv))
    ax.plot([hmed, hmed], [y - 0.24, y + 0.01], color=INK, lw=1.0, zorder=4)
    ax.plot([mmed, mmed], [y + 0.02, y + 0.27], color=INK, lw=1.0, zorder=4)
    ax.text(-1.42, y, gene(g), ha="right", va="center", fontsize=6.5)

ax.axvline(THRESH, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.axvline(1, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_xlim(-1.35, 2.35)
ax.set_ylim(-0.6, ngenes - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([-1, 0, 0.5, 1, 2])
ax.set_xticklabels(["-1", "0", "0.5", "1", "2"])
ax.set_xlabel("TKO/BAGEL scaled score (0, nonessential; 1, essential)")

# Legend above Panel A
ax.scatter([], [], s=14, facecolor=MOU, edgecolor=INK, lw=0.35, label=f"Mouse mTKO ({N['n_mouse_lawson_lines']} cancer lines)")
ax.scatter([], [], s=9, facecolor=PAL["blue_light"], edgecolor=HUM, lw=0.45, label=f"Human TKO ({N['n_human_tko_lines']} lines)")
ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.01), ncol=2, columnspacing=1.0, handletextpad=0.35, fontsize=6)

style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-19, dy_mm=6.0)

# ------------------------------------------------------------------ B. Cross-platform consistency (% lines >= 0.5)
ax = mm_axes(fig, 108, 70, 60, 48)
PLAT_COLS = [
    (f"Mouse\nmTKO\n(n={N['n_mouse_lawson_lines']:,})", "mouse_tko"),
    (f"Human\nTKO\n(n={N['n_human_tko_lines']:,})", "human_tko"),
    (f"Human\nHumagne\n(n={N['n_humagne_lines']:,})", "humagne"),
    (f"Human\nSanger\n(n={N['n_sanger_lines']:,})", "sanger"),
    (f"DepMap\n24Q4\n(n={N['n_depmap24q4_lines']:,})", "dm24"),
    (f"DepMap\n26Q1\n(n={N['n_depmap26q1_lines']:,})", "dm26"),
]

dm24_all = DM24[DM24.group == "all"].set_index("gene")
tko_all = TKO[TKO.human_set == "all_24"].set_index("gene")
mat = np.zeros((ngenes, len(PLAT_COLS)))
for i, g in enumerate(GENES_PLOT):
    mat[i, 0] = 100.0 * tko_all.loc[g, "mouse_n_ge_0p5"] / tko_all.loc[g, "mouse_n"]
    mat[i, 1] = 100.0 * tko_all.loc[g, "human_n_ge_0p5"] / tko_all.loc[g, "human_n"]
    mat[i, 2] = 100.0 * HUMAG.loc[g, "frac_ge_0p5"]
    mat[i, 3] = 100.0 * SANG.loc[g, "frac_ge_0p5"]
    mat[i, 4] = 100.0 * dm24_all.loc[g, "frac_dep_ge_0p5"]
    mat[i, 5] = 100.0 * DM26.loc[g, "frac_ge_0p5"]

cmap = LinearSegmentedColormap.from_list("bb_soft", ["#f5f7fb", "#dfe6f5", "#b5d1ff", "#7badff", "#5f8fe0"])
ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=100, interpolation="nearest")

# Grid lines between cells
for x in np.arange(-0.5, len(PLAT_COLS), 1.0):
    ax.axvline(x, color="white", lw=0.8)
for y in np.arange(-0.5, ngenes, 1.0):
    ax.axhline(y, color="white", lw=0.8)
# Emphasize mouse vs human divider
ax.axvline(0.5, color=INK, lw=0.7)
# Subtle horizontal group separators
for sep_idx in (1.5, 3.5, 7.5):
    ax.axhline(sep_idx, color=INK, lw=0.45, ls=(0, (2, 2)))

for i in range(ngenes):
    for j in range(len(PLAT_COLS)):
        val = mat[i, j]
        if val == 0 or val >= 99.95:
            txt = f"{val:.0f}"
        elif val < 9.95 or val >= 99.0:
            txt = f"{val:.1f}"
        else:
            txt = f"{int(np.floor(val + 0.5))}"
        ax.text(j, i, txt, ha="center", va="center", fontsize=5.8, color=INK)

ax.set_xticks(range(len(PLAT_COLS)))
ax.set_xticklabels([c[0] for c in PLAT_COLS], fontsize=5.5)
ax.xaxis.tick_top()
ax.tick_params(axis="x", length=0, pad=2.0)
ax.set_yticks(range(ngenes))
ax.set_yticklabels([gene(g) for g in GENES_PLOT], fontsize=6.2)
ax.tick_params(axis="y", length=0, pad=2.0)
for s in ("top", "right", "bottom", "left"):
    ax.spines[s].set_visible(False)
ax.set_xlabel("Dependent lines (% at or above 0.5)", labelpad=3.0)
panel_letter(fig, ax, "B", dx_mm=-16, dy_mm=6.0)

# ------------------------------------------------------------------ C. Genome-wide TKO mouse vs human scatter
ax = mm_axes(fig, 16, 11, 66, 44)
ax.scatter(GW.human_median, GW.mouse_median, s=1.1, color=PAL["mid2"], alpha=0.55, lw=0, rasterized=True, zorder=1)
lim = (-0.7, 2.6)  # covers every ortholog (human medians reach 2.51)
assert GW.human_median.between(*lim).all() and GW.mouse_median.between(*lim).all(), "points outside panel C limits"
ax.plot(lim, lim, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=2)

HIGHLIGHT = [
    ("FIGNL1", MOU, (-0.40, 1.34)),
    ("NBN", MOU, (-0.42, 0.72)),
    ("RAD50", DUSTY, (0.20, 1.48)),
    ("MRE11", DUSTY, (0.62, 1.96)),
    ("RNASEH2A", VIO, (1.42, 0.96)),
    ("XRCC5", HUM, (1.06, 0.02)),
    ("AFG3L2", HUM, (1.58, -0.30)),
]
gwm = GW.set_index("symbol")
for sym, col, (tx, ty) in HIGHLIGHT:
    r = gwm.loc[sym]
    ax.scatter([r.human_median], [r.mouse_median], s=20, facecolor=col, edgecolor=INK, lw=0.45, zorder=4)
    ax.annotate(
        gene(sym), (r.human_median, r.mouse_median), xytext=(tx, ty),
        fontsize=6, ha="center", va="center",
        arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=1, shrinkB=2.5),
        zorder=5,
    )

ax.set_xlim(lim)
ax.set_ylim(lim)
ax.set_xticks([0, 1, 2])
ax.set_yticks([0, 1, 2])
ax.set_xlabel(f"Human TKO median ({N['n_human_tko_lines']} lines)")
ax.set_ylabel(f"Mouse mTKO median ({N['n_mouse_lawson_lines']} lines)")
ax.text(-0.62, 2.48, f"{N['n_tko_genomewide_orthologs']:,} 1:1 orthologs", ha="left", va="top", fontsize=6)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-14, dy_mm=2.0)

# ------------------------------------------------------------------ D. Independent mouse screens beyond Lawson mTKO
ax = mm_axes(fig, 120, 11, 48, 44)
MOUSE_ROWS = [
    (f"Lawson mTKO ({N['n_mouse_lawson_lines']} lines)", LAW["FIGNL1"].values, LAW["NBN"].values, True),
    ("Primary Treg (Brie)", [IND.loc["Treg", "FIGNL1"]], [IND.loc["Treg", "NBN"]], False),
    ("R1 ESC (Brie)", [IND.loc["R1 ESC", "FIGNL1"]], [IND.loc["R1 ESC", "NBN"]], False),
    ("JM8 ESC (Yusa)", [IND.loc["JM8 ESC", "FIGNL1"]], [IND.loc["JM8 ESC", "NBN"]], False),
    ("NIH/3T3 (Bassik)", [IND.loc["NIH/3T3", "FIGNL1"]], [IND.loc["NIH/3T3", "NBN"]], False),
    ("Ba/F3 pro-B (Sabatini)", [IND.loc["Ba/F3", "FIGNL1"]], [IND.loc["Ba/F3", "NBN"]], False),
    ("YUMM1.7 (StAR)", [IND.loc["YUMM1.7", "FIGNL1"]], [IND.loc["YUMM1.7", "NBN"]], False),
]
nm = len(MOUSE_ROWS)
ax.axhline(nm - 1.5, color=PAL["mid"], lw=0.5, zorder=0)

for i, (lab, fv, nv, multi) in enumerate(MOUSE_ROWS):
    y = nm - 1 - i
    ax.axhline(y, color=PAL["faint"], lw=0.5, zorder=0)
    if multi:
        ax.scatter(fv, np.full(len(fv), y + 0.14), s=11, facecolor=MOU, edgecolor=INK, lw=0.35, zorder=3)
        ax.scatter(nv, np.full(len(nv), y - 0.14), s=11, facecolor="white", edgecolor=VIO, lw=0.75, zorder=3)
        ax.plot([np.median(fv), np.median(fv)], [y + 0.02, y + 0.26], color=INK, lw=0.9, zorder=4)
        ax.plot([np.median(nv), np.median(nv)], [y - 0.26, y - 0.02], color=INK, lw=0.9, zorder=4)
    else:
        ax.scatter(fv, [y + 0.12], s=18, facecolor=MOU, edgecolor=INK, lw=0.4, zorder=3)
        ax.scatter(nv, [y - 0.12], s=18, facecolor="white", edgecolor=VIO, lw=0.85, zorder=3)
    ax.text(-0.08, y, lab, ha="right", va="center", fontsize=6)

ax.axvline(THRESH, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.axvline(1, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_xlim(-0.02, 1.65)
ax.set_ylim(-0.6, nm - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0, 0.5, 1, 1.5])
ax.set_xlabel("Mouse scaled knockout score")

ax.scatter([], [], s=16, facecolor=MOU, edgecolor=INK, lw=0.4, label=gene("Fignl1"))
ax.scatter([], [], s=16, facecolor="white", edgecolor=VIO, lw=0.85, label=gene("Nbn"))
ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.01), ncol=2, columnspacing=0.8, handletextpad=0.3, fontsize=6)

style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-28, dy_mm=2.0)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
