#!/usr/bin/env python3
"""Figure 1 for atg4c-liver-shbg: ATG4C loss-of-function carriers have lower AST and ALP and higher SHBG.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import GB_SIG  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "atg4c-liver-shbg" / "fig1.png"

C_HI, C_LIVER, C_GUT, C_UKB, C_FG = PAL["magenta"], PAL["blue"], PAL["red"], PAL["blue"], PAL["magenta"]
ph = pd.read_csv(RES / "phewas.tsv", sep="\t")
var = pd.read_csv(RES / "variants.tsv", sep="\t")
gbt = pd.read_csv(RES / "genebass_traits.tsv", sep="\t").set_index("trait")
F = N["finngen"]
V = N["variants"]
FINNGEN_ALLELES = F["variants"]

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: phenome-wide burden results
cat = ph.category.fillna("")
group = np.select([cat.str.contains("Blood biochemistry"), cat.str.contains("Blood count"),
                   cat.str.contains("Anthropometry"), ph.trait_type == "continuous"], [0, 1, 2, 3], 4)
ph["group"] = group
ph["mlogp"] = -np.log10(ph.Pvalue_Burden)
ph = ph.sort_values(["group", "analysis_id"]).reset_index(drop=True)
ph["x"] = ph.group + 0.08 + 0.84 * (ph.groupby("group").cumcount() + 0.5) / ph.groupby("group").analysis_id.transform("size")
GROUPS = ["Blood\nbiochemistry", "Blood\ncounts", "Body\nmeasures", "Other\nmeasures", "Diagnoses and\noperations"]
axA = mm_axes(fig, 12, 64, 92, 43)
style_axes(axA)
for i in range(5):
    if i % 2 == 0:
        axA.axvspan(i, i + 1, color=PAL["faint"], lw=0, zorder=0)
LABEL = {"continuous-30830-both_sexes--irnt": ("SHBG", C_HI, (0.12, 0.0), "left"),
         "continuous-30650-both_sexes--irnt": ("AST", C_LIVER, (0.12, 0.0), "left"),
         "continuous-30610-both_sexes--irnt": ("ALP", C_LIVER, (0.1, 0.5), "left"),
         "continuous-30730-both_sexes--irnt": ("GGT", C_LIVER, (0.12, 0.0), "left"),
         "continuous-30140-both_sexes--irnt": ("Neutrophils", PAL["ink2"], (0.1, 0.35), "left"),
         "categorical-20004-both_sexes-1479-": ("Varicose vein surgery", PAL["ink2"], (-0.08, 0.45), "right"),
         "categorical-CrohnsDisease_custom-both_sexes--custom": ("Crohn's disease", C_GUT, (-0.08, 0.0), "right"),
         "categorical-ColorectalCancer_custom-both_sexes--custom": ("Colorectal cancer", C_GUT, (-0.08, 0.15), "right")}
rest = ph[~ph.analysis_id.isin(LABEL)]
for up, mk in ((True, "^"), (False, "v")):
    s = rest[(rest.BETA_Burden > 0) == up]
    axA.scatter(s.x, s.mlogp, s=3.5, marker=mk, color=PAL["mid"], edgecolor="none", zorder=2, rasterized=True)
for aid, (lab, col, (dx, dy), ha) in LABEL.items():
    r = ph[ph.analysis_id == aid].iloc[0]
    axA.scatter([r.x], [r.mlogp], s=16, marker="^" if r.BETA_Burden > 0 else "v", color=col, edgecolor="none", zorder=4)
    axA.text(r.x + dx, r.mlogp + dy, lab, ha=ha, va="center", fontsize=6)
bonf, gsig = N["genebass"]["bonferroni"], GB_SIG
axA.axhline(-np.log10(bonf), color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axA.axhline(-np.log10(gsig), color=PAL["ink2"], lw=0.5, ls=(0, (1, 1.5)), zorder=1)
axA.set_xlim(0, 5)
axA.set_xticks(np.arange(5) + 0.5)
axA.set_xticklabels(GROUPS)
axA.tick_params(axis="x", length=0)
axA.set_ylim(0, 10)
axA.set_ylabel("Burden −log10 P")
axA.legend(handles=[Line2D([], [], marker="^", ls="", color=PAL["ink2"], markersize=3.2, label="Higher in carriers"),
                    Line2D([], [], marker="v", ls="", color=PAL["ink2"], markersize=3.2, label="Lower in carriers")],
           loc="upper right", bbox_to_anchor=(1.0, 1.04), fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-11)

# ------------------------------------------------------------------ B: UK Biobank and FinnGen z by trait
ORDER = [("AST", "AST"), ("ALP", "ALP"), ("GGT", "GGT"), ("ALT", "ALT"), ("SHBG", "SHBG"),
         ("testosterone", "Testosterone")]
axB = mm_axes(fig, 128, 66, 40, 37)
style_axes(axB)
for x in (-1.96, 1.96):
    axB.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axB.axvline(0, color=INK, lw=0.5, zorder=1)
ys = np.arange(len(ORDER))[::-1]
for y, (k, _) in zip(ys, ORDER):
    if k in ("AST", "ALP", "SHBG"):
        axB.axhspan(y - 0.5, y + 0.5, color=PAL["faint"], lw=0, zorder=0)
    axB.scatter([gbt.loc[k, "z"]], [y + 0.16], s=12, marker="o", color=C_UKB, edgecolor="none", zorder=3)
    axB.scatter([F[k]["z"]], [y - 0.16], s=11, marker="s", color=C_FG, edgecolor="none", zorder=3)
axB.set_yticks(ys)
axB.set_yticklabels([o[1] for o in ORDER])
axB.set_ylim(-0.6, len(ORDER) - 0.4)
axB.set_xlim(-7, 7)
axB.set_xticks([-6, -3, 0, 3, 6])
axB.set_xlabel("z, carriers vs others")
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.legend(handles=[Line2D([], [], marker="o", ls="", color=C_UKB, markersize=3.2, label="UK Biobank"),
                    Line2D([], [], marker="s", ls="", color=C_FG, markersize=3.0, label="FinnGen")],
           loc="lower center", bbox_to_anchor=(0.45, 0.99), fontsize=6, ncol=2, columnspacing=1.0)
panel_letter(fig, axB, "B", dx_mm=-20, dy_mm=5.5)


# ------------------------------------------------------------------ C, D: per-variant z along the protein
LABEL_POS = {("AST", "p.Val320GlyfsTer8"): (-26, 0, "right"), ("AST", "p.Arg389Ter"): (0, 0.5, "center"),
             ("SHBG", "p.Val320GlyfsTer8"): (26, 0, "left"), ("SHBG", "p.Arg389Ter"): (0, 0.55, "center")}
SHORT = {"p.Arg389Ter": "R389*", "p.Val320GlyfsTer8": "V320Gfs*8", "p.Trp203LeufsTer4": "W203Lfs*4"}


def variant_panel(ax, trait, sign, ylab, letter, ylim):
    style_axes(ax)
    v = var[(var.trait == trait) & var.ac3].copy()
    ax.axhline(0, color=INK, lw=0.5, zorder=1)
    for yy in (-1.96, 1.96):
        ax.axhline(yy, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
    same = np.sign(v.z) == sign
    sz = 3 + 2 * np.sqrt(v.AC)
    col = C_HI if sign > 0 else C_LIVER
    ax.scatter(v.residue[same], v.z[same], s=sz[same], color=col, alpha=0.85, edgecolor="none", zorder=3)
    ax.scatter(v.residue[~same], v.z[~same], s=sz[~same], color=PAL["mid"], alpha=0.9, edgecolor="none", zorder=2)
    fg = v[v.variant_id.isin(FINNGEN_ALLELES)]
    ax.scatter(fg.residue, fg.z, s=3 + 2 * np.sqrt(fg.AC) + 12, facecolor="none", edgecolor=INK, lw=0.5, zorder=4)
    for r in v[v.protein_change.isin(SHORT)].itertuples():
        if abs(r.z) > 1.5:
            dx, dy, ha = LABEL_POS.get((trait, r.protein_change), (16, 0, "left"))
            ax.text(r.residue + dx, r.z + dy, SHORT[r.protein_change], ha=ha, va="center", fontsize=6)
    ax.set_xlim(0, 470)
    ax.set_xticks([0, 150, 300, 458])
    ax.set_ylim(*ylim)
    ax.set_xlabel("ATG4C residue")
    ax.set_ylabel(ylab)
    panel_letter(fig, ax, letter, dx_mm=-10)


axC = mm_axes(fig, 12, 10, 44, 40)
variant_panel(axC, "AST", -1, "Variant z, AST", "C", (-5, 3))
axD = mm_axes(fig, 70, 10, 44, 40)
variant_panel(axD, "SHBG", 1, "Variant z, SHBG", "D", (-3, 7))
for ac in (10, 100, 1000):
    axD.scatter([], [], s=3 + 2 * np.sqrt(ac), color=PAL["mid"], edgecolor="none", label=f"{ac}")
axD.legend(title="Allele count", title_fontsize=6, loc="upper left", ncol=3, columnspacing=1.0,
           bbox_to_anchor=(0.0, 1.06), handletextpad=0.1)

# ------------------------------------------------------------------ E: pooled z without the top or the FinnGen alleles
axE = mm_axes(fig, 128, 10, 40, 40)
style_axes(axE)
SETS = [("all_ac3", "All variants", PAL["blue_dark"]), ("leave_top_out", "Without top variant", PAL["blue"]),
        ("without_finngen_alleles", "Without FinnGen alleles", PAL["blue_light"])]
TR = [("SHBG", "SHBG"), ("ALP", "ALP"), ("AST", "AST")]
for i, (k, _) in enumerate(TR):
    for j, (s, _, col) in enumerate(SETS):
        axE.barh(i * 1.0 + (1 - j) * 0.26, V[k][s]["z"], height=0.24, color=col, edgecolor="none", zorder=2)
axE.axvline(0, color=INK, lw=0.5, zorder=3)
for x in (-1.96, 1.96):
    axE.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axE.set_yticks(range(len(TR)))
axE.set_yticklabels([t[1] for t in TR])
axE.tick_params(axis="y", length=0)
axE.spines["left"].set_visible(False)
axE.set_ylim(-0.55, len(TR) + 0.55)
axE.set_xlim(-7, 7)
axE.set_xticks([-6, -3, 0, 3, 6])
axE.set_xlabel("Pooled variant z")
axE.legend(handles=[Patch(color=c, label=l) for _, l, c in SETS], loc="upper left", bbox_to_anchor=(-0.02, 1.04),
           fontsize=6, ncol=1, frameon=True, facecolor="white", edgecolor="none", framealpha=1)
panel_letter(fig, axE, "E", dx_mm=-20)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("fig1 written")
