#!/usr/bin/env python3
"""Figure 1 for littoral-cd8. Reads results/ tables and numbers.json only; writes analysis/littoral-cd8/figures/
fig1.{pdf,png} and copies fig1.png to site/assets/figures/littoral-cd8/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
NUM = json.loads((HERE / "numbers.json").read_text())
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "littoral-cd8" / "fig1.png"
RNG = np.random.default_rng(7)

C_LC, C_T, C_NK, C_AMB = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 4, 62, 50, 42)
axA.set_xlim(0, 50)
axA.set_ylim(0, 42)
axA.set_aspect("equal")
axA.axis("off")


def sinus(y0, cd8, label):
    """A venous sinus seen in section: a lumen between two rows of littoral cells."""
    for yy in (y0 + 7.0, y0):
        for i in range(4):
            x = 4 + i * 10.5
            axA.add_patch(Ellipse((x + 4.5, yy), 9.6, 2.3, facecolor=PAL["magenta_light"], edgecolor=INK, lw=0.5))
            if cd8:
                side = -1 if yy > y0 else 1   # receptors point into the lumen
                for dx in (2.5, 6.5):
                    xb, yb = x + dx, yy + side * 1.15
                    axA.plot([xb, xb], [yb, yb + side * 1.1], color=INK, lw=0.5)
                    axA.plot([xb - 0.45, xb + 0.45], [yb + side * 1.1, yb + side * 1.1], color=C_LC, lw=1.2,
                             solid_capstyle="butt")
    axA.text(1.5, y0 + 3.5, label, ha="right", va="center", fontsize=6, rotation=90)


sinus(25.5, True, "Human")
sinus(4.0, False, "Macaque")
# particles in the human lumen: one captured, one free; a T cell in each lumen
for (x, y) in [(15.0, 29.0), (33.0, 29.2)]:
    axA.add_patch(Circle((x, y), 1.5, facecolor=PAL["blue_light"], edgecolor=INK, lw=0.5))
    for ang in np.linspace(0, 2 * np.pi, 6, endpoint=False):
        axA.plot([x + 1.5 * np.cos(ang), x + 2.1 * np.cos(ang)], [y + 1.5 * np.sin(ang), y + 2.1 * np.sin(ang)],
                 color=INK, lw=0.4)
for y in (29.0, 7.5):
    axA.add_patch(Circle((44.5, y + 0.2), 1.6, facecolor=PAL["blue"], edgecolor=INK, lw=0.5))
axA.text(25, 40.6, "Littoral cells (CD8α without CD8β)", ha="center", va="center", fontsize=6)
axA.text(15.0, 21.4, "CD8α-targeted particle", ha="center", va="center", fontsize=6)
axA.text(25, 1.0, "Littoral cells without CD8", ha="center", va="center", fontsize=6)
axA.text(44.5, 21.4, "CD8 T cell", ha="center", va="center", fontsize=6)
axA.plot([15.0, 15.0], [22.2, 26.6], color=INK, lw=0.4)
axA.plot([44.5, 44.5], [22.2, 27.2], color=INK, lw=0.4)
panel_letter(fig, axA, "A", dx_mm=-3.0, dy_mm=-1.0)

# ------------------------------------------------------------------ B: in situ protein (MIBI-TOF)
mf = pd.read_csv(RES / "mibi_fovs.tsv", sep="\t")
mf = mf[mf["quantile"] == 0.95]
order = ["Spleen", "Lymph node", "Tonsil", "Thymus"]
axB = mm_axes(fig, 70, 70, 38, 32)
style_axes(axB)
for i, t in enumerate(order):
    d = mf[mf["tissue"] == t]
    jit = RNG.uniform(-0.18, 0.18, len(d))
    col = C_LC if t == "Spleen" else C_AMB
    axB.scatter(i + jit - 0.12, 100 * d["share_cd3neg"], s=7, facecolor="white", edgecolor=col, lw=0.6, zorder=3)
    axB.scatter(i + jit + 0.12, 100 * d["share_cd3neg_cd45low"], s=7, facecolor=col, edgecolor="none", zorder=3)
axB.set_xticks(range(4))
axB.set_xticklabels(["Spleen", "Lymph\nnode", "Tonsil", "Thymus"])
axB.set_xlim(-0.6, 3.6)
axB.set_ylim(-2, 72)
axB.set_ylabel("Share of CD8α signal (%)")
axB.scatter([], [], s=7, facecolor="white", edgecolor=INK, lw=0.6, label="CD3-negative cells")
axB.scatter([], [], s=7, facecolor=INK, edgecolor="none", label="CD3-negative, CD45-low")
axB.legend(loc="upper left", bbox_to_anchor=(0.0, 1.06), fontsize=6, handletextpad=0.1, ncol=1)
panel_letter(fig, axB, "B")

# ------------------------------------------------------------------ C: detection of CD8A and CD8B (Tabula Sapiens)
pc = pd.read_csv(RES / "ts_percell_donors.tsv", sep="\t")
groups = [("littoral", "Littoral", C_LC), ("CD8 T", "CD8 T", C_T), ("NK", "NK", C_NK), ("ambient", "Other\nimmune",
                                                                                         C_AMB)]
axC = mm_axes(fig, 128, 70, 40, 32)
style_axes(axC)
for i, (g, lab, col) in enumerate(groups):
    d = pc[(pc["group"] == g) & (pc["n_cells"] >= 20)]
    axC.scatter(np.full(len(d), i - 0.15) + RNG.uniform(-0.06, 0.06, len(d)), 100 * d["frac_CD8A"], s=7,
                facecolor=col, edgecolor="none", zorder=3)
    axC.scatter(np.full(len(d), i + 0.15) + RNG.uniform(-0.06, 0.06, len(d)), 100 * d["frac_CD8B"], s=7,
                facecolor="white", edgecolor=col, lw=0.6, zorder=3)
axC.set_xticks(range(len(groups)))
axC.set_xticklabels([g[1] for g in groups])
axC.set_xlim(-0.6, 3.6)
axC.set_ylim(-3, 100)
axC.set_ylabel("Cells with transcript (%)")
axC.scatter([], [], s=7, facecolor=INK, edgecolor="none", label=gene("CD8A"))
axC.scatter([], [], s=7, facecolor="white", edgecolor=INK, lw=0.6, label=gene("CD8B"))
axC.legend(loc="upper right", bbox_to_anchor=(1.05, 1.08), fontsize=6, handletextpad=0.1)
panel_letter(fig, axC, "C")

# ------------------------------------------------------------------ D: per-cell CD8α, littoral relative to CD8 T
lc = pc[(pc["group"] == "littoral") & (pc["n_cells"] >= 20)].set_index("donor")
t8 = pc[(pc["group"] == "CD8 T") & (pc["n_cells"] >= 20)].set_index("donor")
j = lc.join(t8, lsuffix="_lc", rsuffix="_t", how="inner")
rows = [("mRNA per 10k UMIs, TS", j["mean_cp10k_CD8A_lc"] / j["mean_cp10k_CD8A_t"]),
        ("mRNA per cell, TS", j["mean_umi_CD8A_lc"] / j["mean_umi_CD8A_t"]),
        ("mRNA per million, HPA", pd.Series([NUM["hpa_share"]["lc_over_cd8t_nCPM"]])),
        ("Protein per cell, MIBI",
         mf.loc[mf["tissue"] == "Spleen", "cd8_per_cell_ratio"].reset_index(drop=True))]
axD = mm_axes(fig, 33, 13, 27, 34)
style_axes(axD)
for i, (lab, v) in enumerate(rows):
    y = len(rows) - 1 - i
    axD.scatter(v, np.full(len(v), y) + RNG.uniform(-0.12, 0.12, len(v)), s=7, facecolor=C_LC, edgecolor="none",
                zorder=3)
axD.axvline(1, color=PAL["mid"], lw=0.5, zorder=1)
axD.set_xscale("log")
axD.set_xlim(0.25, 4)
axD.set_xticks([0.25, 0.5, 1, 2, 4])
axD.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
axD.minorticks_off()
axD.set_yticks(range(len(rows)))
axD.set_yticklabels([r[0] for r in rows][::-1], fontsize=6)
axD.set_ylim(-0.6, len(rows) - 0.4)
axD.set_xlabel("Littoral / CD8 T cell")
panel_letter(fig, axD, "D", dx_mm=-30.0)

# ------------------------------------------------------------------ E: GTEx partial correlation, HPA annotation
gsn = NUM["gtex_specificity"]
bars = [("50", gsn["top_littoral_frac"]), ("Top 100", gsn["top100_littoral_frac"]),
        ("Top 200", gsn["top200_littoral_frac"]), ("All", gsn["bg_littoral_frac"])]
axE = mm_axes(fig, 80, 13, 30, 34)
style_axes(axE)
x = np.arange(len(bars))
axE.bar(x, [100 * b[1] for b in bars], width=0.62, color=[C_LC, C_LC, C_LC, C_AMB], edgecolor="none", zorder=2)
axE.set_xticks(x)
axE.set_xticklabels(["50", "100", "200", "All"])
axE.set_ylim(0, 100)
axE.set_ylabel("Genes highest in littoral cells (%)")
axE.set_xlabel("Top-ranked genes")
panel_letter(fig, axE, "E", dx_mm=-10.0)

# ------------------------------------------------------------------ F: inventory
inv = pd.read_csv(RES / "inventory.tsv", sep="\t")
inv = inv[inv["role"] != "non-specific, not used"].reset_index(drop=True)
short = {"protein in situ, CD3-negative CD45-low (MIBI-TOF)": "Protein, CD45-low",
         "protein in situ, all CD3-negative (MIBI-TOF)": "Protein, CD3-negative",
         "mRNA bulk, excess over blood calibration (GTEx)": "Bulk, excess",
         "mRNA dissociated, read share (Tabula Sapiens)": "Single-cell, TS",
         "mRNA dissociated, read share (HPA)": "Single-cell, HPA"}
axF = mm_axes(fig, 139, 13, 30, 34)
style_axes(axF)
n = len(inv)
for i, r in enumerate(inv.itertuples()):
    y = n - 1 - i
    filled = r.kind == "protein"
    axF.scatter([r.lc_over_blood_cd8t], [y], s=12, facecolor=C_LC if filled else "white", edgecolor=C_LC, lw=0.7,
                zorder=3)
ratio = NUM["inventory"]["spleen_over_blood_t"]
body = NUM["inventory"]["body_over_blood_t"]
axF.axvline(1, color=PAL["mid"], lw=0.5, zorder=1)
axF.axvline(ratio, color=C_T, lw=0.6, ls=(0, (2, 1.5)), zorder=1)
axF.axvline(body, color=C_T, lw=0.6, ls=(0, (0.6, 1.2)), zorder=1)
axF.set_xscale("log")
axF.set_xlim(0.7, 130)
axF.set_xticks([1, 3, 10, 30, 100])
axF.set_xticklabels(["1", "3", "10", "30", "100"])
axF.minorticks_off()
axF.set_yticks(range(n))
axF.set_yticklabels([short[e] for e in inv["estimate"]][::-1], fontsize=6)
axF.set_ylim(-0.6, n + 0.6)
axF.set_xlabel("CD8α, littoral / blood CD8 T")
axF.text(ratio / 1.08, n - 0.35, "Spleen", ha="right", va="bottom", fontsize=6)
axF.text(body / 1.08, n - 0.35, "Body", ha="right", va="bottom", fontsize=6)
panel_letter(fig, axF, "F", dx_mm=-27.0)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, "and", SITE)
