#!/usr/bin/env python3
"""Figure 1 for rasgef1c-microglia: RASGEF1C in microglia against peripheral myeloid cells, unmatched (Human Protein
Atlas) and assay-matched (CELLxGENE Census pseudobulks), with control genes and inflamed peripheral cells.
Reads results/ only; writes figures/fig1.{pdf,png} and site/assets/figures/rasgef1c-microglia/fig1.png."""
import shutil
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "rasgef1c-microglia" / "fig1.png"
C_MG, C_PER, C_INF = PAL["magenta"], PAL["blue"], PAL["violet"]
PSEUDO = 0.5

hpa = pd.read_csv(RES / "hpa_myeloid_values.tsv", sep="\t")
hst = pd.read_csv(RES / "hpa_single_cell_type.tsv", sep="\t").set_index("gene")
pb = pd.read_csv(RES / "census_pseudobulk.tsv", sep="\t", keep_default_na=False)
rat = pd.read_csv(RES / "census_matched_ratios.tsv", sep="\t")
inf = pd.read_csv(RES / "census_inflamed.tsv", sep="\t", keep_default_na=False)

fig = new_figure(height_mm=122)
rng = np.random.default_rng(1)


def logy(ax, lo=0.35, hi=5000, axis="y"):
    """Log axis of value + PSEUDO, labelled in the original units (0 included)."""
    t = [v for v in [0, 1, 10, 100, 1000] if lo <= v + PSEUDO <= hi]
    if axis == "y":
        ax.set_yscale("log")
        ax.set_ylim(lo, hi)
        ax.set_yticks([v + PSEUDO for v in t])
        ax.set_yticklabels([f"{v:,}" for v in t])
        ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    else:
        ax.set_xscale("log")
        ax.set_xlim(lo, hi)
        ax.set_xticks([v + PSEUDO for v in t])
        ax.set_xticklabels([f"{v:,}" for v in t])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())


# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 66, 52, 50)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
# brain microglia: ramified cell, many transcripts
cx, cy = 2.0, 7.2
axA.add_patch(Circle((cx, cy), 0.75, facecolor=PAL["magenta_light"], edgecolor="none"))
for ang in np.deg2rad([15, 70, 130, 200, 255, 320]):
    x0, y0 = cx + 0.7 * np.cos(ang), cy + 0.7 * np.sin(ang)
    axA.plot([x0, x0 + 0.95 * np.cos(ang)], [y0, y0 + 0.95 * np.sin(ang)], color=PAL["magenta_light"], lw=1.4,
             solid_capstyle="round")
for dx, dy in [(-0.3, 0.2), (0.25, 0.3), (0.0, -0.25), (0.3, -0.2), (-0.25, -0.15), (0.05, 0.05)]:
    axA.plot(cx + dx, cy + dy, marker="o", ms=1.6, color=C_MG, ls="none")
axA.text(cx, 4.9, "microglia", ha="center", va="top")
# blood monocyte and tissue macrophage: few or no transcripts, resting or inflamed
axA.add_patch(Circle((5.4, 7.2), 0.62, facecolor=PAL["blue_light"], edgecolor="none"))
axA.add_patch(Ellipse((8.4, 7.2), 1.8, 1.15, facecolor=PAL["blue_light"], edgecolor="none"))
axA.plot(8.65, 7.35, marker="o", ms=1.6, color=C_MG, ls="none")
axA.text(5.4, 6.15, "blood\nmonocyte", ha="center", va="top")
axA.text(8.4, 6.15, "tissue\nmacrophage", ha="center", va="top")
axA.plot([4.6, 9.4], [8.75, 8.75], color=PAL["mid"], lw=0.6)
axA.text(7.0, 8.95, "resting or inflamed", ha="center", va="bottom")
axA.plot(cx + 1.1, 2.85, marker="o", ms=1.6, color=C_MG, ls="none")
axA.text(cx + 1.4, 2.85, f"{gene('RASGEF1C')} RNA", ha="left", va="center")
axA.text(0.3, 1.75, "about tenfold more in microglia", ha="left", va="center")
axA.text(0.3, 0.85, "when assays match; lost in culture", ha="left", va="center")
panel_letter(fig, axA, "A", dx_mm=2)

# ------------------------------------------------------------------ B: HPA, unmatched
axB = mm_axes(fig, 66, 74, 40, 40)
style_axes(axB, grid=True)
lab = {"microglia": "microglia", "kupffer cells": "Kupffer cells", "macrophages": "macrophages",
       "hofbauer cells": "Hofbauer cells", "monocytes": "monocytes", "cdcs": "conventional DCs", "pdcs": "plasmacytoid DCs",
       "mast cells": "mast cells", "basophils": "basophils", "neutrophils": "neutrophils",
       "monocyte progenitors": "monocyte progenitors", "neutrophil progenitors": "neutrophil progenitors"}
h = hpa[hpa.gene == "RASGEF1C"].copy()
h = pd.concat([h[h.cell_type == "microglia"], h[h.cell_type != "microglia"].sort_values(["nCPM", "cell_type"],
                                                                                       ascending=[False, True])])
xx = np.arange(len(h))
axB.bar(xx, h.nCPM + PSEUDO - 0.35, bottom=0.35, width=0.7, color=[C_MG] + [C_PER] * (len(h) - 1), edgecolor="none", zorder=3)
logy(axB, 0.35, 3000)
axB.set_xticks(xx)
axB.set_xticklabels([lab[c] for c in h.cell_type], rotation=55, ha="right", rotation_mode="anchor", fontsize=5.5)
axB.set_ylabel(f"{gene('RASGEF1C')} (nCPM)")
panel_letter(fig, axB, "B", dx_mm=-10)

# ------------------------------------------------------------------ C, D: Census pseudobulks by group
gorder = ["microglia", "Kupffer cell", "alveolar or lung macrophage", "other macrophage", "Hofbauer cell", "monocyte",
          "dendritic or Langerhans cell", "neutrophil", "mast cell"]
gl = {"microglia": "microglia", "Kupffer cell": "Kupffer cells", "alveolar or lung macrophage": "lung macrophages",
      "other macrophage": "other macrophages", "Hofbauer cell": "Hofbauer cells", "monocyte": "monocytes",
      "dendritic or Langerhans cell": "dendritic cells", "neutrophil": "neutrophils", "mast cell": "mast cells"}
normal = pb[(pb.disease == "normal") & (pb.tissue_type == "tissue") & pb.side.isin(["microglia", "peripheral"])]
for letter, susp, x0 in [("C", "cell", 122), ("D", "nucleus", 150)]:
    ax = mm_axes(fig, x0, 74, 22, 40)
    style_axes(ax, grid=True)
    s = normal[normal.suspension_type == susp]
    k = 0
    ticks, tl = [], []
    for g in gorder:
        v = s.loc[s.group == g, "RASGEF1C"].to_numpy()
        if len(v) == 0:
            continue
        ax.scatter(k + rng.uniform(-0.25, 0.25, len(v)), v + PSEUDO, s=3, color=C_MG if g == "microglia" else C_PER,
                   edgecolor="none", alpha=0.8, zorder=3)
        ax.plot([k - 0.38, k + 0.38], [np.median(v) + PSEUDO] * 2, color=INK, lw=0.8, zorder=4)
        ticks.append(k)
        tl.append(gl[g])
        k += 1
    logy(ax, 0.35, 5000)
    ax.set_xticks(ticks)
    ax.set_xticklabels(tl, rotation=90, ha="center", fontsize=5.5)
    ax.set_xlim(-0.7, k - 0.3)
    ax.set_ylabel(f"{gene('RASGEF1C')} (CPM)" if letter == "C" else "")
    ax.set_title("single cells" if susp == "cell" else "single nuclei", fontsize=6, pad=2)
    panel_letter(fig, ax, letter, dx_mm=-9 if letter == "C" else -5)

# ------------------------------------------------------------------ E: microglia over worst peripheral group
axE = mm_axes(fig, 26, 12, 56, 38)
style_axes(axE)
genes = ["RASGEF1C", "P2RY12", "CX3CR1", "TREM2", "CD33"]
r = rat[rat.comparison == "all peripheral myeloid"].set_index(["suspension", "gene"])
yy = np.arange(len(genes))[::-1]
for j, g in enumerate(genes):
    y = yy[j]
    axE.scatter([hst.loc[g, "ratio"]], [y + 0.22], marker="D", s=9, facecolor="white", edgecolor=INK, lw=0.6, zorder=4)
    for susp, dy, mk in [("cell", 0.0, "o"), ("nucleus", -0.22, "s")]:
        q = r.loc[(susp, g)]
        c = C_MG if g == "RASGEF1C" else PAL["mid"]
        axE.plot([q.ci_low, q.ci_high], [y + dy] * 2, color=c, lw=0.8, zorder=3)
        axE.scatter([q.ratio], [y + dy], marker=mk, s=9, color=c, edgecolor="none", zorder=4)
axE.axvline(1, color=INK, lw=0.5)
axE.set_xscale("log")
axE.set_xlim(0.03, 300)
axE.set_xticks([0.1, 1, 10, 100])
axE.set_xticklabels(["0.1", "1", "10", "100"])
axE.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
axE.set_yticks(yy)
axE.set_yticklabels([gene(g) for g in genes])
axE.set_ylim(-0.6, len(genes) - 0.4)
axE.set_xlabel("microglia over highest peripheral group")
axE.scatter([], [], marker="D", s=9, facecolor="white", edgecolor=INK, lw=0.6, label="HPA, nuclei vs cells")
axE.scatter([], [], marker="o", s=9, color=PAL["ink2"], label="cells vs cells")
axE.scatter([], [], marker="s", s=9, color=PAL["ink2"], label="nuclei vs nuclei")
axE.legend(loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, axE, "E", dx_mm=-24)

# ------------------------------------------------------------------ F: inflamed peripheral monocytes and macrophages
axF = mm_axes(fig, 128, 12, 40, 40)
style_axes(axF, grid=False)
cellmm = pb[(pb.suspension_type == "cell") & (pb.tissue_type == "tissue") & (pb.side == "peripheral")
            & pb.group.isin(["Kupffer cell", "Hofbauer cell", "alveolar or lung macrophage", "other macrophage",
                             "monocyte"])]
ic = inf[(inf.suspension == "cell") & (inf.side == "peripheral") & (inf.disease != "normal")]
dis = ic.sort_values(["n_cells", "disease"], ascending=[False, True]).head(10).disease.tolist()
mg_med = inf[(inf.suspension == "cell") & (inf.side == "microglia") & (inf.disease == "normal")].RASGEF1C_median.iloc[0]
rows = ["normal"] + dis
yy = np.arange(len(rows))[::-1]
for y, d in zip(yy, rows):
    v = cellmm.loc[cellmm.disease == d, "RASGEF1C"].to_numpy()
    axF.scatter(v + PSEUDO, y + rng.uniform(-0.18, 0.18, len(v)), s=3, color=C_PER if d == "normal" else C_INF,
                edgecolor="none", alpha=0.8, zorder=3)
    axF.plot([np.median(v) + PSEUDO] * 2, [y - 0.32, y + 0.32], color=INK, lw=0.8, zorder=4)
axF.axvline(mg_med + PSEUDO, color=C_MG, lw=0.9, ls="--", zorder=2)
logy(axF, 0.35, 300, axis="x")
nice = {"normal": "healthy", "HIV infectious disease || visceral leishmaniasis": "HIV and leishmaniasis",
        "HIV infectious disease || leishmaniasis": "HIV and leishmaniasis (2)",
        "systemic lupus erythematosus": "lupus", "chronic obstructive pulmonary disease": "COPD"}
axF.set_yticks(yy)
axF.set_yticklabels([nice.get(d, d) for d in rows], fontsize=5.5)
axF.set_ylim(-0.6, len(rows) - 0.4)
axF.set_xlabel(f"{gene('RASGEF1C')} (CPM)")
panel_letter(fig, axF, "F", dx_mm=-34)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, SITE)
