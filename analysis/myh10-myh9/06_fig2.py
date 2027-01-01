#!/usr/bin/env python3
"""Figure 2: the link holds in organoids and in other studies' knockout screens, at the protein level, and not in
RNAi knockdown screens.

Reads results/ (steps 02 and 03) and numbers.json only. Writes figures/fig2.{pdf,png} and copies the PNG to
site/assets/figures/myh10-myh9/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "myh10-myh9"
N = json.load(open(HERE / "numbers.json"))
GREY, HI = PAL["mid"], PAL["magenta"]

org = pd.read_csv(RES / "organoids.tsv", sep="\t", index_col=0)
ogw = pd.read_csv(RES / "organoid_genomewide.tsv", sep="\t")
orcs = pd.read_csv(RES / "orcs_myh9_lines.tsv", sep="\t")
gp = pd.read_csv(RES / "genomewide_protein.tsv", sep="\t")

fig = new_figure(height_mm=118)

# ---------------------------------------------------------------- (A) organoids
ax = mm_axes(fig, 12, 72, 44, 40)
style_axes(ax)
tcol = {"Esophagus": PAL["blue"], "Large Intestine": PAL["magenta"], "Ovary": PAL["sage"]}
tlab = {"Esophagus": "esophagus", "Large Intestine": "large intestine", "Ovary": "ovary"}
other = ~org.tissue.isin(list(tcol))
for t, col in tcol.items():
    d = org[org.tissue == t]
    ax.scatter(d.MYH10_rna, d.MYH9_fc, s=5, color=col, lw=0, alpha=0.85, label=tlab[t], zorder=2)
ax.scatter(org.loc[other, "MYH10_rna"], org.loc[other, "MYH9_fc"], s=5, color=PAL["ink2"], lw=0, alpha=0.85,
           label="other", zorder=2)
ax.set_xlabel(f"{gene('MYH10')} RNA, log2(TPM + 1)")
ax.set_ylabel(f"{gene('MYH9')} fold change (log2)")
ax.set_xlim(-0.2, max(7.0, org.MYH10_rna.max() + 0.3))
ax.legend(loc="lower right", markerscale=1.6, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- (B) organoid genome-wide
ax = mm_axes(fig, 70, 72, 40, 40)
style_axes(ax)
bins = np.arange(-0.35, 0.3501, 0.0125)
ax.hist(ogw.loc[ogw.gene != "MYH9", "rho"], bins=bins, color=GREY, lw=0)
ax.set_yscale("log")
ax.set_ylim(0.7, 5000)
r9 = N["org_gw_MYH9_rho"]
ax.plot([r9, r9], [0.7, 400], color=HI, lw=0.8, zorder=3)
ax.scatter([r9], [400], s=10, color=HI, lw=0, zorder=3)
ax.annotate(gene("MYH9"), xy=(r9, 520), xytext=(r9 + 0.01, 2000), ha="center", va="bottom", fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK))
ax.set_xlabel(f"Spearman rho with {gene('MYH10')} RNA")
ax.set_ylabel("Genes")
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- (C) BioGRID ORCS screens
ax = mm_axes(fig, 124, 72, 43, 40)
style_axes(ax)
for heme, col, lab in ((False, PAL["blue"], "solid tumor"), (True, PAL["violet_mid"], "blood cancer")):
    d = orcs[orcs.heme == heme]
    ax.scatter(d.MYH10_rna, 100 * d.pct, s=6, color=col, lw=0, alpha=0.9, label=lab, zorder=2)
ax.set_xlabel(f"{gene('MYH10')} RNA, log2(TPM + 1)")
ax.set_ylabel(f"{gene('MYH9')} essentiality percentile")
ax.legend(loc="lower left", markerscale=1.5, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- (D) protein slopes, controls and RNAi
ax = mm_axes(fig, 48, 12, 62, 46)
style_axes(ax)
F = N["protein_fits"]
rows = [("Primary model", F["primary"], PAL["magenta"]),
        ("+ common-essential mean", F["plus_common_essential_mean"], PAL["magenta"]),
        ("+ cell-state markers", F["plus_cell_state"], PAL["magenta"]),
        ("Primary-disease indicators", F["disease_fixed_effects"], PAL["magenta"]),
        ("Growth rate for proliferation", F["growth_rate"], PAL["magenta"]),
        ("Without KY-library screens", F["no_KY"], PAL["magenta"]),
        ("Lowest protein tenth removed", F["drop_low_decile"], PAL["magenta"]),
        ("17p-lost lines", F["arm_lost_lines"], PAL["mauve"]),
        ("CRISPR, lines with RNAi data", N["crispr_protein_same_lines"], PAL["magenta"]),
        ("RNAi, the same lines", N["rnai_protein_same_lines"], PAL["blue"]),
        ("RNAi, all lines", N["rnai_protein"], PAL["blue"])]
for i, (lab, v, col) in enumerate(rows):
    ax.plot([v["lo"], v["hi"]], [i, i], color=col, lw=0.9)
    ax.scatter([v["coef"]], [i], s=10, color=col, lw=0, zorder=3)
ax.plot([N["lolo_min"], N["lolo_max"]], [len(rows), len(rows)], color=PAL["magenta"], lw=2.2, solid_capstyle="butt")
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(rows) + 1))
ax.set_yticklabels([r[0] for r in rows] + ["Leave one lineage out (range)"])
ax.set_ylim(len(rows) + 0.6, -0.6)
ax.set_xlim(-0.6, 0.25)
ax.set_xlabel(f"Slope of {gene('MYH9')} dependence on MYH10 protein (SD/SD)")
panel_letter(fig, ax, "D", dx_mm=-46)

# ---------------------------------------------------------------- (E) top genes for MYH10 protein
ax = mm_axes(fig, 136, 12, 31, 46)
style_axes(ax)
top = gp.head(10)
ax.barh(range(len(top)), top.t, color=[HI if g == "MYH9" else GREY for g in top.gene], height=0.7)
ax.set_yticks(range(len(top)))
ax.set_yticklabels([gene(g) for g in top.gene])
ax.set_ylim(len(top) - 0.4, -0.6)
ax.set_xlabel("t, MYH10 protein")
panel_letter(fig, ax, "E", dx_mm=-16)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", SITE / "fig2.png")
print("wrote figures/fig2 and the site copy")
