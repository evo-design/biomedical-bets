#!/usr/bin/env python3
"""Figure 1 for trim10-reticulocyte-direction: TRIM10 reticulocyte associations published as effects of higher
expression come from carriers of damaging variants, who have larger and fewer reticulocytes.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, gene, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "trim10-reticulocyte-direction" / "fig1.png"

T2 = pd.read_csv(RES / "table2_match.tsv", sep="\t")
B = pd.read_csv(RES / "burden_traits.tsv", sep="\t")
V = pd.read_csv(RES / "variants.tsv", sep="\t")
P = pd.read_csv(RES / "variant_pools.tsv", sep="\t")
I = pd.read_csv(RES / "impc_hematology.tsv", sep="\t")

MODEL_COL = {"ptv": PAL["magenta"], "ptv5pcnt": PAL["mauve"], "ptvraredmg": PAL["violet"], "flexdmg": PAL["blue"],
             "flexnonsynmtr": PAL["dusty"]}
CSQ_COL = {"stop_gained": PAL["magenta"], "frameshift_variant": PAL["violet"], "splice_donor_variant": PAL["blue"],
           "splice_acceptor_variant": PAL["blue"]}

fig = new_figure(height_mm=122)

# ------------------------------------------------------------------ A: the two readings of the same rows
axA = mm_axes(fig, 12, 72, 40, 38)
style_axes(axA)
x = np.array([0.0, 1.0])
axA.plot([0.5, 1.0], [0.5, 0.15], color=PAL["mid"], lw=1.2, ls=(0, (3, 2)))
axA.plot([0.0, 0.5], [0.2, 0.5], color=PAL["magenta"], lw=1.4)
axA.plot(0.5, 0.5, "o", ms=3.5, mfc="white", mec=INK, mew=0.6, zorder=4)
axA.plot(0.0, 0.2, "o", ms=3.8, mfc=PAL["magenta"], mec="white", mew=0.3, zorder=4)
axA.plot(1.0, 0.15, "o", ms=3.5, mfc="white", mec=PAL["mid"], mew=0.8, zorder=4)
axA.text(0.0, 0.13, "carriers of\ntruncating\nvariants", ha="left", va="top", fontsize=5.5)
axA.text(0.5, 0.57, "non-carriers", ha="center", va="bottom", fontsize=5.5)
axA.text(1.0, 0.22, "as read in\nthe table", ha="right", va="bottom", fontsize=5.5)
axA.set_xlim(-0.12, 1.12)
axA.set_ylim(0, 0.8)
axA.set_xticks([0, 0.5, 1.0])
axA.set_xticklabels(["less", "usual", "more"])
axA.set_yticks([])
axA.set_xlabel(f"{gene('TRIM10')} dosage")
axA.set_ylabel("Reticulocyte count")
panel_letter(fig, axA, "A", dx_mm=-10, dy_mm=2.0)

# ------------------------------------------------------------------ B: the 17 table rows, re-derived from the portal
NAME = {"30300": "High light scatter reticulocyte count", "30290": "High light scatter reticulocyte %",
        "30280": "Immature reticulocyte fraction", "30250": "Reticulocyte count", "30240": "Reticulocyte %",
        "30260": "Mean reticulocyte volume"}


def short(ph):
    code = ph.split("#")[0]
    if code in NAME:
        return NAME[code]
    return f"Plasma {ph.split('#')[2]} protein"


T2["label"] = T2.phenotype_az.map(short)
order = ["Mean reticulocyte volume", "Reticulocyte count", "Reticulocyte %", "Immature reticulocyte fraction",
         "High light scatter reticulocyte count", "High light scatter reticulocyte %"]
order += sorted(set(T2.label) - set(order))
axB = mm_axes(fig, 118, 72, 50, 38)
style_axes(axB)
ny = len(order)
for i, lab in enumerate(order):
    y = ny - 1 - i
    if i % 2 == 0:
        axB.axhspan(y - 0.5, y + 0.5, color=PAL["faint"], lw=0, zorder=0)
    s = T2[T2.label == lab].sort_values("model")
    k = len(s)
    for j, r in enumerate(s.itertuples()):
        dy = (j - (k - 1) / 2) * 0.2
        axB.plot(r.beta_az, y + dy, "o", ms=2.6 + 0.35 * np.log2(r.carriers_az / 50 + 1), mfc=MODEL_COL[r.model],
                 mec="white", mew=0.3, zorder=3)
axB.axvline(0, color=INK, lw=0.5)
axB.set_yticks(range(ny))
axB.set_yticklabels(order[::-1])
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_ylim(-0.6, ny - 0.4)
axB.set_xlim(-0.4, 1.0)
axB.set_xticks([-0.4, 0, 0.4, 0.8])
axB.set_xticklabels(["\u22120.4", "0", "0.4", "0.8"])
axB.set_xlabel("Effect size in carriers (portal and table)")
hB = [Line2D([], [], marker="o", ls="", mfc=MODEL_COL[m], mec="white", ms=3.2, label=m)
      for m in ["ptv", "ptv5pcnt", "ptvraredmg", "flexdmg", "flexnonsynmtr"]]
axB.legend(handles=hB, loc="lower left", bbox_to_anchor=(-1.02, 1.0), ncol=5, columnspacing=0.7, handletextpad=0.1)
panel_letter(fig, axB, "B", dx_mm=-62, dy_mm=6.0)

# ------------------------------------------------------------------ C: Genebass burden z
ROWS = [("mrv", "Mean reticulocyte volume"), ("retic_count", "Reticulocyte count"), ("retic_pct", "Reticulocyte %"),
        ("irf", "Immature reticulocyte fraction"), ("mcv", "Mean corpuscular volume"),
        ("mch", "Mean corpuscular hemoglobin"), ("rbc", "Red cell count"), ("hb", "Hemoglobin")]
axC = mm_axes(fig, 37, 12, 22, 44)
style_axes(axC)
ny = len(ROWS)
for i, (t, lab) in enumerate(ROWS):
    y = ny - 1 - i
    if i % 2 == 0:
        axC.axhspan(y - 0.5, y + 0.5, color=PAL["faint"], lw=0, zorder=0)
    z = B[B.trait == t].z.iloc[0]
    axC.plot([0, z], [y, y], color=PAL["magenta_light"], lw=1.6, solid_capstyle="butt", zorder=2)
    axC.plot(z, y, "o", ms=3.0, mfc=PAL["magenta"], mec="white", mew=0.3, zorder=3)
axC.axvline(0, color=INK, lw=0.5)
for v in (-1.96, 1.96):
    axC.axvline(v, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
axC.set_yticks(range(ny))
axC.set_yticklabels([lab for _, lab in ROWS][::-1])
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_ylim(-0.6, ny - 0.4)
axC.set_xlim(-5, 7)
axC.set_xticks([-4, 0, 4])
axC.set_xticklabels(["\u22124", "0", "4"])
axC.set_xlabel("Gene-burden z score")
panel_letter(fig, axC, "C", dx_mm=-34, dy_mm=2.0)

# ------------------------------------------------------------------ D: per-variant MRV effects along the protein
axD = mm_axes(fig, 72, 12, 42, 44)
style_axes(axD)
v = V[(V.trait == "mrv") & (V.AC_int >= 3)].sort_values("protein_pos")
for r in v.itertuples():
    lo, hi = r.BETA - 1.96 * r.SE, r.BETA + 1.96 * r.SE
    axD.plot([r.protein_pos, r.protein_pos], [max(lo, -2.0), min(hi, 3.0)], color=PAL["mid"], lw=0.6, zorder=2)
    axD.plot(r.protein_pos, r.BETA, "o", ms=1.8 + 0.8 * np.sqrt(r.AC_int), mfc=CSQ_COL[r.consequence], mec="white",
             mew=0.3, alpha=0.95, zorder=3)
axD.axhline(0, color=INK, lw=0.5)
axD.set_xlim(0, 490)
axD.set_ylim(-2.0, 3.0)
axD.set_xticks([0, 100, 200, 300, 400])
axD.set_xlabel("Position in TRIM10 protein (amino acid)")
axD.set_ylabel("Mean reticulocyte volume\neffect per allele (SD)")
hD = [Line2D([], [], marker="o", ls="", mfc=CSQ_COL[c], mec="white", ms=3.0, label=lab)
      for c, lab in (("stop_gained", "stop gained"), ("frameshift_variant", "frameshift"),
                     ("splice_donor_variant", "splice site"))]
axD.legend(handles=hD, loc="upper left", ncol=3, columnspacing=0.6, handletextpad=0.1, bbox_to_anchor=(0.0, 1.08))
panel_letter(fig, axD, "D", dx_mm=-12, dy_mm=2.0)
axD2 = mm_axes(fig, 116, 12, 9, 44)
style_axes(axD2)
axD2.spines["left"].set_visible(False)
axD2.set_yticks([])
pr = P[(P.trait == "mrv")].set_index("subset")
for xx, k in ((0, "ac3plus"), (1, "ac3plus_minus_top")):
    b, se = pr.loc[k, "beta"], pr.loc[k, "se"]
    axD2.plot([xx, xx], [b - 1.96 * se, b + 1.96 * se], color=PAL["magenta"], lw=0.9)
    axD2.plot(xx, b, "D", ms=3.2, mfc=PAL["magenta"] if k == "ac3plus" else "white", mec=PAL["magenta"], mew=0.8)
axD2.axhline(0, color=INK, lw=0.5)
axD2.set_ylim(-2.0, 3.0)
axD2.set_xlim(-0.6, 1.6)
axD2.set_xticks([0, 1])
axD2.set_xticklabels(["pooled", "minus\ntop"], fontsize=5.5, rotation=90)

# ------------------------------------------------------------------ E: Trim10 knockout mice
IR = [("Mean corpuscular hemoglobin", "MCH"), ("Mean cell volume", "MCV"), ("Red blood cell count", "RBC"),
      ("Hematocrit", "Hct")]
axE = mm_axes(fig, 142, 12, 26, 44)
style_axes(axE)
for i, (p, lab) in enumerate(IR):
    z = I[I.parameter == p].z.iloc[0]
    axE.bar(i, z, width=0.6, color=PAL["sage"] if abs(z) >= 1.96 else PAL["sage_light"], lw=0)
axE.axhline(0, color=INK, lw=0.5)
for v in (-1.96, 1.96):
    axE.axhline(v, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
axE.set_xticks(range(len(IR)))
axE.set_xticklabels([lab for _, lab in IR])
axE.set_xlim(-0.6, len(IR) - 0.4)
axE.set_ylim(-3, 7)
axE.set_yticks([-2, 0, 2, 4, 6])
axE.set_yticklabels(["\u22122", "0", "2", "4", "6"])
axE.set_ylabel(f"{gene('Trim10')} knockout mice, z score")
panel_letter(fig, axE, "E", dx_mm=-11, dy_mm=2.0)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, "and", SITE)
