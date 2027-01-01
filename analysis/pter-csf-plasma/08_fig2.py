"""Figure 2: the opposite effects belong to the common background of rs12572781-A, and colocalisation does not resolve
whether CSF and plasma share one causal variant. Reads results/ and numbers.json only."""
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
Z = 1.959964
CB, CC, CD = PAL["magenta"], PAL["sage"], PAL["blue"]     # common background, rarer background, rs1055338

eff = {(r["study"], r["marker"]): r for r in csv.DictReader(open(RES / "marker_effects.tsv"), delimiter="\t")}
hc = N["haplotypes"]

fig = new_figure(height_mm=104)

# ---------------- A: haplotypes of rs12572781-A in 1000 Genomes Europeans ----------------
axA = mm_axes(fig, 4, 58, 52, 40)
axA.set_xlim(0, 52)
axA.set_ylim(0, 40)
axA.axis("off")
xs = {"B": 8, "A": 21, "C": 34}      # rs10795395 (16,440,482), rs12572781 (16,441,082), rs28876746 (16,452,668)
labels = {"B": "rs10795395-G", "A": "rs12572781-A", "C": "rs28876746-A"}
for k, x in xs.items():
    axA.text(x, 37.5, labels[k], ha="center", va="bottom", fontsize=5.5, rotation=0)
haps = [("common", {"B", "A"}, hc["A with B (common background)"], CB),
        ("rarer", {"A", "C"}, hc["A with C (rarer background)"], CC),
        ("", {"A"}, hc["A alone"], PAL["ink2"]),
        ("", set(), hc["none of A, B, C"], PAL["mid"])]
for j, (name, carried, n, col) in enumerate(haps):
    y = 30 - j * 8
    axA.plot([3, 39], [y, y], color=col if carried else PAL["mid"], lw=1.6 if carried else 0.8, solid_capstyle="butt")
    for k, x in xs.items():
        if k in carried:
            axA.plot([x], [y], marker="o", ms=4.2, color=col, mec=INK, mew=0.4)
        else:
            axA.plot([x], [y], marker="o", ms=3.2, color="white", mec=PAL["ink2"], mew=0.5)
    axA.text(41, y, f"{n}", ha="left", va="center", fontsize=6)
axA.text(41, 35, "chromosomes", ha="left", va="bottom", fontsize=5.5)
axA.text(27, 1.0, f"{hc['haplotypes']:,} European chromosomes, 1000 Genomes", ha="center", va="bottom", fontsize=5.5)
panel_letter(fig, axA, "A", dx_mm=-3, dy_mm=-2)

# ---------------- B: marginal effects of the two backgrounds ----------------
rowsB = [("CSF", "CSF_NABA"), ("Brain", "cortex_NABA"), ("CLSA plasma", "CLSA_NABA"), ("GCKD plasma", "GCKDp_NABA"),
         ("GCKD urine", "GCKDu_NABA"), ("Knight plasma", "Knight_NABA")]
axB = mm_axes(fig, 79, 60, 40, 36)
style_axes(axB)
for i, (lab, st) in enumerate(rowsB):
    y = len(rowsB) - 1 - i
    for m, col, dy in (("Bp", CB, 0.17), ("C", CC, -0.17)):
        r = eff[(st, m)]
        b, s = float(r["beta"]), float(r["se"])
        axB.plot([b - Z * s, b + Z * s], [y + dy, y + dy], color=col, lw=0.8)
        axB.plot([b], [y + dy], marker="o", ms=3, color=col)
axB.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
axB.set_yticks(range(len(rowsB)))
axB.set_yticklabels([r[0] for r in rowsB][::-1])
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_ylim(-0.6, len(rowsB) - 0.4)
axB.set_xlim(-0.25, 0.33)
axB.set_xticks([-0.2, -0.1, 0, 0.1, 0.2, 0.3])
axB.set_xticklabels(["−0.2", "", "0", "", "0.2", ""])
axB.set_xlabel("Effect on N-acetyl-β-alanine")
axB.plot([0.19], [5.3], marker="o", ms=3, color=CB)
axB.text(0.215, 5.3, "common", va="center", fontsize=5.5)
axB.plot([0.19], [4.75], marker="o", ms=3, color=CC)
axB.text(0.215, 4.75, "rarer", va="center", fontsize=5.5)
panel_letter(fig, axB, "B", dx_mm=-20)

# ---------------- C: joint z-scores, CSF and CLSA ----------------
axC = mm_axes(fig, 132, 60, 37, 36)
style_axes(axC)
J = N["joint"]
for g, st in enumerate(("CSF_NABA", "CLSA_NABA")):
    for k, (m, col) in enumerate((("Bp", CB), ("C", CC), ("D", CD))):
        axC.bar(g * 4 + k, J[f"{st}|{m}"]["z"], width=0.8, color=col, lw=0)
axC.axhline(0, color=INK, lw=0.5)
axC.set_xticks([1, 5])
axC.set_xticklabels(["CSF", "CLSA plasma"])
axC.tick_params(axis="x", length=0)
axC.set_ylabel("Joint z-score")
axC.set_ylim(-16, 33)
axC.set_xlim(-0.8, 6.8)
for k, (lab, col) in enumerate((("common", CB), ("rarer", CC), ("rs1055338-C", CD))):
    axC.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle((3.6, 29.5 - 3.4 * k), 0.5, 2.2, color=col, lw=0))
    axC.text(4.3, 30.6 - 3.4 * k, lab, va="center", fontsize=5.5)
panel_letter(fig, axC, "C", dx_mm=-9)

# ---------------- D: colocalisation ----------------
co = N["coloc"]
rowsD = [("CSF and CLSA plasma", "primary"), ("CLSA and GCKD plasma", "control: two plasma cohorts"),
         ("CSF and brain", "control: CSF and brain"), ("CSF N-acetyl-β-alanine and\nplasma N-acetylalanine", "control: N-acetylalanine")]
axD = mm_axes(fig, 47, 12, 42, 33)
style_axes(axD)
for i, (lab, k) in enumerate(rowsD):
    y = len(rowsD) - 1 - i
    h4, h3 = co[k]["PP.H4"], co[k]["PP.H3"]
    axD.barh(y, h4, height=0.6, color=PAL["violet"], lw=0)
    axD.barh(y, h3, left=h4, height=0.6, color=PAL["peach"], lw=0)
    axD.barh(y, 1 - h4 - h3, left=h4 + h3, height=0.6, color=PAL["light"], lw=0)
axD.set_yticks(range(len(rowsD)))
axD.set_yticklabels([r[0] for r in rowsD][::-1], fontsize=6)
axD.tick_params(axis="y", length=0)
axD.spines["left"].set_visible(False)
axD.set_xlim(0, 1)
axD.set_ylim(-0.5, len(rowsD) - 0.1)
axD.set_xlabel("Posterior probability")
for x, lab, col in ((0.0, "one shared variant", PAL["violet"]), (0.5, "two distinct variants", PAL["peach"])):
    axD.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle((x, 3.62), 0.04, 0.22, color=col, lw=0, clip_on=False))
    axD.text(x + 0.06, 3.73, lab, va="center", fontsize=5.5)
panel_letter(fig, axD, "D", dx_mm=-43)

# ---------------- E: Dutch CSF features at rs12572781-A ----------------
rowsE = [("6.57_166.02 (N-acetyltaurine mass)", "Dutch_6.57_166.02", PAL["violet"]),
         ("2.92_130.05", "Dutch_2.92_130.05", PAL["violet_mid"]), ("3.00_130.05", "Dutch_3.00_130.05", PAL["violet_mid"]),
         ("3.04_132.06", "Dutch_3.04_132.06", PAL["violet_mid"]), ("annotated N-acetylalanine", "Dutch_NAAla", PAL["mid"])]
axE = mm_axes(fig, 135, 12, 34, 33)
style_axes(axE)
for i, (lab, st, col) in enumerate(rowsE):
    y = len(rowsE) - 1 - i
    r = eff[(st, "A")]
    b, s = float(r["beta"]), float(r["se"])
    axE.plot([b - Z * s, b + Z * s], [y, y], color=col, lw=0.8)
    axE.plot([b], [y], marker="o", ms=3, color=col)
axE.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
axE.set_yticks(range(len(rowsE)))
axE.set_yticklabels([r[0] for r in rowsE][::-1], fontsize=6)
axE.tick_params(axis="y", length=0)
axE.spines["left"].set_visible(False)
axE.set_ylim(-0.6, len(rowsE) - 0.4)
axE.set_xlim(-0.2, 0.65)
axE.set_xticks([-0.2, 0, 0.2, 0.4, 0.6])
axE.set_xticklabels(["−0.2", "0", "0.2", "0.4", "0.6"])
axE.set_xlabel("Effect in Dutch CSF")
panel_letter(fig, axE, "E", dx_mm=-41)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "pter-csf-plasma"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", site / "fig2.png")
print("fig2 written")
