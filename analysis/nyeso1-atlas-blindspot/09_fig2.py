"""Figure 2: the blind spot follows sequence identity, not expression: genes with identical copies lose almost every
molecule, distinguishable paralogs and single-copy genes keep theirs.
Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, HERE, PAIRS, RES, SINGLE, SITE  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

num = json.load(open(HERE / "numbers.json"))
C_ID, C_DI, C_SC = PAL["magenta"], PAL["blue"], PAL["violet_mid"]
fig = new_figure(height_mm=58)


def fixed(ax, axis, ticks, labels):
    a = ax.xaxis if axis == "x" else ax.yaxis
    a.set_major_locator(FixedLocator(ticks))
    a.set_minor_locator(NullLocator())
    (ax.set_xticklabels if axis == "x" else ax.set_yticklabels)(labels)


IDENT = ["NY-ESO-1", "MAGEA2/2B", "SSX2/2B", "XAGE1A/B"]
DIST = ["CTAG2", "MAGEA3", "MAGEA6", "MAGEA4"]


def flabel(f):
    return f if f == "NY-ESO-1" else gene(f)


# ------------------------------------------------------------------ A: share of molecules with a unique alignment
al = num["alignments"]
axA = mm_axes(fig, 20, 11, 30, 40)
style_axes(axA)
order = IDENT + DIST
for i, f in enumerate(order):
    v = al[f]["pct_molecules_unique"]
    col = C_ID if f in IDENT else C_DI
    axA.plot([0, v], [i, i], color=col, lw=0.8)
    axA.scatter(v, i, s=14, color=col, lw=0, zorder=3)
axA.set_yticks(range(len(order)))
axA.set_yticklabels([flabel(f) for f in order])
axA.invert_yaxis()
axA.set_xlim(0, 105)
axA.set_xticks([0, 50, 100])
axA.set_xlabel("Molecules with a unique\nalignment (%)")
panel_letter(fig, axA, "A", dx_mm=-18, dy_mm=1.5)

# ------------------------------------------------------------------ B: authors' matrix against all reads
mv = num["matrix_vs_alignments"]
mx = num["matrix"]
matrix_val = {"NY-ESO-1": mx["CTAG1A_plus_CTAG1B"], "CTAG2": mx["CTAG2"], "MAGEA4": mx["MAGEA4"], "MAGEA3": mx["MAGEA3"],
              "MAGEA6": mx["MAGEA6"], "MAGEA2/2B": mx["MAGEA2B"], "SSX2/2B": mx["SSX2_plus_SSX2B"],
              "XAGE1A/B": mx["XAGE1A_plus_XAGE1B"]}
axB = mm_axes(fig, 66, 11, 36, 40)
style_axes(axB)
axB.plot([1, 3e4], [1, 3e4], color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
for f in order:
    col = C_ID if f in IDENT else C_DI
    axB.scatter(matrix_val[f], mv[f]["molecules_any"], s=14, color=col, lw=0, zorder=3)
OFF = {"NY-ESO-1": (1.35, 1.0, "left"), "MAGEA2/2B": (1.35, 0.8, "left"), "SSX2/2B": (1.35, 1.0, "left"),
       "XAGE1A/B": (1.35, 1.0, "left"), "CTAG2": (0.8, 1.3, "right"), "MAGEA3": (1.3, 1.0, "left"),
       "MAGEA6": (0.75, 0.9, "right"), "MAGEA4": (0.75, 1.0, "right")}
for f in order:
    dx, dy, ha = OFF[f]
    axB.text(matrix_val[f] * dx, mv[f]["molecules_any"] * dy, flabel(f), ha=ha, va="center", fontsize=5.5)
axB.set_xscale("log")
axB.set_yscale("log")
axB.set_xlim(1, 3e4)
axB.set_ylim(300, 3e4)
fixed(axB, "x", [1, 10, 100, 1000, 10000], ["1", "10", "100", "1,000", "10,000"])
fixed(axB, "y", [1000, 10000], ["1,000", "10,000"])
axB.set_xlabel("Molecules in the authors' matrix")
axB.set_ylabel("Molecules in alignments, all reads")
panel_letter(fig, axB, "B", dx_mm=-15, dy_mm=1.5)

# ------------------------------------------------------------------ C: HPA germ-cell maximum against 3' mismatches
FLOOR = 0.05
gmax = num["paralogs"]["germ_max_nCPM"]
mism = num["paralogs"]["mismatches"]
axC = mm_axes(fig, 116, 11, 26, 40)
style_axes(axC)
cats = sorted(set(mism.values()))
xpos = {m: i for i, m in enumerate(cats)}
for a, b in PAIRS:
    m = mism[f"{a}/{b}"]
    col = C_ID if m <= 1 else C_DI
    va, vb = max(gmax[a], FLOOR), max(gmax[b], FLOOR)
    x = xpos[m]
    axC.plot([x, x], [va, vb], color=col, lw=0.5, alpha=0.7)
    axC.scatter([x, x], [va, vb], s=9, color=col, lw=0, zorder=3)
hpa_genes = pd.read_csv(RES / "hpa_genes.tsv", sep="\t").set_index("gene")
xs = len(cats) + 0.4
rng = np.random.default_rng(0)
sc = [float(hpa_genes.loc[g, "germ_cluster_max_nCPM"]) for g in SINGLE]
axC.scatter(xs + rng.uniform(-0.25, 0.25, len(sc)), sc, s=9, color=C_SC, lw=0, zorder=3)
axC.set_yscale("log")
axC.set_ylim(0.03, 5000)
fixed(axC, "y", [FLOOR, 1, 10, 100, 1000], ["0", "1", "10", "100", "1,000"])
axC.set_xticks(list(range(len(cats))) + [xs])
axC.set_xticklabels([str(c) for c in cats] + ["single\ncopy"], fontsize=6)
axC.set_xlim(-0.6, xs + 0.6)
axC.set_xlabel("Mismatches in 3' 1,000 nt")
axC.set_ylabel("HPA germ-cell maximum (nCPM)")
panel_letter(fig, axC, "C", dx_mm=-14, dy_mm=1.5)

# ------------------------------------------------------------------ D: bulk against single cell (HPA), all genes
axD = mm_axes(fig, 153, 11, 18, 40)
style_axes(axD)
ident_genes = {g for a, b in PAIRS if mism[f"{a}/{b}"] <= 1 for g in (a, b)}
dist_genes = {g for a, b in PAIRS if mism[f"{a}/{b}"] >= 2 for g in (a, b)}
groups = [("identical", sorted(ident_genes), C_ID), ("distinct", sorted(dist_genes), C_DI), ("single", SINGLE, C_SC)]
for k, (lab, gs, col) in enumerate(groups):
    v = [float(hpa_genes.loc[g, "hpa_bulk_testis_TPM"]) for g in gs]
    axD.scatter(k + rng.uniform(-0.22, 0.22, len(v)), v, s=9, color=col, lw=0, zorder=3)
axD.set_yscale("log")
axD.set_ylim(0.05, 500)
fixed(axD, "y", [0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
axD.set_xticks([0, 1, 2])
axD.set_xticklabels(["≤ 1", "≥ 2", "single\ncopy"], fontsize=6)
axD.set_xlim(-0.6, 2.6)
axD.set_ylabel("HPA bulk testis (TPM)")
axD.set_xlabel("Mismatches")
panel_letter(fig, axD, "D", dx_mm=-12, dy_mm=1.5)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
