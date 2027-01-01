#!/usr/bin/env python3
"""Figure 1: blood counts and plasma proteins in heterozygous CSF3R (and other cytokine receptor) pLoF carriers."""
import shutil
import sys

import numpy as np
import pandas as pd
from scipy import stats

from common import FIG, PAIRS, RES, REPO, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

bk = pd.read_csv(RES / "backman_rows.tsv", sep="\t")
az = pd.read_csv(RES / "az_rows.tsv", sep="\t")
pq = pd.read_csv(RES / "pqtl_rows.tsv", sep="\t", keep_default_na=False)
aou = pd.read_csv(RES / "aou_rows.tsv", sep="\t")
Z = stats.norm.ppf(0.975)


def bkrow(g, t, m="M1.1"):
    x = bk[(bk.gene == g) & (bk.trait == t) & (bk["mask"] == m)]
    assert len(x) == 1, (g, t, m)
    return x.iloc[0]


def azrow(g, p):
    x = az[(az.gene == g) & (az.phenotype == p) & (az.model == "ptv")]
    assert len(x) == 1, (g, p)
    return x.iloc[0]


def pqrow(prot, change):
    x = pq[(pq.gene == "CSF3R") & (pq.protein == prot) & (pq.protein_change == change) & (pq.model == "dominant")]
    assert len(x) == 1, (prot, change)
    r = x.iloc[0]
    se = abs(r.beta) / stats.norm.isf(r.p / 2)       # the browser gives beta and P only; SE from the Wald relation
    return r.beta, se


def forest(ax, rows, color, xlim, xlabel):
    """rows: list of (label, beta, se, filled)."""
    for i, (lab, b, se, filled) in enumerate(rows):
        y = -i
        ax.plot([b - Z * se, b + Z * se], [y, y], color=color, lw=0.8, solid_capstyle="butt", zorder=2)
        ax.scatter([b], [y], s=16, facecolor=color if filled else "white", edgecolor=color, lw=0.8, zorder=3)
    ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=1)
    ax.set_yticks([-i for i in range(len(rows))])
    ax.set_yticklabels([r[0] for r in rows], fontsize=6)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-len(rows) + 0.4, 0.6)
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel, fontsize=6.5)
    style_axes(ax)


fig = new_figure(height_mm=110)
C3, C1, CO = PAL["blue"], PAL["magenta"], PAL["ink2"]

# ---------------- A: CSF3R pLoF carriers, seven blood counts (UK Biobank exomes) ----------------
axA = mm_axes(fig, 20, 64, 30, 38)
traits = ["Neutrophils", "WBC", "Monocytes", "Lymphocytes", "Eosinophils", "Platelets", "RBC"]
names = {"WBC": "White cells", "RBC": "Red cells"}
rowsA = []
for t in traits:
    r = bkrow("CSF3R", t)
    rowsA.append((names.get(t, t), r.beta, r.se, r.p < 0.05))
forest(axA, rowsA, C3, (-0.15, 0.3), "Effect of pLoF (SD)")
axA.set_title(f"{gene('CSF3R')} carriers, blood counts", fontsize=6.5, loc="left", x=-0.55)
panel_letter(fig, axA, "A", dx_mm=-19, dy_mm=3.5)

# ---------------- B: CSF3R neutrophil effect by allele-frequency mask and pipeline ----------------
axB = mm_axes(fig, 75, 64, 30, 38)
rowsB = []
# Backman mask suffix = frequency limit in percent without the decimal point (M1.1 < 1%, M1.001 < 0.01%); the 0.1%
# mask (M1.01) holds the same CSF3R alleles as M1.1 and is not repeated
for m, lab in [("M1.1", "AAF < 1%"), ("M1.001", "AAF < 0.01%"), ("M1.0001", "AAF < 0.001%"),
               ("M1.singleton", "Singletons")]:
    r = bkrow("CSF3R", "Neutrophils", m)
    rowsB.append((lab, r.beta, r.se, r.p < 0.05))
r = azrow("CSF3R", "Neutrophils")
rowsB.append(("Genomes", r.beta, r.se, r.p < 0.05))
forest(axB, rowsB, C3, (-0.35, 0.45), "Effect on neutrophils (SD)")
axB.axhline(-3.5, color=PAL["light"], lw=0.5)
axB.set_title(f"{gene('CSF3R')} carriers, neutrophils", fontsize=6.5, loc="left", x=-0.6)
panel_letter(fig, axB, "B", dx_mm=-20, dy_mm=3.5)

# ---------------- C: plasma G-CSF and soluble CSF3R by allele ----------------
axC = mm_axes(fig, 133, 64, 34, 38)
rowsC = []
r = azrow("CSF3R", "CSF3")
rowsC.append(("G-CSF, all pLoF", r.beta, r.se, True))
for ch in ["Trp547Ter", "Gln114Ter"]:
    b, se = pqrow("CSF3", ch)
    rowsC.append((f"G-CSF, {ch}", b, se, True))
r = azrow("CSF3R", "CSF3R")
rowsC.append(("CSF3R, all pLoF", r.beta, r.se, True))
for ch in ["Trp547Ter", "Gln114Ter"]:
    b, se = pqrow("CSF3R", ch)
    rowsC.append((f"CSF3R, {ch}", b, se, True))
forest(axC, rowsC, C3, (-3.2, 3.2), "Effect on plasma protein (β)")
axC.axhline(-2.5, color=PAL["light"], lw=0.5)
axC.set_title(f"{gene('CSF3R')} carriers, plasma", fontsize=6.5, loc="left", x=-0.62)
panel_letter(fig, axC, "C", dx_mm=-24, dy_mm=3.5)

# ---------------- D: five receptors, ligand change versus lineage count change ----------------
axD = mm_axes(fig, 20, 12, 52, 36)
lab_off = {"CSF3R": (0.27, 0.0), "CSF1R": (-0.1, -0.22), "FLT3": (0.08, 0.19), "EPOR": (-0.15, -0.14),
           "MPL": (-0.08, -0.19)}
ligname = {"CSF3": "G-CSF", "CSF1": "CSF-1", "FLT3LG": "FLT3 ligand", "EPO": "EPO", "THPO": "TPO"}
cell = {"Neutrophils": "neutrophils", "Monocytes": "monocytes", "RBC": "red cells", "Platelets": "platelets"}
for g, (lig, lineage) in PAIRS.items():
    rl = azrow(g, lig)
    rc = azrow(g, lineage)
    col = C3 if g == "CSF3R" else (C1 if g == "CSF1R" else CO)
    axD.plot([rl.beta - Z * rl.se, rl.beta + Z * rl.se], [rc.beta, rc.beta], color=col, lw=0.6, zorder=2)
    axD.plot([rl.beta, rl.beta], [rc.beta - Z * rc.se, rc.beta + Z * rc.se], color=col, lw=0.6, zorder=2)
    axD.scatter([rl.beta], [rc.beta], s=18, color=col, edgecolor="none", zorder=3)
    dx, dy = lab_off[g]
    axD.text(rl.beta + dx, rc.beta + dy, f"{gene(g)}\n{ligname[lig]}, {cell[lineage]}", fontsize=5.5,
             ha="left" if dx > 0 else "right", va="center", linespacing=1.0)
axD.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
axD.set_xlim(-0.8, 2.8)
axD.set_ylim(-0.45, 0.95)
axD.set_xlabel("Effect of pLoF on plasma ligand (β)", fontsize=6.5)
axD.set_ylabel("Effect on lineage count (SD)", fontsize=6.5)
style_axes(axD)
axD.set_title("Five receptors, genomes", fontsize=6.5, loc="left", x=-0.2)
panel_letter(fig, axD, "D", dx_mm=-13, dy_mm=3.5)

# ---------------- E: CSF1R carriers in UK Biobank and All of Us ----------------
axE = mm_axes(fig, 112, 12, 55, 36)
sl = lambda p, sign: sign * -np.log10(p)  # noqa: E731
entries = []   # (trait, cohort, signed -log10 P)
for t, lab in [("Monocytes", "Monocytes"), ("Monocyte %", "Monocyte %"), ("Eosinophils", "Eosinophils"),
               ("Neutrophils", "Neutrophils")]:
    if t in ("Monocytes", "Eosinophils", "Neutrophils"):
        r = bkrow("CSF1R", t)
        entries.append((lab, "UK Biobank exomes", sl(r.p, np.sign(r.beta))))
    x = az[(az.gene == "CSF1R") & (az.phenotype == t) & (az.model == "ptv")]
    if len(x):
        entries.append((lab, "UK Biobank genomes", sl(x.iloc[0].p, np.sign(x.iloc[0].beta))))
    r = aou[(aou.gene == "CSF1R") & (aou.trait == t) & (aou.max_maf == 0.001)].iloc[0]
    entries.append((lab, "All of Us", sl(r.p_burden, 1 if r.direction == "positive" else -1)))
cols = {"UK Biobank exomes": PAL["magenta"], "UK Biobank genomes": PAL["magenta_light"], "All of Us": PAL["violet"]}
order = ["UK Biobank exomes", "UK Biobank genomes", "All of Us"]
y, yt, yl = 0, [], []
for lab in ["Monocytes", "Monocyte %", "Eosinophils", "Neutrophils"]:
    grp = [e for e in entries if e[0] == lab]
    grp.sort(key=lambda e: order.index(e[1]))
    ys = []
    for e in grp:
        axE.barh(y, e[2], height=0.8, color=cols[e[1]], edgecolor="none", zorder=2)
        ys.append(y)
        y -= 1
    yt.append(np.mean(ys))
    yl.append(lab)
    y -= 0.7
thr = -np.log10(0.05)
for s in (-1, 1):
    axE.axvline(s * thr, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axE.axvline(0, color=INK, lw=0.5, zorder=3)
axE.set_yticks(yt)
axE.set_yticklabels(yl, fontsize=6)
axE.tick_params(axis="y", length=0)
axE.spines["left"].set_visible(False)
axE.set_xlim(-3, 5)
axE.set_ylim(y + 0.9, 0.7)
axE.set_xticks([-2, 0, 2, 4])
axE.set_xticklabels(["2", "0", "2", "4"])
axE.set_xlabel("−log10 P (left lower, right higher)", fontsize=6.5)
style_axes(axE)
axE.spines["left"].set_visible(False)
for i, k in enumerate(order):
    yy = 0.30 - i * 0.085
    axE.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
        (0.66, yy - 0.025), 0.04, 0.05, transform=axE.transAxes, facecolor=cols[k], edgecolor="none", clip_on=False))
    axE.text(0.72, yy, k, transform=axE.transAxes, fontsize=5.5, va="center")
axE.set_title(f"{gene('CSF1R')} carriers, two cohorts", fontsize=6.5, loc="left", x=-0.3)
panel_letter(fig, axE, "E", dx_mm=-20, dy_mm=3.5)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
