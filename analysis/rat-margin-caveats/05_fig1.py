#!/usr/bin/env python3
"""Figure 1: which documents state the rat potency caveat, the potency gaps, and potency-adjusted rat margins."""
import shutil
import sys

import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

from common import FIG, RES, REPO, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

cm = pd.read_csv(RES / "caveat_matrix.tsv", sep="\t").set_index("document")
gaps = pd.read_csv(RES / "fold_gaps.tsv", sep="\t").set_index("label")
mar = pd.read_csv(RES / "margins.tsv", sep="\t")

def logticks(ax, vals):
    ax.xaxis.set_major_locator(mticker.FixedLocator(vals))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}"))
    ax.xaxis.set_minor_locator(mticker.NullLocator())


fig = new_figure(height_mm=112)
C_VIB, C_OSI, C_REF = PAL["blue"], PAL["magenta"], PAL["mid"]

# ---------------- A: statements in each document ----------------
axA = mm_axes(fig, 26, 60, 26, 41)
rowsA = [("Vibegron", None), ("US label", "us_vibegron_label"), ("EU label", "eu_vibegron_smpc"),
         ("FDA review", "us_vibegron_review"), ("EMA assessment", "eu_vibegron_epar"),
         ("EMA risk plan", "eu_vibegron_rmp"),
         ("Osilodrostat", None), ("US label", "us_osilodrostat_label"), ("EU label", "eu_osilodrostat_smpc"),
         ("FDA review", "us_osilodrostat_review"), ("EMA assessment", "eu_osilodrostat_epar"),
         ("Elagolix", None), ("US label", "us_elagolix_label")]
ylab, yt = [], []
for i, (lab, doc) in enumerate(rowsA):
    y = -i
    if doc is None:
        axA.text(-0.62, y, lab, ha="right", va="center", fontsize=6.5, style="italic", transform=axA.transData,
                 clip_on=False)
        continue
    col = C_VIB if "vibegron" in doc else (C_OSI if "osilodrostat" in doc else C_REF)
    for j, k in enumerate(["n_potency", "n_consequence"]):
        has = cm.loc[doc, k] > 0
        axA.scatter([j], [y], s=30 if has else 16, marker="o", facecolor=col if has else "white",
                    edgecolor=col if has else PAL["mid"], lw=0.7, zorder=3)
    if doc.startswith("us_") and "label" in doc:
        axA.add_patch(mpatches.Rectangle((-0.45, y - 0.42), 1.9, 0.84, facecolor=PAL["faint"], edgecolor="none",
                                         zorder=1))
    ylab.append(lab)
    yt.append(y)
axA.set_yticks(yt)
axA.set_yticklabels(ylab, fontsize=6)
axA.set_xticks([0, 1])
axA.set_xticklabels(["Rat target\nless sensitive", "Margins or\ntests limited"], fontsize=6)
axA.xaxis.tick_top()
axA.set_xlim(-0.5, 1.5)
axA.set_ylim(-len(rowsA) + 0.4, 0.6)
for s in ("left", "bottom", "right", "top"):
    axA.spines[s].set_visible(False)
axA.tick_params(length=0)
panel_letter(fig, axA, "A", dx_mm=-24, dy_mm=6.5)

# ---------------- B: potency gaps ----------------
axB = mm_axes(fig, 104, 62, 63, 44)
style_axes(axB)
rowsB = [("vibegron ADRB3 rat", "Vibegron, rat β3", C_VIB), ("vibegron ADRB3 rat (40% serum)", "Vibegron, rat β3, serum", C_VIB),
         ("vibegron ADRB3 dog", "Vibegron, dog β3", C_VIB), ("vibegron ADRB3 rhesus", "Vibegron, rhesus β3", C_VIB),
         ("vibegron ADRB3 rhesus (40% serum)", "Vibegron, rhesus β3, serum", C_VIB),
         ("osilodrostat CYP11B1 rat", "Osilodrostat, rat CYP11B1", C_OSI),
         ("osilodrostat CYP11B2 rat", "Osilodrostat, rat CYP11B2", C_OSI),
         ("osilodrostat CYP11B2 mouse", "Osilodrostat, mouse CYP11B2", C_OSI),
         ("dexfadrostat CYP11B1 rat", "Dexfadrostat, rat CYP11B1", C_REF),
         ("fadrozole CYP11B2 mouse", "Fadrozole, mouse CYP11B2", C_REF),
         ("elagolix GNRHR rat", "Elagolix, rat GnRH receptor", C_REF)]
for i, (lab, name, col) in enumerate(rowsB):
    f = gaps.loc[lab, "fold"]
    axB.plot([1, f], [-i, -i], color=col, lw=1.0, zorder=2)
    axB.scatter([f], [-i], s=18, color=col, zorder=3, edgecolor="none")
axB.axvline(1, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=1)
axB.set_xscale("log")
axB.set_xlim(0.3, 15000)
logticks(axB, [1, 10, 100, 1000, 10000])
axB.set_yticks([-i for i in range(len(rowsB))])
axB.set_yticklabels([r[1] for r in rowsB], fontsize=6)
axB.set_ylim(-len(rowsB) + 0.4, 0.6)
axB.set_xlabel("Animal / human concentration for the same effect")
axB.spines["left"].set_visible(False)
axB.tick_params(axis="y", length=0)
panel_letter(fig, axB, "B", dx_mm=-40, dy_mm=2)


# ---------------- C, D: label multiples and potency-adjusted margins ----------------
def margins(ax, drug, rows, col):
    style_axes(ax)
    d = mar[mar.drug == drug]
    for i, (study, effect, name) in enumerate(rows):
        r = d[(d.study == study) & (d.effect == effect)].iloc[0]
        y = -i
        ax.plot([r.adjusted, r.auc_multiple], [y, y], color=col, lw=0.8, alpha=0.6, zorder=2)
        ax.scatter([r.auc_multiple], [y], s=16, facecolor="white", edgecolor=col, lw=0.8, zorder=3)
        ax.scatter([r.adjusted], [y], s=16, color=col, edgecolor="none", zorder=3)
        if drug == "vibegron" and not np.isnan(r.get("ema_corrected", np.nan)):
            ax.scatter([r.ema_corrected], [y], s=34, marker="|", color=INK, lw=0.8, zorder=4)
    ax.axvline(1, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.set_xscale("log")
    ax.set_yticks([-i for i in range(len(rows))])
    ax.set_yticklabels([r[2] for r in rows], fontsize=6)
    ax.set_ylim(-len(rows) + 0.4, 0.6)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Rat exposure / clinical exposure (AUC)")


axC = mm_axes(fig, 37, 12, 50, 34)
rowsC = [("Carcinogenicity, male rats", "no tumors", "Carcinogenicity, males"),
         ("Carcinogenicity, female rats", "no tumors", "Carcinogenicity, females"),
         ("Fertility, rats", "no effect", "Fertility"),
         ("Embryo-fetal development, rats", "no effect", "Embryo-fetal development"),
         ("Pre- and postnatal development, offspring", "no effect", "Pre/postnatal, offspring"),
         ("Pre- and postnatal development, dams", "no effect", "Pre/postnatal, dams"),
         ("Pre- and postnatal development, offspring", "adverse", "Pre/postnatal, adverse"),
         ("Female fertility, rats", "adverse", "Female fertility, adverse")]
margins(axC, "vibegron", rowsC, C_VIB)
axC.set_xlim(0.05, 4000)
logticks(axC, [0.1, 1, 10, 100, 1000])
panel_letter(fig, axC, "C", dx_mm=-33, dy_mm=2)
# legend for C and D
lx, ly = -0.02, 1.10
axC.scatter([lx], [ly], s=16, facecolor="white", edgecolor=PAL["ink2"], lw=0.8, transform=axC.transAxes, clip_on=False)
axC.text(lx + 0.04, ly, "US label", transform=axC.transAxes, va="center", fontsize=6)
axC.scatter([lx + 0.30], [ly], s=16, color=PAL["ink2"], edgecolor="none", transform=axC.transAxes, clip_on=False)
axC.text(lx + 0.34, ly, "Potency-adjusted", transform=axC.transAxes, va="center", fontsize=6)
axC.scatter([lx + 0.72], [ly], s=34, marker="|", color=INK, lw=0.8, transform=axC.transAxes, clip_on=False)
axC.text(lx + 0.76, ly, "EMA", transform=axC.transAxes, va="center", fontsize=6)

axD = mm_axes(fig, 127, 12, 40, 34)
rowsD = [("Embryo-fetal development, rats", "no effect", "Embryo-fetal, no effect"),
         ("Pre- and postnatal development, rats", "no effect", "Pre/postnatal, no effect"),
         ("Female fertility, rats", "no effect", "Female fertility, no effect"),
         ("Male fertility, rats", "no effect", "Male fertility, no effect"),
         ("Pre- and postnatal development, rats", "adverse", "Pre/postnatal, adverse"),
         ("Embryo-fetal development, rats", "adverse", "Embryo-fetal, adverse"),
         ("Female fertility, rats", "adverse", "Female fertility, adverse"),
         ("Carcinogenicity, male rats", "liver tumors", "Liver tumors, males"),
         ("Carcinogenicity, female rats", "liver tumors", "Liver tumors, females")]
margins(axD, "osilodrostat", rowsD, C_OSI)
axD.set_xlim(0.02, 300)
logticks(axD, [0.1, 1, 10, 100])
panel_letter(fig, axD, "D", dx_mm=-38, dy_mm=2)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
