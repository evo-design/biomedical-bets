#!/usr/bin/env python3
"""Figure 2: where NK-low lungs occur (site, diagnosis, lung region), which modules shift in IPF, and why the
single-cell data cannot test capillary tracking. Reads results/ and numbers.json only."""
import shutil

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from common import *
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text

N = json.load(open(HERE / "numbers.json"))
T = N["tests"]
S = T["strata"]
C_IPF, C_HC = PAL["magenta"], PAL["mid"]
LABEL = {"GSE47460-GPL14550": "GSE47460 GPL14550", "GSE47460-GPL6480": "GSE47460 GPL6480", "GSE32537": "GSE32537",
         "GSE150910-LTRC": "GSE150910 LTRC", "GSE150910-nonLTRC": "GSE150910 other sites", "GSE134692": "GSE134692",
         "GSE10667": "GSE10667", "GSE110147": "GSE110147", "GSE124685": "GSE124685", "GSE213001": "GSE213001",
         "GSE150910-full": "GSE150910"}
ORDER = DECOMP_STRATA
fig = new_figure(height_mm=108)

# ---------------------------------------------------------------- A: NK-low prevalence by stratum
y = np.arange(len(ORDER))[::-1].astype(float)
y[len(LTRC_STRATA):] -= 0.6
axA = mm_axes(fig, 30, 62, 40, 40)
h = 0.36
for yi, s in zip(y, ORDER):
    c = S[s]["counts"]
    pi, ph = 100 * c["IPF"][0] / c["IPF"][1], 100 * c["HC_LOO"][0] / c["HC_LOO"][1]
    axA.barh(yi + h / 2, pi, height=h, color=C_IPF, lw=0)
    axA.barh(yi - h / 2, ph, height=h, color=C_HC, lw=0)
    axA.text(pi + 1.5, yi + h / 2, f"{c['IPF'][0]}/{c['IPF'][1]}", va="center", fontsize=6)
axA.set_yticks(y)
axA.set_yticklabels([LABEL[s] for s in ORDER])
axA.set_ylim(y.min() - 0.7, y.max() + 0.7)
axA.set_xlim(0, 80)
axA.set_xlabel("Lungs with NK score below −2 (%)")
handles = [plt.Rectangle((0, 0), 1, 1, color=C_IPF, label="IPF"), plt.Rectangle((0, 0), 1, 1, color=C_HC, label="control")]
axA.legend(handles=handles, loc="lower right", fontsize=6, borderaxespad=0.1)
style_axes(axA)
panel_letter(fig, axA, "A", dx_mm=-28)

# ---------------------------------------------------------------- B: NK-low prevalence by diagnosis
axB = mm_axes(fig, 84, 62, 38, 40)
groups = [("GSE47460-GPL14550", [("IPF", "IPF"), ("HP", "HP"), ("NSIP", "NSIP"), ("COPD", "COPD"), ("HC_LOO", "control")]),
          ("GSE150910-full", [("IPF", "IPF"), ("CHP", "chronic HP"), ("HC_LOO", "control")])]
colors = {"IPF": C_IPF, "HP": PAL["violet_mid"], "chronic HP": PAL["violet_mid"], "NSIP": PAL["sage"], "COPD": PAL["dusty"],
          "control": C_HC}
x, ticks, tl = 0.0, [], []
for gi, (s, items) in enumerate(groups):
    x0 = x
    for key, lab in items:
        c = S[s]["counts"][key]
        v = 100 * c[0] / c[1]
        axB.bar(x, v, width=0.75, color=colors[lab], lw=0)
        axB.text(x, v + 1.2, f"{c[0]}/{c[1]}", ha="center", va="bottom", fontsize=5.5, rotation=90)
        ticks.append(x)
        tl.append(lab)
        x += 1
    axB.text((x0 + x - 1) / 2, 57, {"GSE47460-GPL14550": "GSE47460", "GSE150910-full": "GSE150910"}[s], ha="center", va="top", fontsize=6)
    x += 0.7
axB.set_xticks(ticks)
axB.set_xticklabels(tl, rotation=45, ha="right", rotation_mode="anchor")
axB.set_ylim(0, 58)
axB.set_ylabel("Lungs with NK score below −2 (%)")
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-11)

# ---------------------------------------------------------------- C: apex and base of the same IPF lungs
axC = mm_axes(fig, 135, 62, 34, 35)
Sc = pd.read_csv(RES / "scores" / "GSE213001.tsv", sep="\t", index_col=0)
for lab, sel, col in [("control", Sc.label == "HC", C_HC), ("IPF apex", (Sc.label == "IPF") & (Sc.location == "Apex"), PAL["blue"]),
                      ("IPF base", (Sc.label == "IPF") & (Sc.location == "Base"), C_IPF)]:
    axC.scatter(Sc.loc[sel, "CAP"], Sc.loc[sel, "NK_CYTO"], s=6, color=col, lw=0, alpha=0.9, label=lab)
axC.axhline(NK_LOW, color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
axC.set_xlabel("Capillary score (control SD)")
axC.set_ylabel("NK/cytotoxic score (control SD)")
axC.legend(loc="lower left", bbox_to_anchor=(-0.05, 1.0), ncol=3, fontsize=6, handletextpad=0.05, borderaxespad=0.0,
           columnspacing=0.5, markerscale=1.5)
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-11, dy_mm=6.5)

# ---------------------------------------------------------------- D: module shifts in IPF across the nine cohorts
axD = mm_axes(fig, 30, 12, 62, 34)
mods = [("NK_CYTO", "NK/cytotoxic"), ("TCELL", "T cell"), ("CAP", "alveolar capillary"), ("AT1", "alveolar type 1"),
        ("FIB", "fibroblast/matrix")]
mcol = {"NK_CYTO": PAL["blue"], "TCELL": PAL["sage"], "CAP": C_IPF, "AT1": PAL["violet_mid"], "FIB": PAL["peach"]}
rng = np.random.default_rng(7)
for i, (m, lab) in enumerate(mods):
    vals = np.array([S[s]["median_diff"][m] for s in PRIMARY_COHORTS])
    yy = len(mods) - 1 - i + rng.uniform(-0.18, 0.18, len(vals))
    inside = (vals >= -7.5) & (vals <= 8.5)
    axD.scatter(vals[inside], yy[inside], s=9, color=mcol[m], lw=0, zorder=3)
    for v, y0 in zip(vals[~inside], yy[~inside]):  # off-scale values: arrowhead at the axis edge
        axD.scatter(np.clip(v, -7.5, 8.5), y0, s=12, marker="<" if v < -7.5 else ">", color=mcol[m], lw=0, zorder=3)
    axD.plot([np.median(vals)] * 2, [len(mods) - 1 - i - 0.3, len(mods) - 1 - i + 0.3], color=INK, lw=0.8, zorder=4)
axD.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
axD.set_yticks(range(len(mods)))
axD.set_yticklabels([lab for _, lab in mods][::-1])
axD.set_ylim(-0.6, len(mods) - 0.4)
axD.set_xlim(-7.8, 8.8)
axD.set_xlabel("Median IPF minus median control (control SD)")
style_axes(axD)
panel_letter(fig, axD, "D", dx_mm=-28)

# ---------------------------------------------------------------- E: capillary cells per donor in single-cell data
axE = mm_axes(fig, 118, 12, 50, 34)
SCd = pd.read_csv(RES / "singlecell_donors.tsv", sep="\t", index_col=0)
for i, (g, lab, col) in enumerate([("Control", "control", C_HC), ("IPF", "IPF", C_IPF)]):
    v = SCd.loc[SCd.disease == g, "capillary"].values
    yy = i + rng.uniform(-0.2, 0.2, len(v))
    axE.scatter(v + 0.5, yy, s=9, color=col, lw=0, zorder=3)
    axE.plot([np.median(v) + 0.5] * 2, [i - 0.3, i + 0.3], color=INK, lw=0.8, zorder=4)
axE.axvline(10.5, color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
axE.set_xscale("log")
axE.set_yticks([0, 1])
axE.set_yticklabels(["control", "IPF"])
axE.set_ylim(-0.6, 1.6)
axE.set_xlabel("Capillary endothelial cells per donor (+0.5)")
style_axes(axE)
panel_letter(fig, axE, "E", dx_mm=-11)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
