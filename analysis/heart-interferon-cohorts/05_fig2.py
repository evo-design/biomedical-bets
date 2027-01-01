#!/usr/bin/env python3
"""Figure 2: control-arm ISG levels track the spread between cohorts; composition does not explain it; where the Penn
excess sits.

Reads results/control_arms.tsv, composition.tsv, pools.tsv, penn_decomposition.tsv and numbers.json. Writes
figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/heart-interferon-cohorts/.
"""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from common import FIG, HERE, REPO, RES, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

B = pd.read_csv(RES / "control_arms.tsv", sep="\t")
CO = pd.read_csv(RES / "composition.tsv", sep="\t").set_index("cohort")
DEC = pd.read_csv(RES / "penn_decomposition.tsv", sep="\t").set_index("family")
NUM = json.loads((HERE / "numbers.json").read_text())
COL = {"Penn": PAL["magenta"], "US": PAL["blue"], "Europe": PAL["ink2"], "Asia": PAL["mid"], "unknown": PAL["mid"]}


def grp(r):
    return "Penn" if r.role == "Penn" else r.region


fig = new_figure(height_mm=55)
# ---------------------------------------------------------------- A, B: cohort d against arm levels
for i, (col, letter, xlab) in enumerate((("NFstar", "A", "Donor-arm ISG level (SD)"),
                                         ("HFstar", "B", "Failing-arm ISG level (SD)"))):
    ax = mm_axes(fig, 11 + i * 37, 9, 30, 40)
    style_axes(ax)
    for _, r in B.iterrows():
        ax.scatter([r[col]], [r.d_qc], s=9, color=COL[grp(r)], lw=0, zorder=3)
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=1)
    ax.set_xlabel(xlab)
    ax.set_xlim(-2.6, 2.6)
    ax.set_ylim(-2.0, 2.0)
    if i == 0:
        ax.set_ylabel("ISG effect size (d)")
    else:
        ax.set_yticklabels([])
    panel_letter(fig, ax, letter, dx_mm=-9 if i == 0 else -4)
hd = [Line2D([], [], marker="o", ls="", color=COL[g], markersize=3, label=t)
      for g, t in (("Penn", "Penn"), ("US", "Other US"), ("Europe", "Europe"), ("unknown", "Not stated"))]
ax.legend(handles=hd, loc="lower right", bbox_to_anchor=(1.03, 0.0), fontsize=5.5, handletextpad=0.2,
          labelspacing=0.25)

# ---------------------------------------------------------------- C: composition adjustment
rows = [("GSE141910", "Penn MAGNet RNA-seq"), ("GSE57338", "Penn MAGNet arrays"), ("GSE5406", "Penn arrays"),
        ("penn", "Penn pool"), ("GSE165303", "Duke"), ("GSE1145", "US, site not stated"), ("GSE116250", "Colorado"),
        ("GSE328059", "Utah (LVAD)"), ("gap", "Penn minus 19 others")]
axC = mm_axes(fig, 104, 9, 26, 40)
style_axes(axC)
y = np.arange(len(rows))[::-1]
for (key, lab), yy in zip(rows, y):
    if key == "penn":
        a, b, c = NUM["composition"]["penn_M1"], NUM["composition"]["penn_M2"], COL["Penn"]
    elif key == "gap":
        a, b, c = NUM["composition"]["gap_M1"], NUM["composition"]["gap_M2"], PAL["violet"]
    else:
        r = CO.loc[key]
        a, b, c = r.d_qc, r.d_m2, COL["Penn" if r.role == "Penn" else r.region]
    axC.plot([a, b], [yy, yy], color=c, lw=0.6, zorder=2)
    axC.scatter([a], [yy], s=9, facecolor="white", edgecolor=c, lw=0.6, zorder=3)
    axC.scatter([b], [yy], s=9, color=c, lw=0, zorder=4)
axC.axvline(0, color=PAL["ink"], lw=0.5, zorder=1)
axC.set_yticks(y)
axC.set_yticklabels([lab for _, lab in rows], fontsize=5.5)
axC.tick_params(axis="y", length=0, pad=2)
axC.spines["left"].set_visible(False)
axC.set_xlim(-0.2, 1.7)
axC.set_xticks([0, 0.5, 1, 1.5])
axC.set_xticklabels(["0", "0.5", "1", "1.5"])
axC.set_ylim(-0.7, len(rows) - 0.3)
axC.set_xlabel("ISG effect size (d)")
panel_letter(fig, axC, "C", dx_mm=-26)
hc = [Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=PAL["ink2"], markersize=3, label="Base"),
      Line2D([], [], marker="o", ls="", color=PAL["ink2"], markersize=3, label="Adjusted")]
axC.legend(handles=hc, loc="lower right", bbox_to_anchor=(1.05, 0.13), fontsize=5.5, handletextpad=0.2)

# ---------------------------------------------------------------- D: where the Penn excess sits, per platform family
fams = [("F3c", "RNA-seq"), ("F1", "U133"), ("F2", "Gene ST")]
axD = mm_axes(fig, 145, 9, 24, 40)
style_axes(axD)
x = np.arange(len(fams))
axD.bar(x - 0.18, [DEC.loc[f, "dNF_sd"] for f, _ in fams], width=0.34, facecolor="white", edgecolor=COL["Penn"], lw=0.7,
        zorder=2)
axD.bar(x + 0.18, [DEC.loc[f, "dHF_sd"] for f, _ in fams], width=0.34, color=COL["Penn"], lw=0, zorder=2)
axD.axhline(0, color=PAL["ink"], lw=0.5, zorder=1)
axD.set_xticks(x)
axD.set_xticklabels([t for _, t in fams])
axD.tick_params(axis="x", length=0)
axD.set_ylabel("Penn arm vs other cohorts (SD)")
axD.set_ylim(-1.6, 1.6)
hdd = [Line2D([], [], marker="s", ls="", markerfacecolor="white", markeredgecolor=COL["Penn"], markersize=3, label="Donor"),
       Line2D([], [], marker="s", ls="", color=COL["Penn"], markersize=3, label="Failing")]
axD.legend(handles=hdd, loc="lower right", bbox_to_anchor=(1.05, 0.0), fontsize=5.5, handletextpad=0.2, ncol=1)
panel_letter(fig, axD, "D", dx_mm=-9)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
