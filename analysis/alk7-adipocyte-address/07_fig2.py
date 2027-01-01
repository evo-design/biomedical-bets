"""Figure 2: checks on the ranking (positive controls, sensitivity, distributions) and the missing protein evidence.
Reads results/ only; writes figures/fig2.{pdf,png} and site/assets/figures/alk7-adipocyte-address/fig2.png."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import FIG, RES, SITE  # noqa: E402

C_ALK7, C_TOP, C_CTRL = PAL["magenta"], PAL["mid"], PAL["blue"]
hpa = pd.read_csv(RES / "hpa_surface_ranking.tsv", sep="\t").set_index("gene")
emont = pd.read_csv(RES / "emont_surface_ranking.tsv", sep="\t").set_index("gene")
ctrl = pd.read_csv(RES / "hpa_positive_controls.tsv", sep="\t")
sens = pd.read_csv(RES / "hpa_sensitivity.tsv", sep="\t")
ms = pd.read_csv(RES / "hpa_ms_detection.tsv", sep="\t").set_index("gene")
dvp = pd.read_csv(RES / "hpa_dvp_detection.tsv", sep="\t").set_index("gene")

fig = new_figure(height_mm=100)

# ------------------------------------------------------------------ A: positive controls
axA = mm_axes(fig, 27, 58, 22, 36)
style_axes(axA)
rows = [("ACVR1C", "adipocytes", hpa.loc["ACVR1C", "S"], int(hpa.loc["ACVR1C", "rank"]))] + \
       [(r.gene, r.target, r.S, int(r["rank"])) for _, r in ctrl.sort_values("S", ascending=False).iterrows()]
y = np.arange(len(rows))[::-1]
for yy, (g, t, s, k) in zip(y, rows):
    axA.barh(yy, s, height=0.65, color=C_ALK7 if g == "ACVR1C" else C_CTRL, zorder=2)
axA.set_yticks(y)
axA.set_yticklabels([f"{gene(g)}, {t}  {k}" for g, t, s, k in rows])
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.axvline(0, color=INK, lw=0.5)
axA.set_xlim(0, 3)
axA.set_ylim(-0.6, len(rows) - 0.4)
axA.set_xlabel("Margin for its target (log2)")
panel_letter(fig, axA, "A", dx_mm=-25)

# ------------------------------------------------------------------ B: sensitivity of the ACVR1C rank
axB = mm_axes(fig, 84, 58, 20, 36)
style_axes(axB)
lab = {"main": "main rule", "pseudocount 1": "pseudocount 1 nCPM", "pseudocount 50": "pseudocount 50 nCPM",
       "second-highest comparator": "second-highest comparator", "without brain and eye clusters": "no brain or eye clusters"}
y = np.arange(len(sens))[::-1]
axB.plot(sens.S_ACVR1C, y, "o", ms=3, color=C_ALK7, mec="none", zorder=3)
for yy, s in zip(y, sens.S_ACVR1C):
    axB.plot([0, s], [yy, yy], color=PAL["magenta_light"], lw=1.2, zorder=2)
axB.set_yticks(y)
axB.set_yticklabels([f"{lab[v]}  {k}" for v, k in zip(sens.variant, sens.rank_ACVR1C)])
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_xlim(0, 1.8)
axB.set_ylim(-0.6, len(sens) - 0.4)
axB.set_xlabel(f"{gene('ACVR1C')} margin, HPA (log2)")
panel_letter(fig, axB, "B", dx_mm=-34)


# ------------------------------------------------------------------ C, D: distributions of the margin
def dist(ax, tab, bins, xlabel, mark, xlim):
    style_axes(ax)
    ax.hist(tab.S, bins=bins, color=C_TOP, edgecolor="none", zorder=2)
    ax.set_yscale("log")
    ax.set_ylim(0.7, 3000)
    ax.set_xlim(*xlim)
    for g, c, side in mark:
        x = tab.loc[g, "S"]
        ax.axvline(x, color=c, lw=0.9, zorder=3)
        ax.text(x + (0.15 if side == "right" else -0.15), 2000, gene(g), ha="left" if side == "right" else "right",
                va="top", rotation=90)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Surface genes")


axC = mm_axes(fig, 119, 58, 21, 36)
dist(axC, hpa, np.arange(-14, 3.01, 0.25), "Body-wide (log2)",
     [("ACVR1C", C_ALK7, "left"), ("TRARG1", PAL["ink2"], "right")], (-14.5, 4.2))
panel_letter(fig, axC, "C", dx_mm=-9)
axD = mm_axes(fig, 147, 58, 21, 36)
dist(axD, emont, np.arange(-8, 4.01, 0.25), "Within fat (log2)",
     [("ACVR1C", C_ALK7, "right"), ("TRARG1", PAL["ink2"], "left")], (-8.5, 5.0))
axD.set_ylabel("")
panel_letter(fig, axD, "D", dx_mm=-5)

# ------------------------------------------------------------------ E, F: protein detection in HPA proteomics
order = ["ACVRL1", "ACVR1", "BMPR1A", "ACVR1B", "TGFBR1", "BMPR1B", "ACVR1C", "INSR", "TFRC", "ASGR1", "CD36",
         "PLIN1", "ADIPOQ", "AQP7"]
alk = {"ACVRL1": "ALK1", "ACVR1": "ALK2", "BMPR1A": "ALK3", "ACVR1B": "ALK4", "TGFBR1": "ALK5", "BMPR1B": "ALK6",
       "ACVR1C": "ALK7"}
labels = [f"{alk[g]} ({gene(g)})" if g in alk else gene(g) for g in order]


def det(ax, tab, total, xlabel, show_labels):
    style_axes(ax)
    x = np.arange(len(order))
    v = tab.loc[order, "n_detected"].to_numpy()
    cols = [C_ALK7 if g == "ACVR1C" else (PAL["violet_mid"] if g in alk else C_TOP) for g in order]
    ax.bar(x, v, width=0.7, color=cols, zorder=2)
    for xx, vv, g in zip(x, v, order):
        if vv == 0:
            ax.plot(xx, 0.35 * total / 20, marker="x", ms=3, color=C_ALK7 if g == "ACVR1C" else PAL["ink2"], mew=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(labels if show_labels else [], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, total)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylabel(xlabel)


axE = mm_axes(fig, 14, 17, 70, 26)
det(axE, ms, int(ms.n_total.iloc[0]), "Tissues detected (MS)", True)
panel_letter(fig, axE, "E", dx_mm=-11)
axF = mm_axes(fig, 100, 17, 70, 26)
det(axF, dvp, int(dvp.n_total.iloc[0]), "Cell types detected (DVP)", True)
panel_letter(fig, axF, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
