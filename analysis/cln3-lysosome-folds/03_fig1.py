"""Figure 1: the printed Figure 6C folds are five-patient means, and the printed P values are BKY adjusted at Q = 1%."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402
from paths import REPO  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
vals = pd.read_csv(R / "values.tsv", sep="\t")
folds = pd.read_csv(R / "folds.tsv", sep="\t")
pv = pd.read_csv(R / "pvalues.tsv", sep="\t")
qscan = pd.read_csv(R / "q_scan.tsv", sep="\t")
N = json.load(open(A / "numbers.json"))
METS = ["GPG", "GPI", "GPS", "GPE", "GPC"]
# folds printed in the article's Results, as held in results/folds.tsv (stated column, LysoIP rows)
STATED = folds[folds.fraction == "LysoIP"].set_index("metabolite")["stated"].astype(float).to_dict()
C_CTRL, C_CLASSIC, C_RET, C_ALL5 = PAL["ink2"], PAL["blue"], PAL["magenta"], PAL["violet_mid"]

fig = new_figure(height_mm=107)
FLOOR = 0.02


def participants(ax, frac, ylim, yticks):
    """Per-participant values over the control mean, five metabolites side by side (log scale)."""
    rng = np.random.default_rng(1)
    for j, m in enumerate(METS):
        d = vals[(vals.metabolite == m) & (vals.fraction == frac)]
        for k, (g, x0) in enumerate((("control", -0.18), ("case", 0.18))):
            sub = d[d.group == "control"] if g == "control" else d[d.group != "control"]
            xs = j + x0 + rng.uniform(-0.07, 0.07, len(sub))
            for x, (_, r) in zip(xs, sub.iterrows()):
                y = max(r.fold_vs_control_mean, FLOOR)
                if r.group == "control":
                    ax.plot(x, y, marker="v" if r.fold_vs_control_mean == 0 else "o", ms=2.6, mfc=PAL["mid"],
                            mec=C_CTRL, mew=0.4, ls="none", zorder=3)
                elif r.group == "classic":
                    ax.plot(x, y, "v" if r.fold_vs_control_mean == 0 else "o", ms=3.0, mfc=C_CLASSIC, mec="white", mew=0.3, ls="none", zorder=4)
                else:
                    ax.plot(x, y, "o", ms=3.4, mfc="white", mec=C_RET, mew=0.9, ls="none", zorder=5)
            if g == "case" and frac == "LysoIP":
                ax.plot([j + 0.32, j + 0.46], [STATED[m]] * 2, color=INK, lw=0.9, zorder=2)
    ax.axhline(1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.set_yscale("log")
    ax.set_ylim(*ylim)
    ax.set_yticks(yticks)
    ax.set_yticklabels([("0" if t == FLOOR else f"{t:g}") for t in yticks])
    ax.set_xticks(range(5))
    ax.set_xticklabels(METS)
    ax.set_xlim(-0.5, 4.6)
    ax.tick_params(axis="x", length=0)
    ax.minorticks_off()
    style_axes(ax)


# ---- A: lysosomal values per participant -----------------------------------------------------------------------
axA = mm_axes(fig, 13, 60, 62, 36)
participants(axA, "LysoIP", (FLOOR * 0.8, 4000), [FLOOR, 0.1, 1, 10, 100, 1000])
axA.set_ylabel("Lysosomal level / control mean")
from matplotlib.lines import Line2D  # noqa: E402
h = [Line2D([], [], marker="o", ms=2.6, mfc=PAL["mid"], mec=C_CTRL, mew=0.4, ls="none", label="Control"),
     Line2D([], [], marker="o", ms=3.0, mfc=C_CLASSIC, mec="white", mew=0.3, ls="none", label="Classic juvenile"),
     Line2D([], [], marker="o", ms=3.4, mfc="white", mec=C_RET, mew=0.9, ls="none", label="Retinal-only"),
     Line2D([], [], color=INK, lw=0.9, label="Printed fold")]
axA.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=4, fontsize=5.5, columnspacing=1.0)
panel_letter(fig, axA, "A", dx_mm=-11, dy_mm=5)

# ---- B: recomputed fold / printed fold --------------------------------------------------------------------------
axB = mm_axes(fig, 90, 60, 36, 36)
ly = folds[folds.fraction == "LysoIP"].set_index("metabolite").loc[METS]
x = np.arange(5)
axB.axhspan(0.99, 1.01, color=PAL["faint"], lw=0, zorder=0)
axB.axhline(1, color=INK, lw=0.5, zorder=1)
axB.plot(x, ly.fold_all5 / ly.stated, "o", ms=3.6, mfc=C_ALL5, mec="white", mew=0.3, ls="none", zorder=3)
axB.plot(x, ly.fold_classic4 / ly.stated, "o", ms=3.6, mfc=C_CLASSIC, mec="white", mew=0.3, ls="none", zorder=3)
axB.text(4.25, float((ly.fold_classic4 / ly.stated).iloc[-1]), "Classic\nfour", va="center", ha="left", fontsize=5.5)
axB.text(4.25, 1.035, "All\nfive", va="center", ha="left", fontsize=5.5)
axB.set_xticks(x)
axB.set_xticklabels(METS)
axB.set_xlim(-0.5, 5.4)
axB.set_ylim(0.95, 1.3)
axB.set_yticks([1.0, 1.1, 1.2, 1.3])
axB.set_ylabel("Recomputed / printed fold")
axB.tick_params(axis="x", length=0)
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-10, dy_mm=5)

# ---- C: other printed statements --------------------------------------------------------------------------------
axC = mm_axes(fig, 140, 60, 29, 36)
# printed values 8 (whole-cell GPS fold), 4.8 and 43 (Discussion range), asserted verbatim in results/text_checks.tsv
rows = [("Whole-cell\nGPS fold", 8, N["wcl_gps"]["fold_all_five"], N["wcl_gps"]["fold_classic_four"]),
        ("Shortfall of\nretinal-only,\nsmallest", 4.8, N["all_five_over_retinal_min"], N["classic_four_over_retinal_min"]),
        ("Shortfall of\nretinal-only,\nlargest", 43, N["all_five_over_retinal_max"], N["classic_four_over_retinal_max"])]
for i, (lab, printed, a5, c4) in enumerate(rows):
    y = len(rows) - 1 - i
    axC.plot([printed] * 2, [y - 0.22, y + 0.22], color=INK, lw=0.9, zorder=2)
    axC.plot(a5, y, "o", ms=3.6, mfc=C_ALL5, mec="white", mew=0.3, zorder=3)
    axC.plot(c4, y, "o", ms=3.6, mfc=C_CLASSIC, mec="white", mew=0.3, zorder=3)
axC.set_yticks(range(len(rows)))
axC.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.5)
axC.set_xscale("log")
axC.set_xlim(3, 80)
axC.set_xticks([3, 10, 30])
axC.set_xticklabels(["3", "10", "30"])
axC.minorticks_off()
axC.set_ylim(-0.6, len(rows) - 0.4)
axC.set_xlabel("Fold")
axC.tick_params(axis="y", length=0)
style_axes(axC)
axC.spines["left"].set_visible(False)
panel_letter(fig, axC, "C", dx_mm=-17, dy_mm=5)

# ---- D: whole-cell values per participant -----------------------------------------------------------------------
axD = mm_axes(fig, 13, 10, 62, 36)
participants(axD, "WCL", (FLOOR * 0.8, 60), [FLOOR, 0.1, 1, 10])
axD.set_ylabel("Whole-cell level / control mean")
panel_letter(fig, axD, "D", dx_mm=-11)

# ---- E: raw and adjusted P values of the six printed comparisons --------------------------------------------------
axE = mm_axes(fig, 101, 10, 30, 36)
order = [("GPG", "LysoIP"), ("GPI", "LysoIP"), ("GPS", "LysoIP"), ("GPE", "LysoIP"), ("GPC", "LysoIP"),
         ("GPS", "WCL")]
p = pv.set_index(["metabolite", "fraction"])
for i, k in enumerate(order):
    y = len(order) - 1 - i
    r = p.loc[k]
    axE.plot([r.p_pooled, r.adj_q1], [y, y], color=PAL["light"], lw=1.2, zorder=1, solid_capstyle="butt")
    axE.plot(r.p_pooled, y, "o", ms=3.2, mfc="white", mec=C_CTRL, mew=0.6, zorder=3)
    axE.plot(r.adj_q1, y, "o", ms=3.6, mfc=C_CLASSIC, mec="white", mew=0.3, zorder=4)
for thr, ls in ((0.01, (0, (2, 1.5))), (0.05, (0, (0.6, 1.2)))):
    axE.axvline(thr, color=INK, lw=0.6, ls=ls, zorder=0)
axE.set_xscale("log")
axE.set_xlim(0.001, 0.2)
axE.set_xticks([0.001, 0.01, 0.05])
axE.set_xticklabels(["0.001", "0.01", "0.05"])
axE.minorticks_off()
axE.set_yticks(range(len(order)))
axE.set_yticklabels([f"{m} {'lysosome' if f == 'LysoIP' else 'whole cell'}" for m, f in order][::-1], fontsize=5.5)
axE.set_ylim(-0.6, len(order) - 0.4)
axE.set_xlabel("P value")
axE.tick_params(axis="y", length=0)
style_axes(axE)
axE.spines["left"].set_visible(False)
panel_letter(fig, axE, "E", dx_mm=-24)

# ---- F: printed values reproduced as a function of the FDR level Q -------------------------------------------------
axF = mm_axes(fig, 143, 10, 26, 36)
axF.step(100 * qscan.Q, qscan.n_printed_matched, where="mid", color=C_CLASSIC, lw=1.0)
axF.set_xscale("log")
axF.set_xlim(0.1, 10)
axF.set_xticks([0.1, 1, 10])
axF.set_xticklabels(["0.1", "1", "10"])
axF.minorticks_off()
axF.set_ylim(-0.3, 6.6)
axF.set_yticks(range(0, 7))
axF.set_xlabel("FDR level Q (%)")
axF.set_ylabel("Printed P values reproduced")
style_axes(axF)
panel_letter(fig, axF, "F", dx_mm=-9)

audit_text(fig)
out = A / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "cln3-lysosome-folds"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
