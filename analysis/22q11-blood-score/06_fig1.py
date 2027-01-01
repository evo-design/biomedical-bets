"""Figure 1: the 22q11.21 score separates known carriers, but its threshold does not carry over between cohorts.
Reads results/carrier_cohorts.tsv, other_band_auc.tsv, carrier_score_hist.tsv and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text  # noqa: E402
from common import RES, FIG, SITE  # noqa: E402

nums = json.loads((HERE / "numbers.json").read_text())
C = pd.read_csv(RES / "carrier_cohorts.tsv", sep="\t")
B = pd.read_csv(RES / "other_band_auc.tsv", sep="\t")
Hh = pd.read_csv(RES / "carrier_score_hist.tsv", sep="\t")
MAG, GREY, BLUE = PAL["magenta"], PAL["mid"], PAL["blue"]
COH = [("GSE59216 HT-12 v4", "Whole blood, HT-12 v4", "qnorm", "none"),
       ("GSE59216 HT-12 v3", "Whole blood, HT-12 v3", "qnorm", "none"),
       ("GSE184790 T cells", "Blood T cells, RNA-seq", "none", "qnorm"),
       ("GSE76922 lymphoblastoid lines", "Lymphoblastoid lines", "none", "qnorm")]

fig = new_figure(height_mm=104)

# ---------------- A: schematic
ax = mm_axes(fig, 4, 56, 52, 42)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")
for y, deleted, txt in ((90, False, "intact copy"), (77, True, "deleted copy")):
    ax.add_patch(FancyBboxPatch((2, y - 3), 66, 6, boxstyle="round,pad=0,rounding_size=3", fc=PAL["light"], ec=INK, lw=0.5))
    ax.add_patch(Rectangle((16, y - 3), 12, 6, fc="white" if deleted else MAG, ec=MAG if deleted else INK, lw=0.5,
                           ls=(0, (2, 1.2)) if deleted else "-"))
    ax.text(71, y, txt, ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((8, 73), 1.2, 21, fc=INK, ec="none"))   # centromere
ax.text(22, 95, "22q11.21", ha="center", va="bottom", fontsize=6)
# expression of each band gene: non-carrier (grey) and carrier (magenta, about half)
xs = np.linspace(4, 50, 8)
hts = [22, 25, 23, 26, 21, 24, 25, 22]
for x, h in zip(xs, hts):
    ax.add_patch(Rectangle((x, 32), 2.8, h, fc=GREY, ec="none"))
    ax.add_patch(Rectangle((x + 3.0, 32), 2.8, h * 0.5, fc=MAG, ec="none"))
ax.plot([2, 58], [32, 32], color=INK, lw=0.5)
ax.text(30, 27, "expression of each band gene", ha="center", va="top", fontsize=6)
ax.annotate("", xy=(74, 44), xytext=(61, 44), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK))
ax.text(76, 47, "mean z,", ha="left", va="bottom", fontsize=6)
ax.text(76, 41, "rescaled", ha="left", va="top", fontsize=6)
ax.text(30, 13, "z against the cohort's non-carriers", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-2)


# ---------------- B, C: score distributions in GSE59216 HT-12 v4
def hist_panel(ax, score, thr_label):
    d = Hh[(Hh.cohort == "GSE59216 HT-12 v4") & (Hh.norm == "qnorm") & (Hh.score == score)]
    w = float(np.diff(sorted(d.bin_left.unique()))[0])
    for grp, col in (("non-carrier", GREY), ("carrier", MAG)):
        g = d[d.group == grp].sort_values("bin_left")
        ax.bar(g.bin_left + w / 2, g["count"], width=w * 0.92, color=col, alpha=0.85 if grp == "carrier" else 1,
               lw=0, label=grp)
    ax.axvline(-3, color=INK, lw=0.6, ls=(0, (3, 2)))
    ax.text(-2.9 if score == "mean_z" else -2.7, ax.get_ylim()[1] * 0.98, thr_label, ha="left", va="top", fontsize=6)
    ax.set_ylabel("Samples")
    style_axes(ax)


ax = mm_axes(fig, 70, 60, 42, 36)
hist_panel(ax, "mean_z", "−3")
ax.set_xlim(-3.05, 1.05)
ax.set_xlabel("Mean gene z (22q11.21)")
ax.legend(loc="upper left", bbox_to_anchor=(0.06, 0.88), fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-9)
ax = mm_axes(fig, 126, 60, 42, 36)
hist_panel(ax, "restd", "−3")
ax.set_xlim(-8.1, 4.1)
ax.set_xlabel("Re-standardized score")
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------- D: AUC of 22q11.21 against every other cytoband
ax = mm_axes(fig, 36, 10, 62, 32)
ylab = []
for i, (coh, lab, prim, alt) in enumerate(COH):
    y = len(COH) - 1 - i
    b = B[(B.cohort == coh) & (B.norm == prim)].auc.values
    lo, hi = np.percentile(b, [5, 95])
    ax.plot([b.min(), b.max()], [y, y], color=GREY, lw=0.6, solid_capstyle="butt")
    ax.add_patch(Rectangle((lo, y - 0.17), hi - lo, 0.34, fc=PAL["light"], ec=GREY, lw=0.5))
    ax.plot([np.median(b)], [y], marker="|", color=PAL["ink2"], ms=5, mew=0.8)
    p = C[(C.cohort == coh) & (C.norm == prim)].auc.iloc[0]
    a = C[(C.cohort == coh) & (C.norm == alt)].auc.iloc[0]
    ax.plot([a], [y + 0.0], marker="o", ms=4.2, mfc="white", mec=MAG, mew=0.8, ls="none", zorder=3)
    ax.plot([p], [y], marker="o", ms=4.2, color=MAG, ls="none", zorder=4)
    ylab.append(lab)
ax.set_yticks(range(len(COH)))
ax.set_yticklabels(ylab[::-1])
ax.set_ylim(-0.6, len(COH) - 0.4)
ax.set_xlim(0, 1.03)
ax.set_xlabel("AUC, carriers against non-carriers")
style_axes(ax)
ax.tick_params(axis="y", length=0)
ax.plot([], [], marker="o", color=MAG, ls="none", ms=4, label="22q11.21, primary")
ax.plot([], [], marker="o", mfc="white", mec=MAG, ls="none", ms=4, label="22q11.21, other setting")
ax.add_patch(Rectangle((0, 0), 0, 0, fc=PAL["light"], ec=GREY, lw=0.5, label="other bands (5th to 95th percentile)"))
ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), fontsize=6, ncol=2, columnspacing=0.8)
panel_letter(fig, ax, "D", dx_mm=-33)

# ---------------- E: carriers called at the two thresholds
ax = mm_axes(fig, 118, 10, 50, 32)
for i, (coh, lab, prim, alt) in enumerate(COH):
    y = len(COH) - 1 - i
    r = C[(C.cohort == coh) & (C.norm == prim)].iloc[0]
    n = int(r.n_del)
    for k, off, col in ((int(r.del_rescaled), 0.19, MAG), (int(r.del_primary), -0.19, GREY)):
        ax.barh(y + off, 100 * k / n, height=0.34, color=col, lw=0)
        ax.text(100 * k / n + 2, y + off, f"{k}/{n}", va="center", ha="left", fontsize=6)
    if coh.startswith("GSE184790"):
        # sensitivity required by the success criterion for this cohort (at least 70% of carriers called)
        ax.plot([70, 70], [y - 0.42, y + 0.42], color=INK, lw=0.6, ls=(0, (2, 1.5)), zorder=5)
        ax.text(72, y - 0.19, "required", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(COH)))
ax.set_yticklabels([""] * len(COH))
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(COH) - 0.4)
ax.set_xlim(0, 118)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("Carriers called (%)")
style_axes(ax)
ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=MAG, lw=0, label="exploratory threshold"),
                   Rectangle((0, 0), 1, 1, fc=GREY, lw=0, label="primary threshold")],
          loc="lower left", bbox_to_anchor=(-0.02, 1.0), fontsize=6, ncol=1)
panel_letter(fig, ax, "E", dx_mm=-6)

audit_text(fig)
FIG.mkdir(exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
