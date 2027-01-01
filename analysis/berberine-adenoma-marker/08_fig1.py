"""Figure 1: in the published figures the markers separate recurrence about as well under placebo as under berberine.

(A, B) Digitized NNMT and DNMT1 staining per adenoma by arm and outcome (paired values from the scatter panels).
(C) Recurrent-minus-non-recurrent difference in each arm, with 95% Welch intervals.
(D) Between-arm difference of those differences, with 95% intervals.
(E) Ratio of recurrence odds ratios (berberine over placebo) from case-control logistic models.
(F) Simulated power of a new study against adenomas stained per arm.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies fig1.png to the site folder.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import PAL, INK, audit_text, mm_axes, new_figure, panel_letter, save, style_axes, gene  # noqa: E402
from common import FIG, RES, SITE  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
S = json.load(open(RES / "stats.json"))
ad = pd.read_csv(RES / "digitized_adenomas.tsv", sep="\t")
ad["score"] = ad.DNMT1 - ad.NNMT
pw = pd.read_csv(RES / "power.tsv", sep="\t")
I = S["interaction"]

COL = {"berberine": PAL["blue"], "placebo": PAL["magenta"]}
LIGHT = {"berberine": PAL["blue_light"], "placebo": PAL["magenta_light"]}
rng = np.random.default_rng(7)

fig = new_figure(height_mm=104)
GY = 10.5      # bottom margin
H = 34.0       # panel height
ROW2 = GY
ROW1 = GY + H + 18.0
axA = mm_axes(fig, 13.0, ROW1, 40.0, H)
axB = mm_axes(fig, 67.0, ROW1, 40.0, H)
axC = mm_axes(fig, 127.0, ROW1, 42.0, H)
axD = mm_axes(fig, 24.0, ROW2, 36.0, H)
axE = mm_axes(fig, 87.0, ROW2, 33.0, H)
axF = mm_axes(fig, 129.0, ROW2, 40.0, H)


def strip(ax, mk, ylab):
    style_axes(ax)
    pos = {("berberine", 0): 0, ("berberine", 1): 1, ("placebo", 0): 2.4, ("placebo", 1): 3.4}
    for (arm, rec), x in pos.items():
        v = ad[(ad.arm == arm) & (ad.rec == rec)][mk].values
        xs = x + rng.uniform(-0.18, 0.18, len(v))
        ax.scatter(xs, v, s=7, lw=0.5, zorder=3, facecolor=COL[arm] if rec else "white", edgecolor=COL[arm])
        ax.plot([x - 0.3, x + 0.3], [v.mean()] * 2, color=INK, lw=0.9, zorder=4)
    ax.set_xticks(list(pos.values()))
    ax.set_xticklabels(["Non-rec", "Rec", "Non-rec", "Rec"])
    ax.set_xlim(-0.6, 4.0)
    ax.set_ylim(-0.05, 2.0)
    ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
    ax.set_ylabel(ylab)
    for x, t in ((0.5, "Berberine"), (2.9, "Placebo")):
        ax.text(x, -0.13, t, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7)


strip(axA, "NNMT", "NNMT staining (relative)")
strip(axB, "DNMT1", "DNMT1 staining (relative)")

# (C) per-arm recurrent-minus-non-recurrent differences
style_axes(axC)
labels = [("NNMT", "NNMT"), ("DNMT1", "DNMT1"), ("score", "DNMT1 − NNMT")]
for i, (mk, lab) in enumerate(labels):
    for j, arm in enumerate(("berberine", "placebo")):
        r_ = ad[(ad.arm == arm) & (ad.rec == 1)][mk].values
        n_ = ad[(ad.arm == arm) & (ad.rec == 0)][mk].values
        d = r_.mean() - n_.mean()
        v1, v2 = r_.var(ddof=1) / len(r_), n_.var(ddof=1) / len(n_)
        df = (v1 + v2) ** 2 / (v1 ** 2 / (len(r_) - 1) + v2 ** 2 / (len(n_) - 1))
        h = stats.t.ppf(0.975, df) * np.sqrt(v1 + v2)
        y = i + (0.16 if j == 0 else -0.16)
        axC.plot([d - h, d + h], [y, y], color=COL[arm], lw=0.9)
        axC.scatter([d], [y], s=14, color=COL[arm], zorder=3, lw=0)
axC.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
axC.set_yticks(range(3))
axC.set_yticklabels([l for _, l in labels])
axC.invert_yaxis()
axC.set_ylim(2.6, -0.6)
axC.set_xlim(-1.05, 0.75)
axC.set_xlabel("Recurrent − non-recurrent")
axC.scatter([], [], s=14, color=COL["berberine"], label="Berberine")
axC.scatter([], [], s=14, color=COL["placebo"], label="Placebo")
axC.legend(loc="lower right", handletextpad=0.2)

# (D) between-arm difference of differences
style_axes(axD)
for i, (mk, lab) in enumerate(labels):
    x = I[mk]
    axD.plot([x["lo"], x["hi"]], [i, i], color=PAL["violet"], lw=0.9)
    axD.scatter([x["did"]], [i], s=14, color=PAL["violet"], zorder=3, lw=0)
axD.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
axD.set_yticks(range(3))
axD.set_yticklabels([l for _, l in labels])
axD.set_ylim(2.6, -0.6)
axD.set_xlim(-0.8, 0.8)
axD.set_xlabel("Berberine − placebo\ndifference")

# (E) ratio of odds ratios
style_axes(axE)
rows = [("NNMT", "NNMT"), ("DNMT1", "DNMT1"), ("score", "DNMT1 − NNMT"), ("quadrant", "Low/high quadrant")]
for i, (k, lab) in enumerate(rows):
    x = I[k]
    axE.plot([x["ror_lo"], x["ror_hi"]], [i, i], color=PAL["violet"], lw=0.9)
    axE.scatter([x["ror"]], [i], s=14, color=PAL["violet"], zorder=3, lw=0)
axE.axvline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
axE.set_xscale("log")
axE.set_xlim(0.01, 10)
axE.set_xticks([0.01, 0.1, 1, 10])
axE.set_xticklabels(["0.01", "0.1", "1", "10"])
axE.xaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
axE.set_yticks(range(len(rows)))
axE.set_yticklabels([l for _, l in rows])
axE.set_ylim(len(rows) - 0.4, -0.6)
axE.set_xlabel("Ratio of odds ratios")

# (F) power (between-arm tests, so not drawn in the arm colors)
style_axes(axF, grid=True)
axF.plot(pw.per_arm, 100 * pw.power_dnmt1_logistic, color=PAL["violet"], lw=1.0, marker="o", ms=2.2,
         label="DNMT1 interaction")
axF.plot(pw.per_arm, 100 * pw.power_joint, color=PAL["sage"], lw=1.0, marker="o", ms=2.2, label="Joint test")
axF.axhline(80, color=PAL["mid"], lw=0.5, ls="--")
axF.axvspan(N["power"]["published_berberine"], N["power"]["published_placebo"], color=PAL["light"], lw=0, zorder=0)
axF.set_xlim(0, 205)
axF.set_ylim(0, 100)
axF.set_xticks([0, 50, 100, 150, 200])
axF.set_xlabel("Adenomas stained per arm")
axF.set_ylabel("Power (%)")
axF.legend(loc="lower right")

for ax, L in ((axA, "A"), (axB, "B"), (axC, "C"), (axD, "D"), (axE, "E"), (axF, "F")):
    dx = {"C": -22.0, "D": -21.5, "E": -26.0}.get(L, -11.0)
    panel_letter(fig, ax, L, dx_mm=dx)
audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
