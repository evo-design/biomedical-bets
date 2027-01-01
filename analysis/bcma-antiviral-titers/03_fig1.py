"""Figure 1 for bcma-antiviral-titers: BCMA CAR-T removes only about a third of pre-existing seroprotection
at 6 months, with high-margin titers resisting clearance.

Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to
site/assets/figures/bcma-antiviral-titers/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "bcma-antiviral-titers" / "fig1.png"

C_BCMA = PAL["magenta"]
C_BCMA_L = PAL["magenta_light"]
C_CD19 = PAL["blue"]
C_RET = PAL["mid2"]
C_RET_EDGE = PAL["ink2"]

loss = pd.read_csv(RES / "loss_summary.tsv", sep="\t")
loss = loss[loss["source"] == "FigS11a_l_no_vax"].copy()
pairs = pd.read_csv(RES / "pairs_baseline_protected.tsv", sep="\t")
p6 = pairs[pairs["tp"] == "6mo"].copy()
pt = pd.read_csv(RES / "patient_6mo.tsv", sep="\t")
pt_b = pt[pt["target"] == "BCMA"].copy()

fig = new_figure(height_mm=66)
rng = np.random.default_rng(7)

# ------------------------------------------------------------------ A: Seroprotection loss at 6mo and 1yr
axA = mm_axes(fig, 12, 13, 35, 44)
style_axes(axA, grid=True)

cats = [
    ("6 mo\nall", "6mo", "all11"),
    ("6 mo\nviral", "6mo", "viral8"),
    ("1 yr\nall", "1yr", "all11"),
    ("1 yr\nviral", "1yr", "viral8"),
]
w = 0.34
xs = np.arange(len(cats))
for idx, (_, tp, sub) in enumerate(cats):
    rb = loss[(loss["target"] == "BCMA") & (loss["tp"] == tp) & (loss["subset"] == sub)].iloc[0]
    rc = loss[(loss["target"] == "CD19/20") & (loss["tp"] == tp) & (loss["subset"] == sub)].iloc[0]
    for r, dx, col in ((rb, -w / 2, C_BCMA), (rc, w / 2, C_CD19)):
        y = r["loss_prop"] * 100
        lo = (r["loss_prop"] - r["wilson_lo"]) * 100
        hi = (r["wilson_hi"] - r["loss_prop"]) * 100
        axA.bar(idx + dx, y, width=w * 0.9, color=col, edgecolor=PAL["ink"], linewidth=0.4, zorder=3)
        axA.errorbar(idx + dx, y, yerr=[[lo], [hi]], fmt="none", ecolor=PAL["ink"], elinewidth=0.6, capsize=1.5, capthick=0.5, zorder=4)

axA.set_xticks(xs)
axA.set_xticklabels([c[0] for c in cats])
axA.set_xlim(-0.6, len(cats) - 0.4)
axA.set_ylim(0, 68)
axA.set_yticks([0, 20, 40, 60])
axA.set_ylabel("Protected pairs lost (%)")
axA.legend(
    handles=[
        Patch(facecolor=C_BCMA, edgecolor=PAL["ink"], lw=0.4, label="BCMA CAR-T"),
        Patch(facecolor=C_CD19, edgecolor=PAL["ink"], lw=0.4, label="CD19/CD20 CAR-T"),
    ],
    loc="upper left", bbox_to_anchor=(0.0, 1.03),
)
panel_letter(fig, axA, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: 6-month titer fold-change distribution
axB = mm_axes(fig, 58, 13, 29, 44)
style_axes(axB)

b_fold = p6[p6["target"] == "BCMA"]["fold"].to_numpy(dtype=float)
c_fold = p6[p6["target"] == "CD19/20"]["fold"].to_numpy(dtype=float)
for vals in (b_fold, c_fold):  # every ratio must lie inside the axis limits set below (0.003 to 75)
    if vals.min() <= 0.003 or vals.max() >= 75:
        raise RuntimeError(f"fold change outside panel B limits: {vals.min()} to {vals.max()}")

for i, (vals, col, jit) in enumerate([
    (b_fold, C_BCMA, 0.16),
    (c_fold, C_CD19, 0.17),
]):
    x = i + rng.uniform(-jit, jit, len(vals))
    axB.scatter(x, vals, s=4.5 if i == 0 else 2.0, color=col, alpha=0.72 if i == 0 else 0.42,
                edgecolor="none", rasterized=(i == 1), zorder=2)
    q25, med, q75 = np.percentile(vals, [25, 50, 75])
    axB.plot([i, i], [q25, q75], color=PAL["ink"], lw=1.6, zorder=4)
    axB.plot([i - 0.20, i + 0.20], [med, med], color=PAL["ink"], lw=1.0, zorder=5)

axB.axhline(1.0, color=PAL["ink2"], lw=0.5, zorder=1)
axB.axhline(0.1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axB.axhline(1.0 / 40.0, color=PAL["ink2"], lw=0.5, ls=(0, (1, 2)), zorder=1)
axB.text(1.76, 0.108, "10-fold", fontsize=6, ha="right", va="bottom")
axB.text(1.76, 0.027, "40-fold", fontsize=6, ha="right", va="bottom")

axB.set_yscale("log")
axB.set_ylim(0.003, 75)
axB.set_yticks([0.01, 0.1, 1, 10])
axB.set_yticklabels(["0.01", "0.1", "1", "10"])
axB.set_xlim(-0.48, 1.78)
axB.set_xticks([0, 1])
axB.set_xticklabels(["BCMA", "CD19/CD20"])
axB.set_ylabel("6-month / baseline titer")
panel_letter(fig, axB, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: Patient-level outcomes (20 BCMA recipients)
axC = mm_axes(fig, 98, 13, 29, 44)
style_axes(axC)

# Rank 1 (highest loss) at top to rank 20 (zero loss, fewest pairs) at bottom so lower-right is clear for legend
pt_s = pt_b.sort_values(["frac_lost", "n_lost", "n_baseline_protected"], ascending=[False, False, False]).reset_index(drop=True)
ys = np.arange(len(pt_s))
axC.barh(ys, pt_s["n_lost"], height=0.72, color=C_BCMA, edgecolor=PAL["ink"], linewidth=0.3, zorder=3)
axC.barh(ys, pt_s["n_retained"], left=pt_s["n_lost"], height=0.72, color=C_RET, edgecolor=PAL["ink"], linewidth=0.3, zorder=3)
axC.invert_yaxis()
axC.set_yticks([0, 4, 9, 14, 19])
axC.set_yticklabels(["1", "5", "10", "15", "20"])
axC.set_ylim(len(pt_s) - 0.3, -0.7)
axC.set_xlim(0, 10.2)
axC.set_xticks([0, 3, 6, 9])
axC.set_xlabel("Baseline-protected pathogens")
axC.set_ylabel("BCMA patient (rank)")
axC.legend(
    handles=[
        Patch(facecolor=C_BCMA, edgecolor=PAL["ink"], lw=0.3, label="Lost at 6 mo"),
        Patch(facecolor=C_RET, edgecolor=PAL["ink"], lw=0.3, label="Retained"),
    ],
    loc="lower right", bbox_to_anchor=(1.02, 0.01),
)
panel_letter(fig, axC, "C", dx_mm=-9)

# ------------------------------------------------------------------ D: Headroom vs fold change (BCMA 6mo)
axD = mm_axes(fig, 138, 13, 31, 44)
style_axes(axD)

b6_df = p6[p6["target"] == "BCMA"].copy()
hr_val = b6_df["headroom"].to_numpy(dtype=float)
fd_val = b6_df["fold"].to_numpy(dtype=float)
if hr_val.min() <= 0.85 or hr_val.max() >= 380 or fd_val.min() <= 0.003 or fd_val.max() >= 75:
    raise RuntimeError("headroom or fold change outside panel D limits (0.85 to 380, 0.003 to 75)")
lost_mask = b6_df["lost"].to_numpy(dtype=bool)
tet_mask = (b6_df["pathogen3"] == "Tetanus").to_numpy(dtype=bool)
if (lost_mask & tet_mask).any():
    raise RuntimeError("panel D draws anti-tetanus pairs as retained only")

x_line = np.logspace(0, 2.58, 200)
axD.plot(x_line, 1.0 / x_line, color=PAL["ink"], lw=0.65, ls=(0, (3, 2)), zorder=2)
axD.axhline(1.0, color=PAL["light"], lw=0.5, zorder=1)
axD.axvline(10.0, color=PAL["light"], lw=0.5, zorder=1)

axD.fill_between(x_line, 0.003, np.minimum(1.0 / x_line, 75.0), color=C_BCMA_L, alpha=0.22, zorder=0)

ret_other = ~lost_mask & ~tet_mask
axD.scatter(hr_val[ret_other], fd_val[ret_other], s=8, facecolor="white", edgecolor=C_RET_EDGE, linewidth=0.55, zorder=3)
axD.scatter(hr_val[tet_mask], fd_val[tet_mask], s=9, marker="^", facecolor="white", edgecolor=C_RET_EDGE,
            linewidth=0.55, zorder=3)
axD.scatter(hr_val[lost_mask], fd_val[lost_mask], s=9, color=C_BCMA, edgecolor="white", linewidth=0.25, zorder=4)

axD.text(1.12, 0.009, "Below cutoff", fontsize=6, ha="left", va="bottom")
axD.set_xscale("log")
axD.set_yscale("log")
axD.set_xlim(0.85, 380)
axD.set_ylim(0.003, 75)
axD.set_xticks([1, 10, 100])
axD.set_xticklabels(["1", "10", "100"])
axD.set_yticks([0.01, 0.1, 1, 10])
axD.set_yticklabels(["0.01", "0.1", "1", "10"])
axD.set_xlabel("Baseline titer / cutoff")
axD.set_ylabel("6-month / baseline titer")
axD.legend(
    handles=[
        Line2D([], [], marker="o", ls="", color=C_BCMA, ms=3.2, label="Lost"),
        Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=C_RET_EDGE, ms=3.2, label="Retained"),
        Line2D([], [], marker="^", ls="", markerfacecolor="white", markeredgecolor=C_RET_EDGE, ms=3.4,
               label="Tetanus"),
    ],
    loc="upper right", bbox_to_anchor=(1.02, 1.02),
)
panel_letter(fig, axD, "D", dx_mm=-10)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT.with_suffix(".png"), "and", SITE)
