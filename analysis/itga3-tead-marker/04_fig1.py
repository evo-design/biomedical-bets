#!/usr/bin/env python3
"""Figure 1: low ITGA3 RNA marks cell lines that resist IAG933 and do not need TEAD1.

Reads results/ (step 02) and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to
site/assets/figures/itga3-tead-marker/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "itga3-tead-marker"
NUM = json.loads((HERE / "numbers.json").read_text())["02_analysis"]
SENS = PAL["blue"]
RESIST = PAL["mid"]
DEP = PAL["magenta"]
ADH = PAL["sage"]
GUIDE = dict(color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0)

iag = pd.read_csv(RES / "iag933_matched.tsv", sep="\t")
qt = pd.read_csv(RES / "iag933_quartiles.tsv", sep="\t")
hold = pd.read_csv(RES / "crispr_holdout.tsv", sep="\t", index_col=0)

fig = new_figure(height_mm=62)

# ---------------------------------------------------------------- (A) IAG933 GI50 against ITGA3 RNA
ax = mm_axes(fig, 11, 11, 40, 46)
style_axes(ax)
rng = np.random.default_rng(3)
y = np.log10(iag.GI50.values)
at = iag.ceiling.values == 1
yj = y.copy()
yj[at] = np.log10(30) + 0.10 + rng.uniform(-0.07, 0.07, at.sum())
blood = iag.blood.values == 1
for sel, fc, ec in ((~at & ~blood, SENS, SENS), (at & ~blood, RESIST, RESIST), (at & blood, "white", PAL["ink2"])):
    ax.scatter(iag.ITGA3.values[sel], yj[sel], s=5, facecolor=fc, edgecolor=ec, lw=0.4, zorder=2)
for v in qt[(qt.set == "all") & (qt.quartile > 1)].itga3_min:
    ax.axvline(v, **GUIDE)
ax.set_yticks([-2, -1, 0, 1, np.log10(30) + 0.10])
ax.set_yticklabels(["0.01", "0.1", "1", "10", "\u226530"])
ax.set_ylim(-2.25, 1.72)
ax.set_xlim(-0.2, 10.6)
ax.set_xlabel(f"{gene('ITGA3')} RNA, log2(TPM + 1)")
ax.set_ylabel("IAG933 GI50 (\u00b5M)")
h = [Line2D([], [], marker="o", ls="", ms=2.6, color=SENS, mew=0, label="Inhibited"),
     Line2D([], [], marker="o", ls="", ms=2.6, color=RESIST, mew=0, label="Not inhibited, solid"),
     Line2D([], [], marker="o", ls="", ms=2.6, mfc="white", mec=PAL["ink2"], mew=0.5, label="Not inhibited, blood")]
ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.02, -0.02), handletextpad=0.1)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- (B) share at the ceiling by ITGA3 quartile
ax = mm_axes(fig, 62, 11, 30, 46)
style_axes(ax)
w = 0.38
for j, (setname, col) in enumerate((("all", PAL["ink2"]), ("solid", PAL["violet_mid"]))):
    t = qt[qt.set == setname].sort_values("quartile")
    xs = t.quartile.values + (j - 0.5) * w
    frac = t.n_ceiling.values / t.n.values
    ax.bar(xs, 100 * frac, width=w * 0.92, color=col, lw=0, zorder=2)
    for x_, f_, k_, n_ in zip(xs, frac, t.n_ceiling.values, t.n.values):
        ax.text(x_, 100 * f_ + 1.5, f"{k_}", ha="center", va="bottom", fontsize=5)
ax.set_xticks([1, 2, 3, 4])
ax.set_xticklabels(["1\nlow", "2", "3", "4\nhigh"])
ax.set_xlabel(f"{gene('ITGA3')} quartile")
ax.set_ylabel("Lines not inhibited (%)")
ax.set_ylim(0, 100)
ax.set_xlim(0.45, 4.55)
h = [Line2D([], [], marker="s", ls="", ms=3.2, color=PAL["ink2"], mew=0, label="All lines"),
     Line2D([], [], marker="s", ls="", ms=3.2, color=PAL["violet_mid"], mew=0, label="Solid tumors")]
ax.legend(handles=h, loc="upper right", bbox_to_anchor=(1.04, 1.04), handletextpad=0.1)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- (C) TEAD1 knockout effect in held-out donors
ax = mm_axes(fig, 104, 11, 34, 46)
style_axes(ax)
dep = hold.TEAD1_ko.values <= -0.5
ax.scatter(hold.ITGA3.values[~dep], hold.TEAD1_ko.values[~dep], s=4, color=PAL["mid"], lw=0, zorder=2)
ax.scatter(hold.ITGA3.values[dep], hold.TEAD1_ko.values[dep], s=6, color=DEP, lw=0, zorder=3)
ax.axhline(-0.5, **GUIDE)
ax.axvline(NUM["crispr_cut_lo"], **GUIDE)
ax.axvline(NUM["crispr_cut_hi"], **GUIDE)
ax.set_xlim(-0.2, 10.6)
ax.set_xticks([0, 2, 4, 6, 8, 10])
ax.set_ylim(-1.55, 0.55)
ax.set_yticks([-1.5, -1.0, -0.5, 0.0, 0.5])
ax.set_xlabel(f"{gene('ITGA3')} RNA, log2(TPM + 1)")
ax.set_ylabel(f"{gene('TEAD1')} knockout effect")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- (D) which knockouts ITGA3 RNA tracks (held-out donors)
ax = mm_axes(fig, 153, 11, 17, 46)
style_axes(ax)
kp = pd.read_csv(RES / "crispr_ko_panel.tsv", sep="\t")
kp = kp[kp.set == "holdout"].set_index("knockout")
kos = ["ILK", "TLN1", "VCL", "PTK2", "WWTR1", "TEAD1", "YAP1", "TEAD3", "TEAD2", "TEAD4", "ITGA3", "ITGB1"]
sub = kp.loc[kos]
yy = np.arange(len(kos))[::-1]
cat = {"ILK": ADH, "TLN1": ADH, "VCL": ADH, "PTK2": ADH, "WWTR1": DEP, "TEAD1": DEP}
col = [cat.get(k, PAL["ink2"]) for k in kos]
ax.hlines(yy, sub.lo, sub.hi, color=col, lw=0.8, zorder=2)
ax.scatter(sub.rho, yy, s=8, color=col, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(yy)
ax.set_yticklabels([gene(k) for k in kos], fontsize=5.5)
ax.tick_params(axis="y", length=1.5, pad=1)
ax.set_ylim(-0.7, len(kos) - 0.3)
ax.set_xlim(-0.52, 0.2)
ax.set_xticks([-0.4, -0.2, 0])
ax.set_xticklabels(["\u22120.4", "\u22120.2", "0"])
ax.set_xlabel("Partial \u03c1")
panel_letter(fig, ax, "D", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig1.png")
print("wrote", out)
