#!/usr/bin/env python3
"""Figure 1: the GYPB-region allele raises HbA1c with little glucose change, shifts red-cell indices, and comes with
more type 2 diabetes codes in three biobanks. Reads results/lookups.tsv and results/tests.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
L = pd.read_csv(RES / "lookups.tsv", sep="\t")
T = json.loads((RES / "tests.json").read_text())
MVP, FG, PAN = "MVP European ancestry", "FinnGen", "UK Biobank European ancestry"
GYPB, LEAD, COL = "rs7679687", "rs13134327", PAL["magenta"]
CLS_COL = {"test": PAL["magenta"], "comparison": PAL["ink2"], "red cell": PAL["blue"], "iron": PAL["dusty"],
           "glycaemic": PAL["sage"]}


def g(cohort, trait, variant):
    m = L[(L.cohort == cohort) & (L.trait == trait) & (L.variant == variant)]
    assert len(m) == 1, (cohort, trait, variant)
    return m.iloc[0]


def ticks(ax, axis, vals, labels=None):
    lab = labels or [("−" + f"{abs(v):g}") if v < 0 else f"{v:g}" for v in vals]
    if axis == "x":
        ax.set_xticks(vals)
        ax.set_xticklabels(lab)
    else:
        ax.set_yticks(vals)
        ax.set_yticklabels(lab)


fig = new_figure(height_mm=60)
BOT, H = 11, 42

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 6, BOT, 32, H)
x = np.linspace(-3.4, 3.8, 400)
thr = 1.6
for mu, col in ((0.0, PAL["mid"]), (0.6, COL)):
    y = stats.norm.pdf(x, mu, 1)
    ax.plot(x, y, color=col, lw=1.0)
    ax.fill_between(x[x >= thr], 0, y[x >= thr], color=col, alpha=0.25, lw=0)
ax.axvline(thr, color=INK, lw=0.6, ls=(0, (3, 2)))
ax.text(thr + 0.1, 0.5, "6.5%", fontsize=6, va="top", ha="left")
ax.plot([-3.2, -2.8], [0.47, 0.47], color=PAL["mid"], lw=1.0)
ax.text(-2.7, 0.47, "Non-carriers", fontsize=6, ha="left", va="center")
ax.plot([-3.2, -2.8], [0.41, 0.41], color=COL, lw=1.0)
ax.text(-2.7, 0.41, "Carriers", fontsize=6, ha="left", va="center")
ax.set_xlim(-3.4, 3.8)
ax.set_ylim(0, 0.52)
ax.set_yticks([])
ax.set_xticks([])
ax.set_xlabel("HbA1c at equal glucose")
style_axes(ax)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "A", dx_mm=-5)

# ---------------------------------------------------------------- B: MVP effects of the allele and the published lead
ax = mm_axes(fig, 63, BOT, 26, H)
traits = [("HbA1c", "HbA1c", "q"), ("glucose", "Glucose", "q"), ("T2D_250.2", "Type 2 diabetes", "b"),
          ("T2D_eye_250.23", "With eye disease", "b"), ("MCH", "MCH", "r"), ("MCV", "MCV", "r"), ("RDW", "RDW", "r"),
          ("RBC", "Red-cell count", "r"), ("hemoglobin", "Hemoglobin", "r"), ("MCHC", "MCHC", "r")]
for i, (t, lab, kind) in enumerate(traits):
    col = COL if kind != "r" else PAL["blue"]
    for k, (v, mk, off) in enumerate(((GYPB, "o", 0.15), (LEAD, "s", -0.15))):
        r = g(MVP, t, v)
        ax.plot([r.ci_lo, r.ci_hi], [-i + off, -i + off], color=col, lw=0.8)
        ax.plot(r.beta, -i + off, mk, ms=2.8, color=col, mfc=col if k == 0 else "white", mew=0.7)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks([-i for i in range(len(traits))])
ax.set_yticklabels([lab for _, lab, _ in traits])
ax.set_ylim(-len(traits) + 0.4, 0.6)
ax.set_xlim(-0.065, 0.065)
ticks(ax, "x", [-0.05, -0.025, 0, 0.025, 0.05], ["−0.05", "", "0", "", "0.05"])
ax.set_xlabel("Effect per allele (SD or log OR)")
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-22)

# ---------------------------------------------------------------- C: MAGIC fasting glucose per unit HbA1c
ax = mm_axes(fig, 106, BOT, 22, H)
order = [(GYPB, "rs7679687"), (LEAD, "rs13134327"), ("rs113373052", gene("FN3K")), ("rs17476364", gene("HK1")),
         ("rs857691", gene("SPTA1")), ("rs4737009", gene("ANK1")), ("rs855791", gene("TMPRSS6")),
         ("rs1800562", gene("HFE")), ("rs7903146", gene("TCF7L2")), ("rs4607517", gene("GCK")),
         ("rs10830963", gene("MTNR1B"))]
mag = T["magic_fg_per_hba1c"]
for i, (v, lab) in enumerate(order):
    cls = L[L.variant == v].cls.iloc[0]
    col = CLS_COL[cls]
    m = mag[v]
    ax.plot(m["ci"], [-i, -i], color=col, lw=0.8)
    ax.plot(m["ratio"], -i, "o" if v != LEAD else "s", ms=2.8, color=col, mfc=col if v != LEAD else "white", mew=0.7)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks([-i for i in range(len(order))])
ax.set_yticklabels([lab for _, lab in order])
ax.set_ylim(-len(order) + 0.4, 0.6)
ax.set_xlim(-0.6, 4.7)
ticks(ax, "x", [0, 1, 2, 3, 4])
ax.set_xlabel("Fasting glucose per HbA1c")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-20)

# ---------------------------------------------------------------- D: type 2 diabetes codes in three biobanks
ax = mm_axes(fig, 147, BOT, 22, H)
rows = [(MVP, "T2D_250.2", "MVP"), (FG, "T2D", "FinnGen"), (PAN, "T2D_250.2", "UK Biobank")]
for i, (c, t, lab) in enumerate(rows):
    for k, (v, mk, off) in enumerate(((GYPB, "o", 0.12), (LEAD, "s", -0.12))):
        r = g(c, t, v)
        ax.plot([r.ci_lo, r.ci_hi], [-i + off, -i + off], color=COL, lw=0.8)
        ax.plot(r.beta, -i + off, mk, ms=2.8, color=COL, mfc=COL if k == 0 else "white", mew=0.7)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks([-i for i in range(len(rows))])
ax.set_yticklabels([lab for _, _, lab in rows])
ax.set_ylim(-len(rows) + 0.4, 0.6)
ax.set_xlim(-0.01, 0.065)
ticks(ax, "x", [0, 0.02, 0.04, 0.06])
ax.set_xlabel("T2D log OR per allele")
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-15)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "gypb-hba1c"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
