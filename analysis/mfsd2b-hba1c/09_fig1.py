#!/usr/bin/env python3
"""Figure 1: in MVP African-ancestry participants the haplotype lowers HbA1c, leaves glucose unchanged, and carriers
have fewer type 2 diabetes codes. Reads results/lookups.tsv and results/tests.json only."""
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
MVP = "MVP African ancestry"


def g(trait, variant, cohort=MVP):
    m = L[(L.cohort == cohort) & (L.trait == trait) & (L.variant == variant)]
    assert len(m) == 1, (cohort, trait, variant)
    return m.iloc[0]


HAP, HAPC = "rs145091408", PAL["blue"]
CTRL = [("rs7903146", f"{gene('TCF7L2')} T", PAL["magenta"], "o"), ("rs10830963", f"{gene('MTNR1B')} G", PAL["violet"], "o"),
        ("rs334", "HbS (A)", PAL["sage"], "s"), (HAP, "Haplotype G", HAPC, "D")]

fig = new_figure(height_mm=55)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 6, 10, 38, 39)
x = np.linspace(4.6, 8.4, 400)
sd = 0.55
for mu, col, lab, ls in ((6.0, PAL["mid"], "Non-carriers", "-"), (5.72, HAPC, "Carriers", "-")):
    y = stats.norm.pdf(x, mu, sd)
    ax.plot(x, y, color=col, lw=1.0, ls=ls)
    ax.fill_between(x[x >= 6.5], 0, y[x >= 6.5], color=col, alpha=0.25, lw=0)
ax.axvline(6.5, color=INK, lw=0.6, ls=(0, (3, 2)))
ax.text(6.58, 0.76, "6.5%\nthreshold", fontsize=6, va="top", ha="left")
ax.plot([7.05, 7.35], [0.47, 0.47], color=PAL["mid"], lw=1.0)
ax.text(7.42, 0.47, "Non-carriers", fontsize=6, ha="left", va="center")
ax.plot([7.05, 7.35], [0.38, 0.38], color=HAPC, lw=1.0)
ax.text(7.42, 0.38, "Carriers", fontsize=6, ha="left", va="center")
ax.set_xlim(4.6, 8.4)
ax.set_ylim(0, 0.85)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("HbA1c (%) at equal glucose")
style_axes(ax)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "A", dx_mm=-5)

# ---------------------------------------------------------------- B: forest of MVP effects of the G allele
ax = mm_axes(fig, 72, 10, 28, 39)
traits = [("HbA1c", "HbA1c"), ("glucose", "Glucose"), ("RBC", "Red-cell count"), ("hemoglobin", "Hemoglobin"),
          ("hematocrit", "Hematocrit"), ("MCH", "MCH"), ("MCHC", "MCHC"), ("RDW", "RDW"),
          ("T2D_250.2", "Type 2 diabetes"), ("T2D_eye_250.23", "T2D with eye disease")]
ys = []
for i, (t, lab) in enumerate(traits):
    yv = -i - (0.6 if i >= 8 else 0)
    r = g(t, HAP)
    col = HAPC if t in ("HbA1c", "T2D_250.2") else (PAL["ink2"] if t != "glucose" else PAL["magenta"])
    ax.plot([r.ci_lo, r.ci_hi], [yv, yv], color=col, lw=0.8)
    ax.plot(r.beta, yv, "o" if i < 8 else "s", ms=3, color=col, mec="none")
    ys.append((yv, lab))
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.axhline(-7.8, color=PAL["light"], lw=0.5)
ax.set_yticks([y for y, _ in ys])
ax.set_yticklabels([lab for _, lab in ys])
ax.set_ylim(-10.1, 0.6)
ax.set_xlim(-0.17, 0.12)
ax.set_xticks([-0.15, -0.1, -0.05, 0, 0.05, 0.1])
ax.set_xticklabels(["−0.15", "", "−0.05", "0", "", "0.1"])
ax.set_xlabel("Effect of G (SD; log OR)")
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-25)

# ---------------------------------------------------------------- C: glucose against HbA1c
ax = mm_axes(fig, 112, 10, 25, 39)
for v, lab, col, mk in CTRL:
    h, gl = g("HbA1c", v), g("glucose", v)
    ax.errorbar(h.beta, gl.beta, xerr=1.96 * h.se, yerr=1.96 * gl.se, fmt=mk, ms=3.2, color=col, mec="none",
                elinewidth=0.7, capsize=0)
lim = np.array([-0.25, 0.15])
ax.plot(lim, lim, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlim(-0.25, 0.15)
ax.set_ylim(-0.08, 0.14)
ax.set_xticks([-0.2, -0.1, 0, 0.1])
ax.set_xticklabels(["−0.2", "−0.1", "0", "0.1"])
ax.set_yticks([-0.05, 0, 0.05, 0.1])
ax.set_yticklabels(["−0.05", "0", "0.05", "0.1"])
ax.set_xlabel("HbA1c effect (SD)")
ax.set_ylabel("Glucose effect (SD)")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: T2D codes against HbA1c, with threshold curve
ax = mm_axes(fig, 147, 10, 24, 39)
curve = np.array(T["threshold_curve"])
ax.plot(curve[:, 0], curve[:, 1], color=PAL["ink2"], lw=0.7, ls=(0, (3, 2)), zorder=0)
for v, lab, col, mk in CTRL:
    h, d = g("HbA1c", v), g("T2D_250.2", v)
    ax.errorbar(h.beta, d.beta, xerr=1.96 * h.se, yerr=1.96 * d.se, fmt=mk, ms=3.2, color=col, mec="none",
                elinewidth=0.7, capsize=0, label=lab)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlim(-0.25, 0.15)
ax.set_ylim(-0.42, 0.3)
ax.set_xticks([-0.2, -0.1, 0, 0.1])
ax.set_xticklabels(["−0.2", "−0.1", "0", "0.1"])
ax.set_yticks([-0.4, -0.2, 0, 0.2])
ax.set_yticklabels(["−0.4", "−0.2", "0", "0.2"])
ax.set_xlabel("HbA1c effect (SD)")
ax.set_ylabel("Type 2 diabetes (log OR)")
style_axes(ax)
ax.legend(loc="upper left", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "mfsd2b-hba1c"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
