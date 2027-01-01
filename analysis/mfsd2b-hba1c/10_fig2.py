#!/usr/bin/env python3
"""Figure 2: the fewer diabetes codes are not explained by glucose, and the HbA1c drop and the glucose null hold in
other cohorts and for other tags of the haplotype. Reads results/lookups.tsv and results/tests.json only."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
L = pd.read_csv(RES / "lookups.tsv", sep="\t")
T = json.loads((RES / "tests.json").read_text())
MVP, AA, UG, PAN = "MVP African ancestry", "MAGIC African American", "MAGIC Uganda", "UK Biobank African ancestry"
HAP, HAPC = "rs145091408", PAL["blue"]


def g(cohort, trait, variant):
    m = L[(L.cohort == cohort) & (L.trait == trait) & (L.variant == variant)]
    assert len(m) == 1, (cohort, trait, variant)
    return m.iloc[0]


def forest(ax, items, xlim, xticks, xlabel):
    """items: list of (label, beta, lo, hi, colour, marker, filled)."""
    for i, (lab, b, lo, hi, col, mk, filled) in enumerate(items):
        y = -i
        if lo is not None:
            ax.plot([lo, hi], [y, y], color=col, lw=0.8)
        ax.plot(b, y, mk, ms=3.2, color=col, mfc=col if filled else "white", mew=0.8)
    ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
    ax.set_yticks([-i for i in range(len(items))])
    ax.set_yticklabels([it[0] for it in items])
    ax.set_ylim(-len(items) + 0.4, 0.6)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xticklabels([("−" + f"{abs(t):g}") if t < 0 else f"{t:g}" for t in xticks])
    ax.set_xlabel(xlabel)
    style_axes(ax)


fig = new_figure(height_mm=46)
W = 22

# ---------------------------------------------------------------- A: glucose needed to explain the T2D codes
ax = mm_axes(fig, 19, 10, 24, 31)
G = g(MVP, "glucose", HAP)
imp, ise = T["implied_glucose_if_glycaemic"], T["implied_glucose_se"]
items = [("Observed", G.beta, G.ci_lo, G.ci_hi, HAPC, "D", True),
         (f"If like {gene('TCF7L2')}", imp["rs7903146"], imp["rs7903146"] - 1.96 * ise["rs7903146"],
          imp["rs7903146"] + 1.96 * ise["rs7903146"], PAL["magenta"], "o", False),
         (f"If like {gene('MTNR1B')}", imp["rs10830963"], imp["rs10830963"] - 1.96 * ise["rs10830963"],
          imp["rs10830963"] + 1.96 * ise["rs10830963"], PAL["violet"], "o", False)]
forest(ax, items, (-0.11, 0.035), [-0.1, -0.05, 0], "Glucose effect of G (SD)")
panel_letter(fig, ax, "A", dx_mm=-17)

# ---------------------------------------------------------------- B: MAGIC HbA1c (% units)
ax = mm_axes(fig, 63, 10, 24, 31)
ivw = T["magic_ivw_hba1c"]
a, u = g(AA, "HbA1c", HAP), g(UG, "HbA1c", HAP)
g6, hs = g(AA, "HbA1c", "rs1050828"), g(AA, "HbA1c", "rs334")
items = [("African American", a.beta, a.ci_lo, a.ci_hi, HAPC, "D", True),
         ("Uganda", u.beta, u.ci_lo, u.ci_hi, HAPC, "D", True),
         ("Pooled", ivw["beta"], ivw["beta"] - 1.96 * ivw["se"], ivw["beta"] + 1.96 * ivw["se"], HAPC, "D", False),
         ("HbS A (AA)", hs.beta, hs.ci_lo, hs.ci_hi, PAL["sage"], "s", True),
         ("G6PD T (AA)", g6.beta, g6.ci_lo, g6.ci_hi, PAL["sage"], "s", True)]
forest(ax, items, (-0.36, 0.05), [-0.3, -0.2, -0.1, 0], "HbA1c effect (%)")
panel_letter(fig, ax, "B", dx_mm=-19)

# ---------------------------------------------------------------- C: MAGIC African-American fasting glucose
ax = mm_axes(fig, 106, 10, 23, 31)
f, tc, mt = g(AA, "fasting_glucose", HAP), g(AA, "fasting_glucose", "rs7903146"), g(AA, "fasting_glucose", "rs10830963")
items = [("Haplotype G", f.beta, f.ci_lo, f.ci_hi, HAPC, "D", True),
         (f"{gene('TCF7L2')} T", tc.beta, tc.ci_lo, tc.ci_hi, PAL["magenta"], "o", True),
         (f"{gene('MTNR1B')} G", mt.beta, mt.ci_lo, mt.ci_hi, PAL["violet"], "o", True)]
forest(ax, items, (-0.03, 0.14), [0, 0.05, 0.1], "Fasting glucose (mmol/L)")
panel_letter(fig, ax, "C", dx_mm=-17)

# ---------------------------------------------------------------- D: haplotype tags in MVP
ax = mm_axes(fig, 143, 10, 26, 31)
tags = [("rs145091408", "G"), ("rs11887523", "A"), ("rs114686503", "C")]
cols = {"HbA1c": HAPC, "glucose": PAL["magenta"], "T2D_250.2": PAL["ink2"]}
labs = []
y = 0
for t, tl in (("HbA1c", "HbA1c"), ("glucose", "Glucose"), ("T2D_250.2", "T2D")):
    for k, (v, al) in enumerate(tags):
        r = g(MVP, t, v)
        ax.plot([r.ci_lo, r.ci_hi], [y, y], color=cols[t], lw=0.8)
        ax.plot(r.beta, y, ["D", "o", "s"][k], ms=2.8, color=cols[t], mec="none")
        y -= 1
    y -= 0.6
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks([-1, -4.6, -8.2])
ax.set_yticklabels(["HbA1c", "Glucose", "T2D"])
ax.set_ylim(-9.9, 0.7)
ax.set_xlim(-0.17, 0.04)
ax.set_xticks([-0.15, -0.1, -0.05, 0])
ax.set_xticklabels(["−0.15", "−0.1", "−0.05", "0"])
ax.set_xlabel("Effect (SD; log OR)")
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-12)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig2"))
site = REPO / "site" / "assets" / "figures" / "mfsd2b-hba1c"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig2.png", site / "fig2.png")
print("wrote", out / "fig2.png")
