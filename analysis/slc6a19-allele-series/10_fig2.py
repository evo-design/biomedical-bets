#!/usr/bin/env python3
"""Figure 2 for slc6a19-allele-series: burden tests lower RDW only when D173N is included, and D173N's RDW effect is
what linkage with rs111910553 predicts. Reads results/ and numbers.json; writes figures/fig2.{pdf,png} and copies the
PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
D = N["derived"]
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "slc6a19-allele-series" / "fig2.png"
COL = {"creatinine": PAL["blue"], "cystatin_c": PAL["violet"], "rdw": PAL["magenta"]}
TLAB = {"creatinine": "Creatinine", "cystatin_c": "Cystatin C", "rdw": "RDW"}

gbb = pd.read_csv(RES / "genebass_burden.tsv", sep="\t")
aob = pd.read_csv(RES / "aou_burden.tsv", sep="\t")
lk = pd.read_csv(RES / "linkage.tsv", sep="\t")

fig = new_figure(height_mm=64)


def signed(p, negative):
    return (-1 if negative else 1) * -np.log10(p)


# ------------------------------------------------------------------ A: burden tests, signed -log10 P
axA = mm_axes(fig, 44, 10, 36, 48)
style_axes(axA)
tests = []
for bs, lab in (("pLoF", "UKB pLoF"), ("missense_LC", "UKB missense + LC pLoF*")):
    r = gbb[gbb.burden_set == bs].set_index("trait")
    tests.append((lab, {t: signed(r.loc[t, "p_burden"], r.loc[t, "beta"] < 0) for t in r.index}))
for ann, maf, lab in (("missenseLC", 0.001, "AoU missense, MAF ≤ 0.1%"), ("missenseLC", 0.01, "AoU missense, MAF ≤ 1%*"),
                      ("pLoF", 0.001, "AoU pLoF, MAF ≤ 0.1%")):
    r = aob[(aob.annotation == ann) & (np.isclose(aob.max_maf, maf))].set_index("trait")
    tests.append((lab, {t: signed(r.loc[t, "pvalue_burden"], r.loc[t, "burden_direction"] == "negative")
                        for t in r.index}))
order = ["creatinine", "cystatin_c", "rdw"]
h = 0.26
XMIN = 10
for i, (lab, vals) in enumerate(tests):
    present = [t for t in order if t in vals]
    offs = np.linspace(-(len(present) - 1) * h / 2, (len(present) - 1) * h / 2, len(present))
    for o, t in zip(offs, present):
        v = max(vals[t], -XMIN)   # bars beyond the axis are truncated and marked with a break
        axA.barh(i + o, v, height=h * 0.85, color=COL[t], edgecolor="white", linewidth=0.3, zorder=2)
        if vals[t] < -XMIN:
            for dx in (0.55, 0.95):
                axA.plot([-XMIN + dx - 0.15, -XMIN + dx + 0.15], [i + o + h * 0.5, i + o - h * 0.5], color="white",
                         lw=1.0, zorder=3)
lim = 1.30103
for x in (-lim, lim):
    axA.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axA.axvline(0, color=INK, lw=0.5, zorder=3)
axA.set_yticks(range(len(tests)))
axA.set_yticklabels([t[0] for t in tests])
axA.set_ylim(len(tests) - 0.5, -0.6)
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.set_xlim(-10, 4)
axA.set_xticks([-10, -5, 0, 4])
axA.set_xlabel("Signed −log$_{10}$ P (lower trait < 0)")
axA.legend(handles=[Line2D([], [], marker="s", ls="", color=COL[t], ms=3.5, label=TLAB[t]) for t in order],
           loc="lower left", bbox_to_anchor=(0.0, 0.0))
panel_letter(fig, axA, "A", dx_mm=-41)

# ------------------------------------------------------------------ B: pLoF burden, RDW observed vs D173N-like
axB = mm_axes(fig, 106, 10, 21, 48)
style_axes(axB)
pl = gbb[gbb.burden_set == "pLoF"].set_index("trait")
ratio_c = N["genebass_d173n_rdw_to_creatinine_ratio"]
ratio_y = N["genebass_d173n_rdw_to_cystatin_c_ratio"]
rows = [
    ("Creatinine", pl.loc["creatinine", "beta"], pl.loc["creatinine", "se"], COL["creatinine"], True),
    ("Cystatin C", pl.loc["cystatin_c", "beta"], pl.loc["cystatin_c", "se"], COL["cystatin_c"], True),
    ("RDW if like D173N\n(from creatinine)", ratio_c * pl.loc["creatinine", "beta"], abs(ratio_c) * pl.loc["creatinine", "se"],
     COL["rdw"], False),
    ("RDW if like D173N\n(from cystatin C)", ratio_y * pl.loc["cystatin_c", "beta"], abs(ratio_y) * pl.loc["cystatin_c", "se"],
     COL["rdw"], False),
    ("RDW observed", pl.loc["rdw", "beta"], pl.loc["rdw", "se"], COL["rdw"], True),
]
for i, (lab, b, s, c, filled) in enumerate(rows):
    axB.plot([1000 * (b - 1.96 * s), 1000 * (b + 1.96 * s)], [i, i], color=c, lw=0.9, solid_capstyle="butt")
    axB.scatter([1000 * b], [i], s=16, color=c if filled else "white", edgecolor=c, linewidth=0.8, zorder=3)
axB.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axB.set_yticks(range(len(rows)))
axB.set_yticklabels([r[0] for r in rows])
axB.set_ylim(len(rows) - 0.5, -0.6)
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_xlim(-11, 4)
axB.set_xticks([-10, -5, 0])
axB.set_xlabel("UKB pLoF burden β (×10$^{-3}$)")
panel_letter(fig, axB, "B", dx_mm=-25)

# ------------------------------------------------------------------ C: linkage with rs111910553 (All of Us genomes)
axC = mm_axes(fig, 152, 10, 16, 48)
style_axes(axC)
T = lk[(lk.variant == "rs111910553") & (lk.trait == "rdw")].iloc[0]
L = lk[(lk.variant == "d173n") & (lk.trait == "rdw")].iloc[0]
c = (1 - T.af) / (1 - L.af)
rows = [
    ("rs111910553", T.beta, T.se, True),
    ("rs111910553 if only\nD173N acted", L.beta * L.af / T.af, L.se * L.af / T.af, False),
    ("D173N", L.beta, L.se, True),
    ("D173N if only\nrs111910553 acted", T.beta * c, T.se * c, False),
]
for i, (lab, b, s, filled) in enumerate(rows):
    col = PAL["magenta"]
    axC.plot([b - 1.96 * s, b + 1.96 * s], [i, i], color=col, lw=0.9, solid_capstyle="butt")
    mk = "D" if lab.startswith("D173N") else "o"
    axC.scatter([b], [i], s=15, marker=mk, color=col if filled else "white", edgecolor=col, linewidth=0.8, zorder=3)
axC.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axC.set_yticks(range(len(rows)))
axC.set_yticklabels([r[0] for r in rows])
axC.set_ylim(len(rows) - 0.5, -0.6)
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_xlim(-0.3, 0.05)
axC.set_xticks([-0.2, 0])
axC.set_xlabel("RDW effect, AoU")
panel_letter(fig, axC, "C", dx_mm=-25)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("10_fig2.py: done")
