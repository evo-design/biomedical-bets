#!/usr/bin/env python3
"""Figure 2 for akr1a1-polyols: the polyol pattern of the Ser52 allele.

Reads results/ tables and numbers.json only. Writes analysis/akr1a1-polyols/figures/fig2.{pdf,png} and the site PNG.
The mouse column of panel D restates published directions (Akr1a1 knockout plasma; cited in the caption).
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from matplotlib.patches import Circle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "akr1a1-polyols" / "fig2.png"
NUM = json.load(open(HERE / "numbers.json"))

met = pd.read_csv(RES / "clsa_rs2229540_metabolome.tsv", sep="\t", keep_default_na=False, na_values=[""])
gk = pd.read_csv(RES / "gckd_rs2229540.tsv", sep="\t")
cat = NUM["catalog (04_catalog.py)"]["rows"]

POLY = ["ribitol", "erythritol", "mannitol/sorbitol", "arabitol/xylitol", "glycerol", "1,5-anhydroglucitol"]
SUGAR = ["glucose", "fructose", "mannose", "xylose"]
ACID = ["glucuronate", "gulonate", "threonate", "erythronate", "arabonate/xylonate", "gluconate", "galactonate",
        "mannonate"]
C_POLY, C_SUGAR, C_ACID = PAL["magenta"], PAL["blue"], PAL["violet"]
group_col = {**{m: C_POLY for m in POLY}, **{m: C_SUGAR for m in SUGAR}, **{m: C_ACID for m in ACID}}

fig = new_figure(height_mm=70)

# ------------------------------------------------------------------ A: all 1,091 CLSA metabolites, ranked by z
axA = mm_axes(fig, 12, 10, 40, 52)
style_axes(axA)
m = met.sort_values("z").reset_index(drop=True)
m["x"] = np.arange(1, len(m) + 1)
other = m[m.panel.isna()]
axA.scatter(other.x, other.z, s=2.5, color=PAL["mid2"], lw=0, rasterized=True)
for name in POLY + SUGAR + ACID:
    r = m[m.panel == name]
    axA.scatter(r.x, r.z, s=9, color=group_col[name], lw=0.3, edgecolor=INK, zorder=3)
zb = norm.isf(NUM["metabolome (03_metabolome.py)"]["bonferroni_p"] / 2)
for s in (1, -1):
    axA.axhline(s * zb, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0)
for name, dx, dy in (("ribitol", 60, 0.0), ("erythritol", 60, 0.0), ("mannitol/sorbitol", 90, -2.6)):
    r = m[m.panel == name].iloc[0]
    axA.annotate(name.capitalize() if name != "mannitol/sorbitol" else "Mannitol/sorbitol", (r.x, r.z),
                 xytext=(r.x + dx, r.z + dy), va="center", ha="left", fontsize=6,
                 arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
for i, (lab, c) in enumerate((("Polyols", C_POLY), ("Sugars", C_SUGAR), ("Sugar acids", C_ACID))):
    axA.scatter([560], [-12.5 - i * 2.2], s=9, color=c, lw=0.3, edgecolor=INK)
    axA.text(610, -12.5 - i * 2.2, lab, va="center", ha="left", fontsize=6)
axA.set_xlim(-30, len(m) + 30)
axA.set_ylim(-20, 6)
axA.set_xticks([1, 500, 1000])
axA.set_xticklabels(["1", "500", "1,000"])
axA.set_xlabel("CLSA metabolites, ranked")
axA.set_ylabel("z for Ser52 allele")
panel_letter(fig, axA, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: named polyols, sugars, and sugar acids
axB = mm_axes(fig, 80, 10, 27, 52)
style_axes(axB)
order = POLY + SUGAR + ACID
ys, y = [], 0.0
for grp in (POLY, SUGAR, ACID):
    for nm in grp:
        ys.append(y)
        y -= 1
    y -= 0.6
for nm, yy in zip(order, ys):
    r = met[met.panel == nm].iloc[0]
    axB.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [yy, yy], color=group_col[nm], lw=0.8)
    axB.scatter([r.beta], [yy], s=8, color=group_col[nm], lw=0.3, edgecolor=INK, zorder=3)
axB.axvline(0, color=PAL["ink2"], lw=0.4)
axB.set_yticks(ys)
axB.set_yticklabels([n[0].upper() + n[1:] for n in order], fontsize=5.5)
axB.set_ylim(min(ys) - 0.8, 0.8)
axB.set_xlim(-0.72, 0.22)
axB.set_xticks([-0.6, -0.3, 0])
axB.set_xticklabels(["−0.6", "−0.3", "0"])
axB.set_xlabel("Effect of Ser52 allele")
panel_letter(fig, axB, "B", dx_mm=-26)

# ------------------------------------------------------------------ C: erythritol and ribitol across cohorts
axC = mm_axes(fig, 128, 38, 40, 24)
style_axes(axC)
met_i = met.set_index("panel")
g = gk.set_index(["fluid", "metabolite"])
rows = [("CLSA", met_i.loc["erythritol", "p"], met_i.loc["ribitol", "p"]),
        ("INTERVAL/EPIC", cat["interval_erythritol"]["p"], cat["interval_ribitol"]["p"]),
        ("TwinsUK", cat["twinsuk_erythritol"]["p"], cat["twinsuk_ribitol"]["p"]),
        ("METSIM", cat["metsim_erythritol"]["p"], cat["metsim_ribitol"]["p"]),
        ("HCHS/SOL", cat["hchs_sol_erythritol"]["p"], cat["hchs_sol_ribitol"]["p"]),
        ("GCKD plasma", g.loc[("plasma", "erythritol"), "p"], g.loc[("plasma", "ribitol"), "p"]),
        ("GCKD urine", g.loc[("urine", "erythritol"), "p"], g.loc[("urine", "ribitol"), "p"])]
for i, (lab, pe, pr) in enumerate(rows):
    yy = len(rows) - 1 - i
    xe, xr = -np.log10(pe), -np.log10(pr)
    axC.plot([xe, xr], [yy, yy], color=PAL["mid"], lw=0.8, zorder=1)
    axC.scatter([xe], [yy], s=10, color=PAL["blue"], lw=0, zorder=2, label="Erythritol" if i == 0 else None)
    axC.scatter([xr], [yy], s=10, color=PAL["violet"], lw=0, zorder=2, label="Ribitol" if i == 0 else None)
axC.set_yticks(range(len(rows)))
axC.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.5)
axC.set_xlim(0, 130)
axC.set_xticks([0, 40, 80, 120])
axC.set_xlabel("−log10 p (lower with Ser52)")
axC.legend(loc="lower right", handletextpad=0.1, borderaxespad=0.0, markerscale=1.2)
panel_letter(fig, axC, "C", dx_mm=-18)

# ------------------------------------------------------------------ D: direction in human carriers and knockout mice
axD = mm_axes(fig, 128, 1, 40, 23)
axD.axis("off")
axD.set_xlim(0, 41)
axD.set_ylim(0, 23)
labels = ["Ribitol", "Erythritol", "Sorbitol", "Glucarate", "Gulonate"]
# human: CLSA plasma for polyols and gulonate, GCKD urine for glucarate; mouse: Akr1a1 knockout plasma (published)
h = met_i


def direction(r):
    """Direction of change with the Ser52 allele, from the sign of beta, where nominal p < 0.05."""
    return "none" if r["p"] >= 0.05 else ("down" if r["beta"] < 0 else "up")


human = [direction(h.loc["ribitol"]), direction(h.loc["erythritol"]), direction(h.loc["mannitol/sorbitol"]),
         direction(g.loc[("urine", "glucarate (saccharate)")]), direction(h.loc["gulonate"])]
# Mouse column, from Grimmett et al. 2025 [10] (SCoR2/Akr1a1 -/- vs +/+ plasma, sham): "Ribitol" is the paper's combined
# arabitol/ribitol feature and sorbitol is sorbitol (both lower, Figure 5I and J); glucaric acid is higher (Table 1);
# erythritol and gulonate are not reported.
mouse = ["down", "nr", "down", "up", "nr"]
xh, xm = 27.5, 36.5
axD.text(xh, 22.5, "Ser52", ha="center", va="top", fontsize=6)
axD.text(xm, 22.5, "Mouse KO", ha="center", va="top", fontsize=6)
for i, lab in enumerate(labels):
    yy = 17.2 - i * 3.6
    axD.text(19.5, yy, lab, ha="right", va="center", fontsize=6)
    for x, st in ((xh, human[i]), (xm, mouse[i])):
        if st == "nr":
            axD.text(x, yy, "n.r.", ha="center", va="center", fontsize=5.5)
            continue
        col = {"down": PAL["blue_light"], "up": PAL["magenta_light"], "none": PAL["faint"]}[st]
        axD.add_patch(Circle((x, yy), 1.45, facecolor=col, edgecolor=PAL["ink2"], lw=0.4))
        sym = {"down": "↓", "up": "↑", "none": "–"}[st]
        axD.text(x, yy, sym, ha="center", va="center", fontsize=6)
panel_letter(fig, axD, "D", dx_mm=-18, dy_mm=-4)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
