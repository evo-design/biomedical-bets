"""Figure 1 for col9a3-retinal-detachment, from results/ and numbers.json only.

    python3 -I analysis/col9a3-retinal-detachment/05_figures.py

Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/col9a3-retinal-detachment/.
"""
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import REPO  # noqa: E402

SLUG = "col9a3-retinal-detachment"
A = REPO / "analysis" / SLUG
R = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
FIG.mkdir(exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)
N = json.load(open(A / "numbers.json"))
lof, reg, ukb, gm, der = N["lof"]["genes"]["COL9A3"], N["region"], N["ukb"], N["gene"], N["derived"]
MAG, BLUE, GREY, LGREY = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["light"]
STOP = 62838758

fig = new_figure(height_mm=110)

# ---- A: gene model with truncating variants
ax = mm_axes(fig, 6, 66, 52, 38)
ax.axis("off")
x0, x1 = gm["start"], gm["stop"]
ax.set_xlim(x0 - 600, x1 + 600)
ax.set_ylim(0, 10)
ax.plot([x0, x1], [5, 5], color=INK, lw=0.5)
for s, e in gm["cds"]:
    ax.add_patch(Rectangle((s, 4.5), max(e - s, 60), 1.0, color=PAL["mid2"], ec=INK, lw=0.3))
cv = pd.read_csv(R / "ukb_case_variants.tsv", sep="\t").sort_values("pos").reset_index(drop=True)
# variants closer than about one circle width are spread apart side by side, with stems from their true positions
SEP = 550
grp = (cv.pos.diff().fillna(SEP + 1) > SEP).cumsum()
cv["xc"] = cv.pos.astype(float)
for _, gi in cv.groupby(grp).groups.items():
    if len(gi) > 1:
        mid = cv.loc[gi, "pos"].mean()
        cv.loc[gi, "xc"] = mid + SEP * (pd.Series(range(len(gi)), index=gi) - (len(gi) - 1) / 2)
for _, r in cv.iterrows():
    yc = 7.0 + 0.5 * (r.car_cases - 1)
    ax.plot([r.pos, r.pos, r.xc], [5.6, 6.4, yc], color=INK, lw=0.4)
    ax.scatter([r.xc], [yc], s=9, color=BLUE, ec=INK, lw=0.3, zorder=3)
ax.plot([STOP, STOP], [4.4, 3.0], color=INK, lw=0.4)
ax.scatter([STOP], [3.0], s=16, color=MAG, ec=INK, lw=0.4, zorder=3)
ax.text(STOP, 2.2, gm["stop_variant"]["hgvsp"] + "\n(Finland)", ha="center", va="top", fontsize=6)
ax.text(x0, 9.6, "Truncating variants in UK Biobank cases", ha="left", va="top", fontsize=6)
ax.text(x0, 5.0 - 1.6, gene("COL9A3"), ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-5, dy_mm=-1)

# ---- B: odds ratios in the two biobanks
ax = mm_axes(fig, 92, 66, 26, 38)
style_axes(ax)
E = lof["endpoints"]
rows = [("H7_RETINALBREAK", "Retinal breaks", MAG), ("H7_RETINALDETACH", "Detachments and breaks", MAG),
        ("H7_RETINALDETACHBREAK", "Detachment with break", MAG),
        ("H7_PERIPHRETINADEGEN", "Peripheral degeneration", MAG), ("H7_VITROTH", "Other vitreous disorders", MAG)]
ys, labs = [], []
y = 0
for ph, lab, c in rows:
    e = E[ph]
    ax.plot([e["OR_lo"], e["OR_hi"]], [y, y], color=c, lw=0.9)
    ax.scatter([e["OR"]], [y], s=12, color=c, ec=INK, lw=0.3, zorder=3)
    ys.append(y); labs.append(lab); y -= 1
y -= 0.6
m = ukb["masks"]["COL9A3_pLoF"]
for v, lo, hi, lab in ((m["crude_OR"], m["OR_lo"], m["OR_hi"], "UKB exomes, H33"),
                       (ukb["brock"]["OR"], ukb["brock"]["OR_lo"], ukb["brock"]["OR_hi"], "UKB genomes, H33")):
    ax.plot([lo, hi], [y, y], color=BLUE, lw=0.9)
    ax.scatter([v], [y], s=12, color=BLUE, ec=INK, lw=0.3, zorder=3)
    ys.append(y); labs.append(lab); y -= 1
ax.axvline(1, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(0.8, 20)
ax.set_xticks([1, 2, 5, 10, 20])
ax.set_xticklabels(["1", "2", "5", "10", "20"])
ax.minorticks_off()
ax.set_yticks(ys)
ax.set_yticklabels(labs)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(ys[-1] - 0.7, 0.7)
ax.set_xlabel("Odds ratio, carriers (95% CI)")
panel_letter(fig, ax, "B", dx_mm=-33, dy_mm=-1)

# ---- C: share of carriers and non-carriers with the diagnosis
ax = mm_axes(fig, 136, 66, 32, 38)
style_axes(ax, grid=True)
st = reg["stop"]
grp = [("FinnGen\nbreaks", st["H7_RETINALBREAK"]["pct_carriers_affected"], st["H7_RETINALBREAK"]["pct_noncarriers_affected"]),
       ("FinnGen\ndetach.", st["H7_RETINALDETACH"]["pct_carriers_affected"], st["H7_RETINALDETACH"]["pct_noncarriers_affected"]),
       ("UKB\nH33", der["ukb_pct_carriers_affected"], der["ukb_pct_noncarriers_affected"])]
for i, (lab, a, b) in enumerate(grp):
    ax.bar(i - 0.19, b, width=0.36, color=LGREY, ec=INK, lw=0.3)
    ax.bar(i + 0.19, a, width=0.36, color=MAG if i < 2 else BLUE, ec=INK, lw=0.3)
ax.set_xticks(range(3))
ax.set_xticklabels([g[0] for g in grp])
ax.set_ylabel("People with the diagnosis (%)")
ax.set_ylim(0, 9)
ax.set_xlim(-0.6, 2.6)
ax.text(-0.45, 8.6, "Non-carriers", fontsize=6, va="center", ha="left")
ax.add_patch(Rectangle((-0.58, 8.35), 0.1, 0.5, color=LGREY, ec=INK, lw=0.3))
ax.text(-0.33, 7.7, "Carriers", fontsize=6, va="center", ha="left")
ax.add_patch(Rectangle((-0.58, 7.45), 0.1, 0.5, color=MAG, ec=INK, lw=0.3))
ax.add_patch(Rectangle((-0.46, 7.45), 0.1, 0.5, color=BLUE, ec=INK, lw=0.3))
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=-1)

# ---- D: control masks in UK Biobank
ax = mm_axes(fig, 32, 12, 28, 38)
style_axes(ax)
M = ukb["masks"]
ctl = [("COL9A3_pLoF", "COL9A3 truncating", BLUE), ("COL9A3_missense_LC", "COL9A3 missense", GREY),
       ("COL9A3_synonymous", "COL9A3 synonymous", GREY), ("COL9A1_pLoF", "COL9A1 truncating", GREY),
       ("COL9A1_missense_LC", "COL9A1 missense", GREY), ("COL9A1_synonymous", "COL9A1 synonymous", GREY)]
for i, (k, lab, c) in enumerate(ctl):
    v = M[k]
    lc = PAL["ink2"] if c == GREY else c
    ax.plot([v["OR_lo"], v["OR_hi"]], [-i, -i], color=lc, lw=0.9)
    ax.scatter([v["crude_OR"]], [-i], s=12, color=c, ec=INK, lw=0.3, zorder=3)
ax.axvline(1, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(0.4, 12)
ax.set_xticks([0.5, 1, 2, 5, 10])
ax.set_xticklabels(["0.5", "1", "2", "5", "10"])
ax.minorticks_off()
ax.set_yticks([-i for i in range(len(ctl))])
ax.set_yticklabels([gene(lab.split()[0]) + " " + lab.split()[1] for _, lab, _ in ctl])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(-len(ctl) + 0.4, 0.6)
ax.set_xlabel("Odds ratio, UKB H33 (95% CI)")
panel_letter(fig, ax, "D", dx_mm=-27, dy_mm=-1)

# ---- E: leave one variant out
ax = mm_axes(fig, 76, 12, 30, 38)
style_axes(ax)
cv = cv.sort_values("pos").reset_index(drop=True)
for i, r in cv.iterrows():
    ax.plot([i, i], [r.loo_lo, r.loo_hi], color=PAL["blue_light"], lw=0.9)
    ax.scatter([i], [r.loo_OR], s=9, color=BLUE, ec=INK, lw=0.3, zorder=3)
ax.axhline(m["crude_OR"], color=BLUE, lw=0.6)
ax.axhline(1, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_yscale("log")
ax.set_ylim(0.8, 12)
ax.set_yticks([1, 2, 5, 10])
ax.set_yticklabels(["1", "2", "5", "10"])
ax.minorticks_off()
ax.set_xticks(range(len(cv)))
ax.set_xticklabels([str(i + 1) for i in range(len(cv))])
ax.set_xlim(-0.7, len(cv) - 0.3)
ax.set_xlabel("Variant left out (5′ to 3′)")
ax.set_ylabel("Odds ratio, UKB H33")
panel_letter(fig, ax, "E", dx_mm=-11, dy_mm=-1)

# ---- F: strongest phenome-wide associations in UK Biobank
ax = mm_axes(fig, 141, 12, 27, 38)
style_axes(ax)
P = pd.read_csv(R / "ukb_phewas_top.tsv", sep="\t").head(8)
short = {"categorical-41200-both_sexes-C751-": "Lens implant", "categorical-41210-both_sexes-C712-": "Cataract surgery",
         "categorical-20004-both_sexes-1437-": "Retinal surgery", "icd_first_occurrence-131178-both_sexes--": "H33",
         "icd_first_occurrence-131166-both_sexes--": "Other cataract", "icd_first_occurrence-131164-both_sexes--": "Senile cataract"}
short["continuous-25213-both_sexes--irnt"] = "Brain MRI, cerebellar"
short["continuous-25236-both_sexes--irnt"] = "Brain MRI, cingulum"
eye_retina = {"categorical-20004-both_sexes-1437-", "icd_first_occurrence-131178-both_sexes--"}
lens = {"categorical-41200-both_sexes-C751-", "categorical-41210-both_sexes-C712-",
        "icd_first_occurrence-131166-both_sexes--", "icd_first_occurrence-131164-both_sexes--"}
# Panel F has its own category colours (violet, retina; sage, lens) so that magenta and blue keep meaning
# FinnGen and UK Biobank, as in panels A-E.
labs = []
for i, r in P.iterrows():
    c = PAL["violet_mid"] if r.analysis_id in eye_retina else (PAL["sage"] if r.analysis_id in lens else GREY)
    ax.barh(-i, -math.log10(r.burden_p), height=0.62, color=c, ec=INK, lw=0.3)
    labs.append(short[r.analysis_id])
ax.axvline(-math.log10(der["ukb_phewas_bonferroni_p"]), color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_yticks([-i for i in range(len(P))])
ax.set_yticklabels(labs)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 8)
ax.set_ylim(-len(P) + 0.4, 0.6)
ax.set_xlabel(r"$-\log_{10}$ P, burden")
panel_letter(fig, ax, "F", dx_mm=-21, dy_mm=-1)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("figure written")
