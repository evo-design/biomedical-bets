#!/usr/bin/env python3
"""Figure 1 for tespa1-autoimmunity: one TESPA1 allele, opposite immune risks.
(A) signed PheWAS of R282C over FinnGen release 12; (B) log-odds per allele for 15 endpoints; (C) the common TESPA1
missense R19H against R282C; (D) FinnGen against non-Finnish estimates.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import math
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "tespa1-autoimmunity" / "fig1.png"

COL = {"atopic": PAL["blue"], "autoimmune": PAL["magenta"], "composite": PAL["ink2"], "thyroid": PAL["mid"],
       "lymphoma": PAL["violet"], "lymphoid": PAL["violet"], "other": PAL["mid2"]}
MINUS = "\u2212"


def fmt(x):
    s = f"{x:g}"
    return s.replace("-", MINUS)


fig = new_figure(height_mm=107)

# ------------------------------------------------------------------ A: signed PheWAS
ph = pd.read_csv(RES / "phewas_R282C.tsv", sep="\t")
cats = pd.read_csv(RES / "phewas_categories.tsv", sep="\t")
n_end = N["phewas (04_phewas.py)"]["n_endpoints"]
thr = -math.log10(N["phewas (04_phewas.py)"]["bonferroni"])
axA = mm_axes(fig, 13, 58, 92, 44)
for i, c in enumerate(cats.itertuples()):
    if i % 2 == 0:
        axA.axvspan(c.start - 0.5, c.end + 0.5, color=PAL["faint"], lw=0, zorder=0)
for y in (thr, -thr):
    axA.axhline(y, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axA.axhline(0, color=INK, lw=0.5, zorder=1)
oth = ph[ph.group == "other"]
axA.scatter(oth.x_order, oth.signed_mlog10p, s=4, color=PAL["mid"], lw=0, zorder=2)
for g in ("atopic", "autoimmune", "lymphoid"):
    d = ph[ph.group == g]
    axA.scatter(d.x_order, d.signed_mlog10p, s=11, color=COL[g], edgecolor="white", lw=0.3, zorder=3)
lab = {"L12_ATOPIC": ("Atopic dermatitis", -60, 0.6, "right"),
       "ASTHMA_CHILD_EXMORE": ("Childhood asthma", -60, 0.4, "right"),
       "ALLERG_RHINITIS": ("Allergic rhinitis", -50, 1.2, "right"),
       "AUTOIMMUNE": ("All autoimmune", -50, -0.3, "right"),
       "AUTOIMMUNE_NONTHYROID": ("Non-thyroid autoimmune", -50, -0.9, "right"),
       "D3_SARCOIDOSIS": ("Sarcoidosis", 45, -0.6, "left"),
       "L12_PSORIASIS": ("Psoriasis", 45, -0.4, "left"),
       "C3_NONHODGKIN_EXALLC": ("Non-Hodgkin lymphoma", 40, 2.2, "left")}
for code, (txt, dx, dy, ha) in lab.items():
    r = ph[ph.phenocode == code].iloc[0]
    axA.annotate(txt, (r.x_order, r.signed_mlog10p), xytext=(r.x_order + dx, r.signed_mlog10p + dy), fontsize=6,
                 ha=ha, va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
axA.set_xlim(-10, n_end + 10)
axA.set_ylim(-13, 17)
axA.set_yticks([-10, -5, 0, 5, 10, 15])
axA.set_yticklabels([f"{MINUS}10", f"{MINUS}5", "0", "5", "10", "15"])
axA.set_xticks([])
axA.set_xlabel(f"{n_end:,} FinnGen endpoints, ordered by category")
axA.set_ylabel("Signed " + MINUS + "log$_{10}$ P\n(above 0: higher risk)")
style_axes(axA)
axA.spines["bottom"].set_visible(False)
# legend
for i, (g, t) in enumerate((("atopic", "Asthma, allergy, eczema"), ("autoimmune", "Autoimmune disease or its drugs"),
                            ("lymphoid", "Lymphoid cancer"), ("other", "Other"))):
    y = 16.3 - i * 1.75
    axA.scatter([40], [y], s=11 if g != "other" else 4, color=COL[g] if g != "other" else PAL["mid"], lw=0, zorder=4)
    axA.text(85, y, t, fontsize=6, va="center", ha="left")
panel_letter(fig, axA, "A", dx_mm=-12, dy_mm=0)

# ------------------------------------------------------------------ B: forest, 15 endpoints
en = pd.read_csv(RES / "endpoints.tsv", sep="\t")
r282 = en[en.variant == "R282C"].reset_index(drop=True)
axB = mm_axes(fig, 139, 58, 31, 44)
ys, y, prev = [], 0.0, None
for r in r282.itertuples():
    if prev is not None and r.group != prev:
        y += 0.5
    ys.append(y)
    prev = r.group
    y += 1
for yy, r in zip(ys, r282.itertuples()):
    lo, hi = r.beta - 1.96 * r.se, r.beta + 1.96 * r.se
    c = COL[r.group]
    axB.plot([lo, hi], [yy, yy], color=c, lw=0.9, solid_capstyle="butt", zorder=2)
    open_ = r.group == "composite"
    axB.scatter([r.beta], [yy], s=12, color="white" if open_ else c, edgecolor=c, lw=0.8, zorder=3)
axB.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
axB.set_yticks(ys)
axB.set_yticklabels(r282.label.str.replace("Coeliac", "Celiac", regex=False))
axB.set_ylim(max(ys) + 0.6, -0.6)
axB.set_xlim(-1.3, 1.0)
axB.set_xticks([-1, -0.5, 0, 0.5, 1])
axB.set_xticklabels([f"{MINUS}1", f"{MINUS}0.5", "0", "0.5", "1"])
axB.set_xlabel("Log odds per R282C allele")
axB.tick_params(axis="y", length=0)
style_axes(axB)
axB.spines["left"].set_visible(False)
panel_letter(fig, axB, "B", dx_mm=-31, dy_mm=0)

# ------------------------------------------------------------------ C: R19H against R282C
r19 = en[en.variant == "R19H"].set_index("endpoint")
axC = mm_axes(fig, 15, 11, 46, 34)
axC.axhline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
axC.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
for r in r282.itertuples():
    b19 = r19.loc[r.endpoint, "beta"]
    se19 = r19.loc[r.endpoint, "se"]
    c = COL[r.group]
    axC.plot([r.beta, r.beta], [b19 - 1.96 * se19, b19 + 1.96 * se19], color=c, lw=0.5, zorder=2)
    open_ = r.group == "composite"
    axC.scatter([r.beta], [b19], s=12, color="white" if open_ else c, edgecolor=c, lw=0.8, zorder=3)
axC.set_xlim(-1.0, 0.75)
axC.set_ylim(-0.27, 0.28)
axC.set_xticks([-1, -0.5, 0, 0.5])
axC.set_xticklabels([f"{MINUS}1", f"{MINUS}0.5", "0", "0.5"])
axC.set_yticks([-0.2, -0.1, 0, 0.1, 0.2])
axC.set_yticklabels([f"{MINUS}0.2", f"{MINUS}0.1", "0", "0.1", "0.2"])
axC.set_xlabel("Log odds per R282C allele")
axC.set_ylabel("Log odds per R19H allele")
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-12, dy_mm=1)

# ------------------------------------------------------------------ D: FinnGen against non-Finnish estimates
rep = pd.read_csv(RES / "replication.tsv", sep="\t")
comb = rep[(rep.cohort == "combined") & (~rep.endpoint.str.contains("UKBB file"))].set_index("endpoint")
order = [("AUTOIMMUNE_NONTHYROID", "Autoimmune, non-thyroid"), ("AUTOIMMUNE", "Autoimmune, all"),
         ("L12_PSORIASIS", "Psoriasis"), ("M13_RHEUMA", "Rheumatoid arthritis"),
         ("E4_HYTHY_AI_STRICT", "Autoimmune hypothyroidism"), ("L12_ATOPIC", "Atopic dermatitis"),
         ("ALLERG_RHINITIS", "Allergic rhinitis"), ("J10_ASTHMA_EXMORE", "Asthma"),
         ("C3_NONHODGKIN_EXALLC", "Non-Hodgkin lymphoma")]
grp = dict(zip(r282.endpoint, r282.group))
fgd = r282.set_index("endpoint")
axD = mm_axes(fig, 105, 11, 50, 34)
for i, (ep, labl) in enumerate(order):
    c = COL[grp[ep]]
    b, s = fgd.loc[ep, "beta"], fgd.loc[ep, "se"]
    axD.plot([b - 1.96 * s, b + 1.96 * s], [i - 0.17, i - 0.17], color=c, lw=0.9, solid_capstyle="butt", zorder=2)
    axD.scatter([b], [i - 0.17], s=11, color=c, edgecolor=c, lw=0.8, zorder=3)
    b, s = comb.loc[ep, "beta"], comb.loc[ep, "se"]
    axD.plot([b - 1.96 * s, b + 1.96 * s], [i + 0.17, i + 0.17], color=c, lw=0.9, solid_capstyle="butt", zorder=2)
    axD.scatter([b], [i + 0.17], s=11, color="white", edgecolor=c, lw=0.8, zorder=3)
axD.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
axD.set_yticks(range(len(order)))
axD.set_yticklabels([o[1] for o in order])
axD.set_ylim(len(order) - 0.5, -0.9)
axD.set_xlim(-1.6, 1.4)
axD.set_xticks([-1.5, -1, -0.5, 0, 0.5, 1])
axD.set_xticklabels([f"{MINUS}1.5", f"{MINUS}1", f"{MINUS}0.5", "0", "0.5", "1"])
axD.set_xlabel("Log odds per R282C allele")
axD.tick_params(axis="y", length=0)
style_axes(axD)
axD.spines["left"].set_visible(False)
axD.scatter([0.55], [-0.62], s=11, color=PAL["ink2"], lw=0)
axD.text(0.65, -0.62, "FinnGen", fontsize=6, va="center")
axD.scatter([0.55], [0.08], s=11, color="white", edgecolor=PAL["ink2"], lw=0.8)
axD.text(0.65, 0.08, "Outside Finland", fontsize=6, va="center")
panel_letter(fig, axD, "D", dx_mm=-35, dy_mm=1)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(f"{OUT}.png", SITE)
print("wrote", OUT, "and", SITE)
