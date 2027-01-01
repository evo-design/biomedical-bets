"""Figures 1 and 2 for plod2-osteoarthritis, from results/ and numbers.json only.

    python3 -I analysis/plod2-osteoarthritis/05_figures.py

Writes figures/fig1.{pdf,png} and figures/fig2.{pdf,png} and copies the PNGs to site/assets/figures/plod2-osteoarthritis/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import REPO  # noqa: E402

SLUG = "plod2-osteoarthritis"
A = REPO / "analysis" / SLUG
R = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
FIG.mkdir(exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)
N = json.load(open(A / "numbers.json"))
lof, reg, ukb = N["lof"], N["region"], N["ukb"]
MAG, BLUE, GREY, LGREY = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["light"]
STOP, INTERG, R3, R4 = 146110290, 145879807, 146276204, 146019634
PLOD2_START, PLOD2_END = 146069441, 146163654     # Genebass gene record (GRCh38)


# ============================================================== Figure 1
fig = new_figure(height_mm=112)
W = 171.9

# ---- A: schematic of the haplotype and the enzyme
ax = mm_axes(fig, 6, 66, 52, 38)
ax.set_xlim(145.83, 146.32)
ax.set_ylim(0, 10)
ax.axis("off")
ax.text(145.84, 9.8, "Rare Finnish haplotype, chromosome 3", ha="left", va="top", fontsize=6)
ax.plot([145.84, 146.31], [7.0, 7.0], color=INK, lw=0.6)
ax.add_patch(Rectangle((PLOD2_START / 1e6, 6.4), (PLOD2_END - PLOD2_START) / 1e6, 1.2, color=LGREY, ec=INK, lw=0.5))
ax.text((PLOD2_START + PLOD2_END) / 2e6, 7.9, gene("PLOD2"), ha="center", va="bottom", fontsize=6)
for pos in (INTERG, R4, STOP, R3):
    big = pos == STOP
    ax.plot([pos / 1e6] * 2, [7.0, 5.5], color=INK, lw=0.5)
    ax.scatter([pos / 1e6], [5.5], s=18 if big else 9, color=MAG if big else PAL["magenta_light"], ec=INK, lw=0.4,
               zorder=3)
ax.text(STOP / 1e6, 4.7, "p.Ser166Ter", ha="center", va="top", fontsize=6)
ax.text(INTERG / 1e6, 4.7, "rs181138434", ha="center", va="top", fontsize=6)
# what the gene's enzyme does
for x, t in ((145.885, "LH2"), (146.045, "Hydroxylysine in\ncollagen ends"), (146.235, "Pyridinoline\ncross-links")):
    ax.text(x, 1.4, t, ha="center", va="center", fontsize=6,
            bbox=dict(boxstyle="round,pad=0.3", fc=PAL["faint"], ec=PAL["mid"], lw=0.4))
for x0, x1 in ((145.912, 145.975), (146.117, 146.18)):
    ax.add_patch(FancyArrowPatch((x0, 1.4), (x1, 1.4), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.5))
panel_letter(fig, ax, "A", dx_mm=-5, dy_mm=-1)

# ---- B: forest plot of osteoarthritis endpoints and controls
ax = mm_axes(fig, 84, 66, 30, 38)
style_axes(ax)
order = [("M13_ARTHROSIS_INCLAVO", "Any osteoarthritis"), ("M13_ARTHROSIS", "Osteoarthritis, hospital"),
         ("M13_ARTHTROSIS_COX", "Hip"), ("M13_ARTHROSIS_KNEE", "Knee"),
         ("M13_ARTHTROSIS_COX_PRIM_HIPSURG", "Hip, with surgery"), ("M13_ARTHROSIS_KNEE_PRIM_KNEESURG", "Knee, with surgery"),
         ("M13_RHEUMA", "Rheumatoid arthritis"), ("M13_GOUT", "Gout"), ("ST19_FRACT_FOREA", "Forearm fracture"),
         ("M13_OSTEOPOROSIS", "Osteoporosis")]
ys = []
y = 0
for i, (ph, lab) in enumerate(order):
    if i == 6:
        y -= 0.6
    e = lof["endpoints"][ph]
    c = MAG if i < 6 else GREY
    ax.plot([e["OR_lo"], e["OR_hi"]], [y, y], color=c, lw=0.9)
    ax.scatter([e["OR"]], [y], s=12, color=c, ec=INK, lw=0.3, zorder=3)
    ys.append(y)
    y -= 1
ax.axvline(1, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(0.33, 1.6)
ax.set_xticks([0.4, 0.6, 1, 1.5])
ax.set_xticklabels(["0.4", "0.6", "1", "1.5"])
ax.minorticks_off()
ax.set_yticks(ys)
ax.set_yticklabels([lab for _, lab in order])
ax.set_ylim(ys[-1] - 0.7, 0.7)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Odds ratio, carriers (95% CI)")
panel_letter(fig, ax, "B", dx_mm=-32, dy_mm=-1)

# ---- C: phenome-wide view of the PLOD2 loss-of-function mask
ax = mm_axes(fig, 129, 66, 39, 38)
style_axes(ax)
L = pd.read_csv(R / "lof_plod2_endpoints.tsv", sep="\t")
L = L[np.isfinite(L.BETA) & np.isfinite(L.LOG10P) & (L.cases >= 1000)]
if len(L) != lof["n_endpoints_1000_cases"]:
    raise SystemExit("ERROR: endpoint count differs from numbers.json")
oa = L.PHENO.str.contains(lof["oa_group_regex"], regex=True)   # same group definition as 01_finngen_lof.py
x = L.BETA
ax.scatter(x[~oa], L.LOG10P[~oa], s=3, color=GREY, lw=0, alpha=0.8, rasterized=False)
ax.scatter(x[oa], L.LOG10P[oa], s=9, color=MAG, ec=INK, lw=0.25, zorder=3)
ax.axhline(-np.log10(lof["bonferroni_p"]), color=INK, lw=0.5, ls=(0, (2, 2)))
ax.axvline(0, color=PAL["mid2"], lw=0.4, zorder=0)
ax.set_xlim(-2.7, 1.5)
ax.set_ylim(0, 14.5)
ax.set_xlabel("Log odds ratio, carriers")
ax.set_ylabel(r"$-\log_{10}$ P")
fn = lof["first_non_oa_related"]   # carpal tunnel syndrome, the first endpoint unrelated to osteoarthritis
r = L[L.PHENO == fn["PHENO"]].iloc[0]
ax.scatter([r.BETA], [r.LOG10P], s=9, color=GREY, ec=INK, lw=0.4, zorder=4)  # keep the labelled point visible
if fn["PHENO"] != "G6_CARPTU":
    raise SystemExit("ERROR: the labelled endpoint is no longer carpal tunnel syndrome")
ax.annotate("Carpal tunnel", (r.BETA, r.LOG10P), xytext=(r.BETA - 1.6, r.LOG10P + 2.3), fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
r = L[L.PHENO == "M13_ARTHROSIS_INCLAVO"].iloc[0]
ax.annotate("Any osteoarthritis", (r.BETA, r.LOG10P), xytext=(r.BETA + 0.3, r.LOG10P - 0.9), fontsize=6,
            va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
panel_letter(fig, ax, "C", dx_mm=-9, dy_mm=-1)

# ---- D: regional association with any osteoarthritis
ax = mm_axes(fig, 13, 12, 56, 38)
style_axes(ax)
D = pd.read_csv(R / "region_assoc.tsv", sep="\t")
D = D[D.endpoint == "M13_ARTHROSIS_INCLAVO"]
maf = np.minimum(D.af_alt, 1 - D.af_alt)
rare = (maf < 0.01) & (D.mlogp > 6)
common = (maf >= 0.01) & (D.mlogp > 6)
rest = ~(rare | common)
ax.scatter(D.pos[rest] / 1e6, D.mlogp[rest], s=2.5, color=GREY, lw=0)
ax.scatter(D.pos[common] / 1e6, D.mlogp[common], s=6, color=BLUE, ec=INK, lw=0.2, zorder=3)
ax.scatter(D.pos[rare] / 1e6, D.mlogp[rare], s=10, color=PAL["magenta_light"], ec=INK, lw=0.3, zorder=3)
s_ = D[D.pos == STOP].iloc[0]
ax.scatter([STOP / 1e6], [s_.mlogp], s=18, color=MAG, ec=INK, lw=0.4, zorder=4)
ax.annotate("p.Ser166Ter", (STOP / 1e6, s_.mlogp), xytext=(STOP / 1e6 + 0.04, s_.mlogp + 0.9), fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
s_ = D[D.pos == INTERG].iloc[0]
ax.annotate("rs181138434", (INTERG / 1e6, s_.mlogp), xytext=(INTERG / 1e6 + 0.035, s_.mlogp + 0.9), fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
ax.add_patch(Rectangle((PLOD2_START / 1e6, -2.3), (PLOD2_END - PLOD2_START) / 1e6, 1.1, color=LGREY, ec=INK, lw=0.4))
ax.text(PLOD2_END / 1e6 + 0.01, -1.75, gene("PLOD2"), fontsize=6, va="center")
ax.axhline(0, color=INK, lw=0.5)
ax.spines["bottom"].set_visible(False)
ax.set_xlim(145.8, 146.35)
ax.set_ylim(-2.8, 16.5)
ax.set_yticks([0, 4, 8, 12, 16])
ax.set_xlabel("Chromosome 3 position (Mb)")
ax.set_ylabel(r"$-\log_{10}$ P, any osteoarthritis")
for yy, lab, c, sz in ((10.6, "Rare, under 1%", PAL["magenta_light"], 10), (9.2, "Common", BLUE, 6)):
    ax.scatter([146.2], [yy], s=sz, color=c, ec=INK, lw=0.3)
    ax.text(146.212, yy, lab, fontsize=6, va="center")
panel_letter(fig, ax, "D", dx_mm=-11, dy_mm=-1)

# ---- E: SuSiE credible set composition
ax = mm_axes(fig, 84, 12, 19, 38)
style_axes(ax)
eps = [("M13_ARTHROSIS", "Any"), ("M13_ARTHTROSIS_COX", "Hip"), ("M13_ARTHROSIS_KNEE", "Knee")]
cols = {"intergenic": BLUE, "stop": MAG}
for i, (e, lab) in enumerate(eps):
    p = reg["susie"][e]["pips"]
    bottom = 0
    for k in ("stop", "intergenic"):
        ax.bar(i, p.get(k, 0), bottom=bottom, width=0.66, color=cols[k], ec="white", lw=0.6)
        bottom += p.get(k, 0)
    other = sum(v for k, v in p.items() if k not in ("stop", "intergenic"))
    ax.bar(i, other, bottom=bottom, width=0.66, color=LGREY, ec="white", lw=0.6)
ax.set_xticks(range(3))
ax.set_xticklabels([lab for _, lab in eps])
ax.set_ylim(0, 1)
ax.set_xlim(-0.55, 2.55)
ax.set_ylabel("Posterior inclusion probability")
for yy, lab, c in ((0.9, "Other rare", LGREY), (0.78, "rs181138434", BLUE), (0.66, "p.Ser166Ter", MAG)):
    ax.add_patch(Rectangle((1.06, yy - 0.025), 0.07, 0.05, transform=ax.transAxes, color=c, clip_on=False))
    ax.text(1.17, yy, lab, transform=ax.transAxes, fontsize=6, va="center")
panel_letter(fig, ax, "E", dx_mm=-11, dy_mm=-1)

# ---- F: plasma PLOD2 protein QTLs (FinnGen SomaScan)
ax = mm_axes(fig, 148, 12, 20, 38)
style_axes(ax)
pq = reg["pqtl"]
rows_f = [("stop", "p.Ser166Ter", MAG), ("intergenic", "rs181138434", PAL["magenta_light"]),
          ("rare_4", "chr3:146019634", PAL["magenta_light"]), ("common_risk", "rs374353280", BLUE),
          ("rs6801418", "rs6801418-C", GREY)]
for i, (k, lab, c) in enumerate(rows_f):
    q = pq[k]
    lc = {PAL["magenta_light"]: PAL["mauve"], GREY: PAL["ink2"]}.get(c, c)
    ax.plot([q["beta_lo"], q["beta_hi"]], [-i, -i], color=lc, lw=0.9)
    ax.scatter([q["beta"]], [-i], s=12, color=c, ec=INK, lw=0.3, zorder=3)
ax.axvline(0, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_yticks([-i for i in range(len(rows_f))])
ax.set_yticklabels([lab for _, lab, _ in rows_f])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(-len(rows_f) + 0.4, 0.6)
ax.set_xlim(-3.9, 0.7)
ax.set_xticks([-3, -2, -1, 0])
ax.set_xlabel("Plasma PLOD2\n(SD per allele)")
panel_letter(fig, ax, "F", dx_mm=-22, dy_mm=-1)

audit_text(fig)
save(fig, str(FIG / "fig1"))

# ============================================================== Figure 2
fig = new_figure(height_mm=52)
M = reg["mediation"]

# ---- A: osteoarthritis effect against plasma PLOD2 effect
ax = mm_axes(fig, 13, 11, 40, 36)
style_axes(ax)
xs = np.linspace(-2.4, 0.5, 50)
ratio, rse = M["ratio_logodds_per_sd"], M["ratio_se"]
ax.fill_between(xs, xs * (ratio - 1.96 * rse), xs * (ratio + 1.96 * rse), color=PAL["magenta_light"], lw=0, zorder=0)
ax.plot(xs, xs * ratio, color=MAG, lw=0.8)
e = lof["endpoints"]["M13_ARTHROSIS_INCLAVO"]
q = pq["stop"]
ax.errorbar([q["beta"]], [e["beta"]], xerr=[[q["beta"] - q["beta_lo"]], [q["beta_hi"] - q["beta"]]],
            yerr=[[1.96 * e["se"]], [1.96 * e["se"]]], fmt="o", ms=3.5, color=MAG, mec=INK, mew=0.3, elinewidth=0.6,
            capsize=0)
ax.errorbar([M["rs6801418_plasma_beta_external"]], [M["rs6801418_oa_beta_obs"]],
            xerr=[[1.96 * M["rs6801418_plasma_se_external"]], [1.96 * M["rs6801418_plasma_se_external"]]],
            yerr=[[1.96 * M["rs6801418_oa_se"]], [1.96 * M["rs6801418_oa_se"]]], fmt="o", ms=3.5, color=BLUE,
            mec=INK, mew=0.3, elinewidth=0.6, capsize=0, zorder=4)
ax.axhline(0, color=PAL["mid2"], lw=0.4, zorder=0)
ax.axvline(0, color=PAL["mid2"], lw=0.4, zorder=0)
ax.set_xlim(-2.4, 0.5)
ax.set_ylim(-0.6, 0.2)
ax.set_xlabel("Plasma PLOD2 (SD per allele)")
ax.set_ylabel("Log odds, any osteoarthritis")
ax.text(q["beta"] + 0.08, e["beta"] - 0.03, "p.Ser166Ter", fontsize=6, va="top")
ax.text(M["rs6801418_plasma_beta_external"] - 0.05, 0.05, "rs6801418-A", fontsize=6, ha="right")
panel_letter(fig, ax, "A", dx_mm=-11, dy_mm=-1)

# ---- B: predicted against observed osteoarthritis effect of rs6801418-A
ax = mm_axes(fig, 69, 11, 22, 36)
style_axes(ax)
vals = [(0, M["rs6801418_oa_pred"], M["rs6801418_oa_pred_lo"], M["rs6801418_oa_pred_hi"], MAG),
        (1, M["rs6801418_oa_beta_obs"], M["rs6801418_oa_obs_lo"], M["rs6801418_oa_obs_hi"], BLUE)]
for i, v, lo, hi, c in vals:
    ax.plot([i, i], [lo, hi], color=c, lw=0.9)
    ax.scatter([i], [v], s=14, color=c, ec=INK, lw=0.3, zorder=3)
ax.axhline(0, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([0, 1])
ax.set_xticklabels(["Predicted", "Observed"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(-0.02, 0.14)
ax.set_ylabel("Log odds per A allele")
panel_letter(fig, ax, "B", dx_mm=-12, dy_mm=-1)

# ---- C: rs6801418-A and plasma PLOD2 in two SomaScan studies
ax = mm_axes(fig, 107, 11, 22, 36)
style_axes(ax)
ext, ese = M["rs6801418_plasma_beta_external"], M["rs6801418_plasma_se_external"]
fgv, fse = M["rs6801418_plasma_beta_finngen"], M["rs6801418_plasma_se_finngen"]
for i, v, s_, c in ((0, ext, ese, BLUE), (1, fgv, fse, GREY)):
    ax.plot([i, i], [v - 1.96 * s_, v + 1.96 * s_], color=c if c != GREY else PAL["ink2"], lw=0.9)
    ax.scatter([i], [v], s=14, color=c, ec=INK, lw=0.3, zorder=3)
ax.axhline(0, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([0, 1])
ax.set_xticklabels(["Published", "FinnGen"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(-0.25, 0.32)
ax.set_ylabel("Plasma PLOD2 (SD per A allele)")
panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=-1)

# ---- D: power of the UK Biobank burden test
ax = mm_axes(fig, 145, 11, 23, 36)
style_axes(ax)
P = ukb["power"]
ax.bar([0, 1], [P["finngen_hip"]["power"], P["finngen_any"]["power"]], width=0.6, color=[MAG, PAL["magenta_light"]],
       ec=INK, lw=0.3)
ax.axhline(0.8, color=INK, lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([0, 1])
ax.set_xticklabels([f"OR {P['finngen_hip']['OR']:.2f}", f"OR {P['finngen_any']['OR']:.2f}"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 1)
ax.set_ylabel("Power, UK Biobank hip")
panel_letter(fig, ax, "D", dx_mm=-12, dy_mm=-1)

audit_text(fig)
save(fig, str(FIG / "fig2"))

for f in ("fig1.png", "fig2.png"):
    shutil.copyfile(FIG / f, SITE / f)
print("figures written")
