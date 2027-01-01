#!/usr/bin/env python3
"""Figure 1 of mhc-cancer-outliers.

(A) Cancer mortality against MHC class I gene number, with the fits without and with the two excluded rodents.
(B) P value for the MHC slope after leaving out each species in turn, from the 108-species and 106-species fits.
(C) Genome-wide duplicated-gene fraction of each assembly against its MHC class I gene number (all assemblies;
    open circles, species outside the cancer mortality fits).
(D) MHC slope with approximate 95% intervals across outcomes, covariates, and fitting choices, without and with the two.
Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to
site/assets/figures/mhc-cancer-outliers/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "mhc-cancer-outliers"
N = json.loads((HERE / "numbers.json").read_text())
MAG, BLUE, VIO, GREY, DARK, LIGHT = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"], PAL["ink2"], PAL["light"]
NMR, MARA = "Heterocephalus_glaber", "Dolichotis_patagonum"
rd = lambda f: pd.read_csv(RES / f, sep="\t")
MHC_TICKS = [1, 3, 10, 30]


def mhc_axis(ax):
    ax.set_xticks(np.log(np.array(MHC_TICKS) + 1))
    ax.set_xticklabels([str(t) for t in MHC_TICKS])
    ax.set_xlabel("MHC class I genes (log scale)")


fig = new_figure(height_mm=118)
TOP, H = 70, 40

# (A) logit cancer mortality against log(MHC + 1)
sp = rd("species.tsv")
sp = sp[sp.lmhc.notna() & (sp.CMR > 0)]
ax = mm_axes(fig, 13, TOP, 44, H)
style_axes(ax)
oth = sp[~sp.Species.isin([NMR, MARA])]
ax.scatter(oth.lmhc, oth.y, s=6, c=GREY, lw=0, zorder=3)
for s, c in ((NMR, VIO), (MARA, MAG)):
    r = sp[sp.Species == s].iloc[0]
    ax.scatter(r.lmhc, r.y, s=16, c=c, lw=0, zorder=4)
ln = rd("fitted_lines.tsv").set_index("fit")
xx = np.linspace(sp.lmhc.min(), sp.lmhc.max(), 50)
ax.plot(xx, ln.loc["excl", "intercept"] + ln.loc["excl", "slope"] * xx, color=DARK, lw=0.9, zorder=5)
ax.plot(xx, ln.loc["incl", "intercept"] + ln.loc["incl", "slope"] * xx, color=MAG, lw=0.9, ls=(0, (3, 1.5)), zorder=5)
rn, rm = sp[sp.Species == NMR].iloc[0], sp[sp.Species == MARA].iloc[0]
ax.text(rn.lmhc + 0.12, rn.y + 0.05, "Naked mole-rat", ha="left", va="center", fontsize=5.5)
ax.text(rm.lmhc + 0.12, rm.y, "Patagonian mara", ha="left", va="center", fontsize=5.5)
for yy, c, ls, t in ((-0.2, DARK, "-", f"Without the two, n = {N['cmr_excl_n']}"),
                     (-0.75, MAG, (0, (3, 1.5)), f"With the two, n = {N['cmr_incl_n']}")):
    ax.plot([0.6, 0.9], [yy, yy], color=c, lw=0.9, ls=ls)
    ax.text(0.97, yy, t, ha="left", va="center", fontsize=5.5)
mhc_axis(ax)
ax.set_xlim(0.5, 3.85)
ax.set_ylim(-6.0, 0.2)
ax.set_ylabel("Cancer mortality, logit")
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) leave each species out
ax = mm_axes(fig, 71, TOP, 44, H)
style_axes(ax)
for tag, c, sz in (("excl", LIGHT, 5), ("incl", GREY, 6)):
    lo = rd(f"loo_{tag}.tsv").sort_values("p").reset_index(drop=True)
    x = np.arange(1, len(lo) + 1)
    if tag == "excl":
        ax.scatter(x, lo.p, s=sz, c=PAL["blue_light"], lw=0, zorder=2)
        continue
    col = [MAG if s == MARA else (VIO if s == NMR else GREY) for s in lo.dropped]
    ax.scatter(x, lo.p, s=[16 if s in (NMR, MARA) else sz for s in lo.dropped], c=col, lw=0, zorder=3)
ax.set_yscale("log")
ax.axhline(0.05, color=DARK, lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.text(108, 0.06, "P = 0.05", ha="right", va="bottom", fontsize=5.5)
ax.text(5, N["loo_incl_drop_mara_p"], "Mara left out", ha="left", va="center", fontsize=5.5)
ax.text(5, N["loo_incl_drop_nmr_p"] * 0.95, "Naked mole-rat left out", ha="left", va="center", fontsize=5.5)
ax.text(108, 0.24, f"From the {N['cmr_incl_n']}-species fit", ha="right", va="center", fontsize=5.5)
ax.text(108, 2.2e-4, f"From the {N['cmr_excl_n']}-species fit", ha="right", va="center", fontsize=5.5)
ax.set_ylim(5e-5, 0.4)
ax.set_xlim(-2, 111)
ax.set_xticks([1, 50, 100])
ax.set_xlabel("Fits ranked by P value")
ax.set_ylabel("P for MHC slope, one species left out", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) duplicated-gene fraction against MHC count
du = rd("mhc_dup.tsv")  # all assemblies; in_cmr_fit = 0 for species with zero or missing cancer mortality
assert len(du) == N["dup_n_assemblies"] == N["spearman_mhc_dup_n"]
ax = mm_axes(fig, 129, TOP, 40, H)
style_axes(ax)
oth = du[~du.Species.isin([NMR, MARA])]
fit_in = oth[oth.in_cmr_fit == 1]
fit_out = oth[oth.in_cmr_fit == 0]
ax.scatter(fit_in.lmhc, 100 * fit_in.dup_frac, s=6, c=GREY, lw=0, zorder=3)
ax.scatter(fit_out.lmhc, 100 * fit_out.dup_frac, s=6, facecolors="none", edgecolors=GREY, lw=0.5, zorder=3)
ax.text(0.6, 30.5, "Open: not in the fits", ha="left", va="center", fontsize=5.5)
for s, c in ((NMR, VIO), (MARA, MAG)):
    r = du[du.Species == s].iloc[0]
    ax.scatter(r.lmhc, 100 * r.dup_frac, s=16, c=c, lw=0, zorder=4)
ax.axhline(15, color=DARK, lw=0.5, ls=(0, (2, 2)), zorder=1)
r = du[du.Species == MARA].iloc[0]
ax.text(r.lmhc + 0.12, 100 * r.dup_frac + 1.2, "Mara", ha="left", va="center", fontsize=5.5)
r = du[du.Species == NMR].iloc[0]
ax.text(r.lmhc - 0.12, 100 * r.dup_frac, "Naked\nmole-rat", ha="right", va="center", fontsize=5.5, linespacing=1.0)
ax.text(3.8, 15.8, "15% filter", ha="right", va="bottom", fontsize=5.5)
mhc_axis(ax)
ax.set_xlim(0.5, 3.85)
ax.set_ylim(0, 32)
ax.set_ylabel("Genes with two or more loci (%)")
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) slope forest
m = rd("models.tsv")
key = lambda mod, meth="REML": m[(m.model == mod) & (m.method == meth)].iloc[0]
rows = [
    ("Cancer mortality, as published", "cmr_excl", "cmr_incl", "REML"),
    ("Maximum likelihood fit", "cmr_excl", "cmr_incl", "ML"),
    ("Phylogenetic signal fixed at 0", "cmr_excl_lam0", "cmr_incl_lam0", "REML"),
    ("Phylogenetic signal fixed at 1", "cmr_excl_lam1", "cmr_incl_lam1", "REML"),
    ("Adding body mass and adult life expectancy", "cmr_cov_excl", "cmr_cov_incl", "REML"),
    ("Adding assembly duplicated-gene fraction", "cmr_dupcov_excl", "cmr_dupcov_incl", "REML"),
    ("Dropping assemblies above 15% duplicated", "cmr_dupfilter_excl", "cmr_dupfilter_incl", "REML"),
    ("Incidence of cancer mortality as outcome", "icm_excl", "icm_incl", "REML"),
]
singles = [("Naked mole-rat added alone", "cmr_add_nmr", VIO), ("Mara added alone", "cmr_add_mara", MAG)]
fmt_p = lambda p: f"{p:.2g}" if p >= 1e-3 else f"{p:.1e}".replace("e-0", "e-")
B2, H2 = 10, 46
ax = mm_axes(fig, 60, B2, 56, H2)
style_axes(ax)
nrow = len(rows) + len(singles)
PX1, PX2 = 1.05, 1.24  # P columns (axes fraction): without the two, with both or single add
ylab, ypos = [], []
for i, (lab, a, b, meth) in enumerate(rows):
    y = nrow - i
    for mod, dy, c, px in ((a, 0.17, DARK, PX1), (b, -0.17, MAG, PX2)):
        r = key(mod, meth)
        ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [y + dy] * 2, color=c, lw=0.8, zorder=3)
        ax.scatter([r.beta], [y + dy], s=9, c=c, lw=0, zorder=4)
        ax.text(px, y, fmt_p(r.p), ha="left", va="center", fontsize=5.5, transform=ax.get_yaxis_transform())
    ylab.append(lab)
    ypos.append(y)
for j, (lab, mod, c) in enumerate(singles):
    y = nrow - len(rows) - j
    r = key(mod)
    ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [y, y], color=c, lw=0.8, zorder=3)
    ax.scatter([r.beta], [y], s=9, c=c, lw=0, zorder=4)
    ax.text(PX2, y, fmt_p(r.p), ha="left", va="center", fontsize=5.5, transform=ax.get_yaxis_transform())
    ylab.append(lab)
    ypos.append(y)
ax.axvline(0, color=LIGHT, lw=0.6, zorder=0)
ax.set_yticks(ypos)
ax.set_yticklabels(ylab)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(0.4, nrow + 0.6)
ax.set_xlim(-1.0, 0.45)
ax.set_xlabel("MHC slope on logit cancer outcome (95% interval)")
for px, t in ((PX1, "P, without"), (PX2, "P, with")):
    ax.text(px, nrow + 0.75, t, ha="left", va="bottom", fontsize=5.5, transform=ax.get_yaxis_transform())
panel_letter(fig, ax, "D", dx_mm=-56)

# legend for D
lg = mm_axes(fig, 141, B2 + 18, 30, 16)
lg.axis("off")
lg.set_xlim(0, 1)
lg.set_ylim(0, 1)
for y, c, t in ((0.85, DARK, "Without the two rodents"), (0.55, MAG, "With both rodents")):
    lg.plot([0, 0.12], [y, y], color=c, lw=0.8)
    lg.scatter([0.06], [y], s=9, c=c, lw=0)
    lg.text(0.17, y, t, ha="left", va="center", fontsize=5.5)
lg.text(0, 0.2, f"Bottom rows: one rodent\nadded, {N['cmr_add_nmr_n']} species", ha="left", va="center", fontsize=5.5, linespacing=1.1)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("figure written")
