#!/usr/bin/env python3
"""Figure 2: three further lines of evidence.
(A) SuSiE fine-mapping of gallstones around ABCG5/ABCG8: posterior inclusion probability (PIP) by position, with the
top variant of each credible set and the PLEKHH2 variant; (B) gene-level burden z in FinnGen (one variant per mask)
and in UK Biobank exomes (many variants per mask); (C) odds ratios of the C2 deletion and of the HLA-DR15 tag allele
for type 1 diabetes and multiple sclerosis in FinnGen.
Reads results/ and numbers.json; writes figures/fig2.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import FG, FIG, HERE, RES, SITE, REPO

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
MINUS = "\u2212"
LOF_C = PAL["magenta"]
fig = new_figure(height_mm=52)

# ------------------------------------------------------------------ A: SuSiE PIP at the gallstone locus
CS = pd.read_csv(RES / "susie_cholelith_cs.tsv", sep="\t")
S = pd.read_csv(RES / "susie_cholelith_window.tsv", sep="\t")
GN = pd.read_csv(RES / "genes.tsv", sep="\t", dtype={"chrom": str})
xlo, xhi = 43.55, 43.95
axA = mm_axes(fig, 12, 12, 52, 34)
floor = 1e-12
d = S[S.cs < 0]
axA.scatter(d.position / 1e6, d.prob.clip(lower=floor), s=3, color=PAL["light"], lw=0, rasterized=True, zorder=2)
d = S[S.cs > 0]
axA.scatter(d.position / 1e6, d.prob.clip(lower=floor), s=6, color=PAL["blue"], lw=0, zorder=3)
axA.scatter(CS.position / 1e6, CS.prob, s=16, facecolor="none", edgecolor=PAL["blue_dark"], lw=0.7, zorder=4)
lof = S[S.v == "2:43679639:G:A"].iloc[0]
axA.scatter([lof.position / 1e6], [max(lof.prob, floor)], s=30, marker="X", color=LOF_C, edgecolor="white", lw=0.3,
            zorder=5)
axA.set_yscale("log")
axA.set_ylim(3e-13, 60)
axA.spines["left"].set_bounds(1e-12, 1)
axA.set_yticks([1e-12, 1e-9, 1e-6, 1e-3, 1])
axA.set_yticklabels(["10$^{" + MINUS + "12}$", "10$^{" + MINUS + "9}$", "10$^{" + MINUS + "6}$",
                     "10$^{" + MINUS + "3}$", "1"])
axA.set_xlim(xlo, xhi)
axA.set_xticks([43.6, 43.7, 43.8, 43.9])
axA.set_xlabel("Chromosome 2 position (Mb)")
axA.set_ylabel("Posterior inclusion probability")
for r in GN[GN.chrom == "2"].itertuples():
    if r.end < xlo * 1e6 or r.start > xhi * 1e6:
        continue
    axA.plot([max(r.start / 1e6, xlo), min(r.end / 1e6, xhi)], [8, 8], color=INK, lw=1.4, solid_capstyle="butt",
             clip_on=False)
axA.text(43.70, 13, "PLEKHH2", fontsize=5.5, ha="center", va="bottom", style="italic")
axA.text(43.85, 13, "ABCG5/8", fontsize=5.5, ha="center", va="bottom", style="italic")
style_axes(axA)
panel_letter(fig, axA, "A", dx_mm=-11, dy_mm=2)

# ------------------------------------------------------------------ B: FinnGen against UK Biobank burden
order = [("PLEKHH2", "gallstones"), ("C2", "type 1 diabetes"), ("VARS1", "lichen sclerosus"),
         ("DHPS", "familial hypercholesterolaemia")]
axB = mm_axes(fig, 92, 12, 30, 34)
for i, (g, lab) in enumerate(order):
    fz = N[f"burden_{g}_z"]
    uz = N[f"genebass_{g}_z_burden"]
    col = LOF_C if g != "DHPS" else PAL["ink2"]
    axB.plot([0, fz], [i - 0.15, i - 0.15], color=col, lw=2.2, solid_capstyle="butt")
    axB.plot([0, uz], [i + 0.15, i + 0.15], color=PAL["mid"], lw=2.2, solid_capstyle="butt")
axB.axvline(0, color=INK, lw=0.5)
for x in (-1.96, 1.96):
    axB.axvline(x, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)))
axB.set_yticks(range(len(order)))
axB.set_yticklabels([f"{gene(g)}, {lab}" if g != "DHPS" else f"{gene(g)}, familial\nhypercholesterolemia"
                     for g, lab in order], fontsize=5.5)
axB.set_ylim(len(order) - 0.4, -1.0)
axB.set_xlim(-9, 14)
axB.set_xticks([-5, 0, 5, 10])
axB.set_xticklabels([f"{MINUS}5", "0", "5", "10"])
axB.set_xlabel("Gene burden z")
axB.tick_params(axis="y", length=0)
style_axes(axB)
axB.spines["left"].set_visible(False)
axB.plot([3.2, 5.2], [-0.72, -0.72], color=LOF_C, lw=2.2, solid_capstyle="butt")
axB.text(5.8, -0.72, "FinnGen", fontsize=5.5, va="center")
axB.plot([3.2, 5.2], [-0.28, -0.28], color=PAL["mid"], lw=2.2, solid_capstyle="butt")
axB.text(5.8, -0.28, "UK Biobank", fontsize=5.5, va="center")
panel_letter(fig, axB, "B", dx_mm=-26, dy_mm=2)

# ------------------------------------------------------------------ C: C2 deletion and the DR15 tag
P = pd.read_csv(RES / "c2_dr15_pattern.tsv", sep="\t")
axC = mm_axes(fig, 145, 12, 25, 34)
yl = []
k = 0
for ep, epl in (("T1D", "Type 1 diabetes"), ("G6_MS", "Multiple sclerosis")):
    for var, vl, col in (("C2 28-bp deletion", "C2 deletion", LOF_C), ("rs3135388 A (DR15 tag)", "DR15 tag", PAL["blue"])):
        r = P[(P.endpoint == ep) & (P.variant == var)].iloc[0]
        y = k + (0.5 if ep == "G6_MS" else 0)
        axC.plot([r.lo, r.hi], [y, y], color=col, lw=0.9, solid_capstyle="butt")
        axC.scatter([r.OR], [y], s=13, color=col, lw=0, zorder=3)
        yl.append((y, f"{epl}, {vl}" if False else vl))
        k += 1
axC.axvline(1, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)))
axC.set_xscale("log")
axC.set_xlim(0.08, 4)
axC.set_xticks([0.1, 0.3, 1, 3])
axC.set_xticklabels(["0.1", "0.3", "1", "3"])
axC.set_yticks([y for y, _ in yl])
axC.set_yticklabels([gene("C2") + " deletion" if "C2" in t else t for _, t in yl], fontsize=5.5)
axC.set_ylim(4.0, -0.9)
axC.text(0.085, -0.65, "Type 1 diabetes", fontsize=5.5, va="center")
axC.text(0.085, 1.85, "Multiple sclerosis", fontsize=5.5, va="center")
axC.set_xlabel("Odds ratio (FinnGen)")
axC.tick_params(axis="y", length=0)
style_axes(axC)
axC.spines["left"].set_visible(False)
panel_letter(fig, axC, "C", dx_mm=-20, dy_mm=2)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2", "and", SITE / "fig2.png")
