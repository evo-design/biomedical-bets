#!/usr/bin/env python3
"""Figure 1: the iron-raising TMPRSS6 rs855791 allele, anaemia codes and iron prescriptions in three biobanks.

Reads only results/, numbers.json and the literature constants in common.py; writes figures/fig1.{pdf,png} and copies
fig1.png to the site folder.
"""
import json
import shutil

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

from common import HERE, RES, FIG, SITE, META2025
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene

N = json.loads((HERE / "numbers.json").read_text())
df = pd.read_csv(RES / "associations.tsv", sep="\t").drop_duplicates(["cohort", "phenotype", "group"])
pw = pd.read_csv(RES / "power.tsv", sep="\t")
curve = pd.read_csv(RES / "power_curve.tsv", sep="\t")
row = lambda c, p, g=None: df[(df.cohort == c) & (df.phenotype == p) & ((df.group == g) if g else True)].iloc[0]  # noqa

C_AOU, C_UKB, C_FG, C_RX, C_META = PAL["blue"], PAL["violet"], PAL["sage"], PAL["magenta"], PAL["ink2"]
fig = new_figure(height_mm=108)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 2, 56, 46, 48)
ax.set_xlim(0, 46)
ax.set_ylim(0, 48)
ax.axis("off")
steps = [("rs855791 G allele (Ala736)", PAL["blue_light"]),
         ("More matriptase-2 activity", PAL["blue_light"]),
         ("Less hepcidin", PAL["magenta_light"]),
         ("More iron absorbed", PAL["wheat"]),
         ("Higher hemoglobin and MCV", PAL["light"]),
         ("Fewer anemia codes and\niron prescriptions", PAL["sage_light"])]
ys = np.linspace(44, 4, len(steps))
for i, ((txt, col), y) in enumerate(zip(steps, ys)):
    h = 5.6 if "\n" in txt else 4.4
    ax.add_patch(FancyBboxPatch((4, y - h / 2), 38, h, boxstyle="round,pad=0.2,rounding_size=1.0", fc=col, ec="none"))
    ax.text(23, y, txt, ha="center", va="center", fontsize=6.2)
    if i < len(steps) - 1:
        y2 = ys[i + 1] + (2.9 if "\n" in steps[i + 1][0] else 2.3)
        ax.annotate("", xy=(23, y2 + 0.3), xytext=(23, y - h / 2 - 0.4),
                    arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6, mutation_scale=5))
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-0.5)

# ---------------------------------------------------------------- B: forest plot of odds ratios per G allele
ax = mm_axes(fig, 104, 58, 64, 45)
style_axes(ax)
items = [("All of Us (US)", None, None),
         ("Anemia", ("All of Us", "BI_164"), C_AOU),
         ("Microcytic anemia", ("All of Us", "BI_164.1"), C_AOU),
         ("Iron deficiency", ("All of Us", "EM_247.88"), C_AOU),
         ("Oral iron prescriptions", ("All of Us", "B03AA"), C_RX),
         ("UK Biobank", None, None),
         ("Iron-deficiency anemia", ("UK Biobank", "icd10-D50-both_sexes"), C_UKB),
         ("Iron prescriptions", ("UK Biobank", "prescriptions-iron_supplement-both_sexes"), C_RX),
         ("FinnGen", None, None),
         ("Iron-deficiency anemia", ("FinnGen", "D3_ANAEMIA_IRONDEF"), C_FG),
         ("Anemia", ("FinnGen", "D3_ANAEMIA"), C_FG),
         ("2025 meta-analysis, allele not stated", "meta", C_META)]
n = len(items)
for i, (lab, k, col) in enumerate(items):
    y = n - 1 - i
    if k is None:
        ax.text(-0.04, y, lab, ha="right", va="center", fontsize=6.2, transform=ax.get_yaxis_transform())
        continue
    if k == "meta":
        o, lo, hi, mk = META2025["or_"], META2025["lo"], META2025["hi"], "D"
    else:
        x = row(*k, "outcome")
        o, lo, hi, mk = x.or_, x.or_lo, x.or_hi, "o"
    ax.plot([lo, hi], [y, y], color=col, lw=0.8)
    ax.scatter([o], [y], s=14 if mk == "o" else 16, marker=mk, color=col, lw=0, zorder=3)
    ax.text(-0.04, y, "  " + lab, ha="right", va="center", fontsize=5.8, transform=ax.get_yaxis_transform())
ax.axvline(1, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_xscale("log")
ax.set_xlim(0.6, 1.12)
ax.set_xticks([0.6, 0.7, 0.8, 0.9, 1.0, 1.1])
ax.set_xticklabels(["0.6", "0.7", "0.8", "0.9", "1", "1.1"])
ax.minorticks_off()
ax.set_ylim(-0.6, n - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Odds ratio per G allele")
panel_letter(fig, ax, "B", dx_mm=-50)

# ---------------------------------------------------------------- C: intermediate traits
ax = mm_axes(fig, 24, 10, 28, 36)
style_axes(ax)
tr = [("Serum iron, US", ("All of Us", "3002400"), C_AOU), ("Hemoglobin, US", ("All of Us", "3000963"), C_AOU),
      ("MCV, US", ("All of Us", "3023599"), C_AOU), ("Ferritin, US", ("All of Us", "3001122"), C_AOU),
      ("Hemoglobin, UK", ("UK Biobank", "continuous-30020-both_sexes-irnt"), C_UKB),
      ("MCV, UK", ("UK Biobank", "continuous-30040-both_sexes-irnt"), C_UKB)]
ys = np.arange(len(tr))[::-1]
for y, (lab, k, col) in zip(ys, tr):
    x = row(*k, "trait")
    ax.plot([x.lo, x.hi], [y, y], color=col, lw=0.8)
    ax.scatter([x.beta], [y], s=14, color=col, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_yticks(ys)
ax.set_yticklabels([t[0] for t in tr], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.02, 0.19)
ax.set_xticks([0, 0.05, 0.1, 0.15])
ax.set_xticklabels(["0", "0.05", "0.1", "0.15"])
ax.set_xlabel("Effect per G allele (norm. units)")
panel_letter(fig, ax, "C", dx_mm=-22)

# ---------------------------------------------------------------- D: power of the 2025 meta-analysis design
ax = mm_axes(fig, 70, 10, 38, 36)
style_axes(ax)
ax.plot(curve.n_cases, 100 * curve.power, color=PAL["blue_dark"], lw=0.9)
ax.axhline(80, color=PAL["ink2"], lw=0.5, ls=":")
m = pw[(pw.cohort == "All of Us") & (pw.phenotype == "BI_164")].iloc[0]
ax.scatter([META2025["cases"]], [100 * m.power_meta2025], s=16, marker="D", color=C_META, lw=0, zorder=3)
ax.text(1200, 100 * m.power_meta2025 + 16, "2025 meta-\nanalysis", fontsize=6, ha="center",
        va="bottom")
for k, col, lab in [(("All of Us", "BI_164"), C_AOU, "All of Us"), (("UK Biobank", "icd10-D50-both_sexes"), C_UKB, "UK Biobank"),
                    (("FinnGen", "D3_ANAEMIA_IRONDEF"), C_FG, "FinnGen")]:
    nc = row(*k, "outcome").n_cases
    ax.axvline(nc, color=col, lw=0.7, ymax=0.97)
    ax.text(nc * 0.93, 4, lab, rotation=90, ha="right", va="bottom", fontsize=5.5)
ax.set_xscale("log")
ax.set_xlim(500, 120000)
ax.set_ylim(0, 102)
ax.set_xticks([1000, 10000, 100000])
ax.set_xticklabels(["1,000", "10,000", "100,000"])
ax.set_xlabel("Cases in an allelic test")
ax.set_ylabel("Power (%)")
panel_letter(fig, ax, "D", dx_mm=-9)

# ---------------------------------------------------------------- E: classes of iron preparation, All of Us
ax = mm_axes(fig, 141, 10, 27, 36)
style_axes(ax)
cl = [("Oral bivalent iron", "B03AA"), ("Oral trivalent iron", "B03AB"), ("Iron with folic acid", "B03AD"),
      ("Iron, other combinations", "B03AE"), ("Any iron preparation", "B03A")]
ys = np.arange(len(cl))[::-1]
for y, (lab, p) in zip(ys, cl):
    x = row("All of Us", p, "iron_drug")
    col = C_RX if p in ("B03AA", "B03AB") else PAL["mid"]
    ax.plot([x.or_lo, x.or_hi], [y, y], color=col, lw=0.8)
    ax.scatter([x.or_], [y], s=14, color=col, lw=0, zorder=3)
ax.axvline(1, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_yticks(ys)
ax.set_yticklabels([c[0] for c in cl], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0.89, 1.03)
ax.set_xticks([0.9, 0.95, 1.0])
ax.set_xticklabels(["0.9", "0.95", "1"])
ax.set_xlabel("Odds ratio per G allele")
panel_letter(fig, ax, "E", dx_mm=-29)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("09_fig1.py: done", flush=True)
