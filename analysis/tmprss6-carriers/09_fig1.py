#!/usr/bin/env python3
"""Figure 1: heterozygous TMPRSS6 loss of function and iron-deficiency anemia in UK Biobank exomes.

Reads only results/ and numbers.json; writes figures/fig1.{pdf,png} and copies fig1.png to the site folder.
"""
import json
import shutil

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

from common import HERE, RES, FIG, SITE, D50, BELL_2021_OR
from figstyle import (PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene)

N = json.loads((HERE / "numbers.json").read_text())
cor = pd.read_csv(RES / "carrier_or.tsv", sep="\t")
pv = pd.read_csv(RES / "plof_variants_d50.tsv", sep="\t")
loo = pd.read_csv(RES / "leave_one_out_d50.tsv", sep="\t")
red = pd.read_csv(RES / "red_cell.tsv", sep="\t")
pan = pd.read_csv(RES / "anaemia_panel.tsv", sep="\t")
pw = pd.read_csv(RES / "phewas_plof.tsv", sep="\t")

C_PLOF, C_SYN, C_HI, C_GREY = PAL["blue"], PAL["mid"], PAL["magenta"], PAL["mid"]
fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: schematic of the hepcidin axis
ax = mm_axes(fig, 3, 60, 50, 44)
ax.set_xlim(0, 50)
ax.set_ylim(0, 44)
ax.axis("off")
cols = {"Two copies": 23.0, "One copy": 38.5}
BAR = 11.0
rows_a = [("Matriptase-2", 26.0, (1.0, 0.5), PAL["blue_light"]),
          ("Hepcidin", 16.0, (0.35, 0.8), PAL["magenta_light"]),
          ("Iron uptake", 6.0, (1.0, 0.45), PAL["wheat"])]
ax.text(18.0, 36.6, gene("TMPRSS6"), ha="right", va="center", fontsize=6.5)
for j, (head, x0) in enumerate(cols.items()):
    ax.text(x0 + BAR / 2, 42.0, head, ha="center", va="center", fontsize=6.5)
    for k in range(2):
        ok = k < (2 - j)
        yk = 37.6 - 2.6 * k
        ax.add_patch(FancyBboxPatch((x0 + 1.5, yk - 0.75), BAR - 3, 1.5, boxstyle="round,pad=0.1,rounding_size=0.5",
                                    fc=PAL["blue"] if ok else "white", ec=PAL["blue"], lw=0.6))
        if not ok:
            ax.plot([x0 + 2.6, x0 + BAR - 2.6], [yk - 1.1, yk + 1.1], color=PAL["red"], lw=0.8)
for lab, y, lev, col in rows_a:
    ax.text(18.0, y, lab, ha="right", va="center", fontsize=6.5)
    for j, x0 in enumerate(cols.values()):
        ax.add_patch(FancyBboxPatch((x0, y - 2.0), BAR * lev[j], 4.0, boxstyle="round,pad=0.15,rounding_size=0.8",
                                    fc=col, ec="none"))
for y_top, y_bot in ((23.2, 19.2), (13.2, 9.2)):  # inhibition arrows: matriptase-2 -| hepcidin -| iron uptake
    ax.plot([20.0, 20.0], [y_top, y_bot], color=INK, lw=0.7)
    ax.plot([19.0, 21.0], [y_bot, y_bot], color=INK, lw=0.9)
panel_letter(fig, ax, "A", dx_mm=-2.0, dy_mm=-2.5)

# ---------------------------------------------------------------- B: QQ plot of binary phenotypes
ax = mm_axes(fig, 66, 63, 34, 37)
style_axes(ax)
pb = pw[pw.binary].sort_values("Pvalue_Burden").reset_index(drop=True)
n = len(pb)
obs = -np.log10(pb.Pvalue_Burden.values)
exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
is50 = (pb.analysis_id == D50).values
is64 = (pb.analysis_id == "icd_first_occurrence-130648-both_sexes--").values
ax.plot([0, 4.0], [0, 4.0], ls="--", color=PAL["ink2"], lw=0.5)
ax.scatter(exp[~(is50 | is64)], obs[~(is50 | is64)], s=4, color=PAL["mid"], lw=0, zorder=2)
ax.scatter(exp[is64], obs[is64], s=10, color=PAL["blue"], lw=0, zorder=3)
ax.scatter(exp[is50], obs[is50], s=14, color=C_HI, lw=0, zorder=3)
ax.text(exp[is50][0] - 0.12, obs[is50][0], "Iron-deficiency\nanemia (D50)", ha="right", va="center", fontsize=6)
ax.text(exp[is64][0] - 0.25, obs[is64][0] + 0.75, "Other\nanemias (D64)", ha="right", va="center", fontsize=6)
ax.axhline(-np.log10(N["bonferroni_p"]), color=PAL["ink2"], lw=0.5, ls=":")
ax.set_xlim(0, 3.9)
ax.set_ylim(0, 8.2)
ax.set_xlabel("Expected \u2212log$_{10}$ P")
ax.set_ylabel("Observed \u2212log$_{10}$ P")
panel_letter(fig, ax, "B", dx_mm=-9.5)

# ---------------------------------------------------------------- C: carrier odds ratios
ax = mm_axes(fig, 135, 63, 34, 37)
style_axes(ax)
C = cor[cor.analysis_id == D50].set_index("mask")
rows = [(f"pLoF, {N['plof_variants']} variants", C.loc["pLoF", "crude_or"], C.loc["pLoF", "or_lo"], C.loc["pLoF", "or_hi"], C_PLOF, "o"),
        ("pLoF, one variant left out", None, loo.crude_or.min(), loo.crude_or.max(), C_PLOF, "span"),
        ("Icelandic frameshift, published", BELL_2021_OR[0], BELL_2021_OR[1], BELL_2021_OR[2], PAL["violet"], "D"),
        ("pLoF and missense", C.loc["pLoF|missense|LC", "crude_or"], C.loc["pLoF|missense|LC", "or_lo"],
         C.loc["pLoF|missense|LC", "or_hi"], PAL["dusty"], "o"),
        ("Missense", C.loc["missense|LC", "crude_or"], C.loc["missense|LC", "or_lo"], C.loc["missense|LC", "or_hi"],
         PAL["dusty"], "o"),
        ("Synonymous", C.loc["synonymous", "crude_or"], C.loc["synonymous", "or_lo"], C.loc["synonymous", "or_hi"],
         C_SYN, "o")]
for i, (lab, o, lo, hi, col, mk) in enumerate(rows):
    y = len(rows) - 1 - i
    if mk == "span":
        ax.plot([lo, hi], [y, y], color=col, lw=2.6, solid_capstyle="butt")
    else:
        ax.plot([lo, hi], [y, y], color=col, lw=0.8)
        ax.scatter([o], [y], s=16, marker=mk, color=col, lw=0, zorder=3)
    ax.text(-0.04, y, lab, ha="right", va="center", fontsize=6, transform=ax.get_yaxis_transform())
ax.axvline(1, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_xscale("log")
ax.set_xlim(0.8, 6)
ax.set_xticks([1, 2, 4])
ax.set_xticklabels(["1", "2", "4"])
ax.minorticks_off()
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Carrier odds ratio, D50")
panel_letter(fig, ax, "C", dx_mm=-31)

# ---------------------------------------------------------------- D: observed and expected case carriers per variant
ax = mm_axes(fig, 33, 10, 26, 40)
style_axes(ax)
top = pv[pv.carriers >= 10].copy()
rest = pv[pv.carriers < 10]
labels = [f"{h} ({c})" for h, c in zip(top.hgvsp.where(top.hgvsp.astype(str) != "nan", top.hgvsc), top.carriers)]
obs_c = list(top.carriers_cases) + [rest.carriers_cases.sum()]
exp_c = list(top.expected_cases) + [rest.expected_cases.sum()]
labels.append(f"Other {len(rest)} variants ({int(rest.carriers.sum())})")
ys = np.arange(len(obs_c))[::-1]
ax.barh(ys, obs_c, height=0.62, color=C_PLOF, lw=0)
for y, e in zip(ys, exp_c):
    ax.plot([e, e], [y - 0.42, y + 0.42], color=INK, lw=0.9)
ax.set_yticks(ys)
ax.set_yticklabels(labels, fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, max(obs_c) * 1.12)
ax.set_xlabel("Carriers with iron-deficiency anemia")
panel_letter(fig, ax, "D", dx_mm=-31)

# ---------------------------------------------------------------- E: anemia phenotypes, signed burden z
ax = mm_axes(fig, 96, 10, 24, 40)
style_axes(ax)
short = {"Iron-deficiency anaemia (D50)": "Iron-deficiency anemia, D50",
         "Iron-deficiency anaemia, self-reported": "Iron-deficiency anemia, self-report",
         "Other anaemias (D64)": "Other anemias, D64",
         "Anaemia in chronic disease (D63)": "Anemia in chronic disease, D63",
         "Vitamin B12 deficiency anaemia (D51)": "B12 deficiency anemia, D51",
         "Folate deficiency anaemia (D52)": "Folate deficiency anemia, D52",
         "Pernicious anaemia, self-reported": "Pernicious anemia, self-report"}
P = pan[pan["mask"] == "pLoF"].reset_index(drop=True)
S = pan[pan["mask"] == "synonymous"].set_index("analysis_id")
ys = np.arange(len(P))[::-1]
for y, (_, x) in zip(ys, P.iterrows()):
    ax.plot([0, x.z], [y, y], color=PAL["light"], lw=0.6, zorder=1)
    ax.scatter([S.loc[x.analysis_id, "z"]], [y], s=12, facecolor="white", edgecolor=PAL["ink2"], lw=0.6, zorder=3)
    ax.scatter([x.z], [y], s=14, color=C_HI if x.analysis_id == D50 else C_PLOF, lw=0, zorder=4)
for v in (-1.96, 1.96):
    ax.axvline(v, color=PAL["ink2"], lw=0.5, ls=":")
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_yticks(ys)
ax.set_yticklabels([short[p] for p in P.phenotype], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-2.5, 6.2)
ax.set_xlabel("Burden z score")
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "E", dx_mm=-35)

# ---------------------------------------------------------------- F: red-cell indices, per-allele effect
ax = mm_axes(fig, 143, 10, 26, 40)
style_axes(ax)
order = ["MCH", "MCV", "RDW", "Haemoglobin", "Haematocrit", "MCHC"]
Rp = red[red["mask"] == "pLoF"].set_index("trait").loc[order]
Rs = red[red["mask"] == "synonymous"].set_index("trait").loc[order]
ys = np.arange(len(order))[::-1]
for y, t in zip(ys, order):
    ax.plot([Rp.loc[t, "lo_ivw"], Rp.loc[t, "hi_ivw"]], [y + 0.12, y + 0.12], color=C_PLOF, lw=0.8)
    ax.scatter([Rp.loc[t, "beta_ivw"]], [y + 0.12], s=14, color=C_PLOF, lw=0, zorder=3)
    ax.plot([Rs.loc[t, "lo_ivw"], Rs.loc[t, "hi_ivw"]], [y - 0.18, y - 0.18], color=PAL["ink2"], lw=0.8)
    ax.scatter([Rs.loc[t, "beta_ivw"]], [y - 0.18], s=12, facecolor="white", edgecolor=PAL["ink2"], lw=0.6, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_yticks(ys)
ax.set_yticklabels([{"Haemoglobin": "Hemoglobin", "Haematocrit": "Hematocrit"}.get(t, t) for t in order], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-1.0, 1.0)
ax.set_xlabel("Effect per allele (SD)")
ax.spines["left"].set_visible(False)
ax.scatter([], [], s=14, color=C_PLOF, lw=0, label="pLoF")
ax.scatter([], [], s=12, facecolor="white", edgecolor=PAL["ink2"], lw=0.6, label="Synonymous")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.99), ncol=2, fontsize=5.5, handletextpad=0.2, columnspacing=0.8)
panel_letter(fig, ax, "F", dx_mm=-16)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("09_fig1.py: done", flush=True)
