"""Figure 1: citrate-lowering variation near FAM234A and at ANKH moves glucose in opposite directions (reads results/
and numbers.json only)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "citrate-glucose-split"
V = pd.read_csv(RES / "variants.tsv", sep="\t")
B = pd.read_csv(RES / "burden.tsv", sep="\t")
COL = {"rs190196077": PAL["magenta"], "rs17250977": PAL["blue"], "rs146886108": PAL["mid"]}


def v(rs, source, trait):
    x = V[(V.rsid == rs) & (V.source.str.startswith(source)) & (V.trait == trait)]
    assert len(x) == 1, (rs, source, trait)
    return x.iloc[0]


fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: citrate against glucose, per citrate-lowering allele
axA = mm_axes(fig, 16, 58, 52, 38)
axA.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
axA.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
lab = {"rs190196077": ("rs190196077-A", "near " + gene("FAM234A")),
       "rs17250977": ("rs17250977-G", gene("ANKH") + " intron"),
       "rs146886108": ("rs146886108-T", gene("ANKH") + " p.Arg187Gln")}
pos = {"rs190196077": (-0.095, -0.063, "right"), "rs17250977": (-0.150, 0.052, "left"),
       "rs146886108": (-0.040, -0.145, "right")}
for rs in ["rs146886108", "rs190196077", "rs17250977"]:
    src = "exome GWAS" if rs == "rs146886108" else "fine-mapping"
    c, g = v(rs, src, "citrate"), v(rs, "Pan-UKB", "glucose")
    axA.errorbar(c.beta, g.beta, xerr=1.96 * c.se, yerr=1.96 * g.se, fmt="o", color=COL[rs], ms=3.5, mew=0,
                 elinewidth=0.8, capsize=0, zorder=3)
    x, y, ha = pos[rs]
    axA.text(x, y, lab[rs][0] + "\n" + lab[rs][1], ha=ha, va="center", fontsize=5.5, linespacing=1.1)
axA.set_xlim(-0.2, 0.03)
axA.set_ylim(-0.17, 0.08)
axA.set_xticks([-0.2, -0.15, -0.1, -0.05, 0])
axA.set_xticklabels(["−0.2", "−0.15", "−0.1", "−0.05", "0"])
axA.set_yticks([-0.15, -0.1, -0.05, 0, 0.05])
axA.set_yticklabels(["−0.15", "−0.1", "−0.05", "0", "0.05"])
axA.set_xlabel("Citrate effect per allele (SD)")
axA.set_ylabel("Glucose effect per allele (SD)")
style_axes(axA)
panel_letter(fig, axA, "A", dx_mm=-14, dy_mm=2)

# ---------------------------------------------------------------- B: glucose in UK Biobank and in MAGIC
rows = [("rs190196077", "Pan-UKB", "glucose", "UK Biobank glucose, SD"),
        ("rs190196077", "MAGIC", "fasting_glucose", "MAGIC fasting glucose, mmol/L"),
        ("rs190196077", "MAGIC", "glucose_2h", "MAGIC 2-h glucose, mmol/L"),
        ("rs17250977", "Pan-UKB", "glucose", "UK Biobank glucose, SD"),
        ("rs17250977", "MAGIC", "fasting_glucose", "MAGIC fasting glucose, mmol/L")]
axB = mm_axes(fig, 120, 58, 48, 38)
ypos = [5.6, 4.6, 3.6, 1.4, 0.4]
for (rs, src, t, name), y in zip(rows, ypos):
    x = v(rs, src, t)
    lo, hi = x.beta - 1.96 * x.se, x.beta + 1.96 * x.se
    axB.plot([max(lo, -0.1), min(hi, 0.2)], [y, y], color=COL[rs], lw=0.9, solid_capstyle="butt")
    axB.plot([x.beta], [y], "o", color=COL[rs], ms=3.2, mew=0)
    axB.text(-0.112, y, name, ha="right", va="center", fontsize=5.5)
axB.text(-0.112, 6.45, "rs190196077-A, near " + gene("FAM234A"), ha="right", va="center", fontsize=6)
axB.text(-0.112, 2.25, "rs17250977-G, " + gene("ANKH"), ha="right", va="center", fontsize=6)
axB.axvline(0, color=INK, lw=0.5)
axB.set_xlim(-0.1, 0.2)
axB.set_xticks([-0.1, 0, 0.1, 0.2])
axB.set_xticklabels(["−0.1", "0", "0.1", "0.2"])
axB.set_ylim(-0.3, 6.9)
axB.set_yticks([])
axB.spines["left"].set_visible(False)
axB.set_xlabel("Effect per citrate-lowering allele")
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-50, dy_mm=2)

# ---------------------------------------------------------------- C: gene burden, citrate and glucose
genes = ["FAM234A", "ANKH", "SLC13A5"]
gcol = {"FAM234A": PAL["magenta"], "ANKH": PAL["blue"], "SLC13A5": PAL["mid"]}
axC = mm_axes(fig, 30, 10, 38, 28)
for i, g in enumerate(genes):
    x = B[(B.gene == g) & (B.trait == "citrate")].iloc[0]
    axC.barh(len(genes) - 1 - i, x.beta, color=gcol[g], height=0.6, lw=0)
axC.axvline(0, color=INK, lw=0.5)
axC.set_yticks(range(len(genes)))
axC.set_yticklabels([gene(g) for g in genes][::-1])
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_xlim(-0.7, 1.0)
axC.set_xticks([-0.5, 0, 0.5, 1])
axC.set_xticklabels(["−0.5", "0", "0.5", "1"])
axC.set_ylim(-0.6, len(genes) - 0.4)
axC.set_xlabel("Citrate burden effect (SD)")
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-26, dy_mm=2)

axD = mm_axes(fig, 84, 10, 40, 28)
mk = {"Genebass pLoF": ("o", "UK Biobank exomes"), "All of Us pLoF": ("s", "All of Us")}
for i, g in enumerate(genes):
    y = len(genes) - 1 - i
    for j, (src, (m, _)) in enumerate(mk.items()):
        x = B[(B.gene == g) & (B.source == src) & (B.trait == "glucose")].iloc[0]
        axD.plot([x.z], [y + (0.13 if j == 0 else -0.13)], m, color=gcol[g], ms=3.4 if m == "o" else 3.0, mew=0)
axD.axvline(0, color=INK, lw=0.5)
for xx in (-1.96, 1.96):
    axD.axvline(xx, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)), zorder=0)
axD.set_yticks(range(len(genes)))
axD.set_yticklabels([gene(g) for g in genes][::-1])
axD.tick_params(axis="y", length=0)
axD.spines["left"].set_visible(False)
axD.set_xlim(-6, 5)
axD.set_xticks([-6, -4, -2, 0, 2, 4])
axD.set_xticklabels(["−6", "−4", "−2", "0", "2", "4"])
axD.set_ylim(-0.6, len(genes) - 0.4)
axD.set_xlabel("Glucose, loss-of-function burden z")
style_axes(axD)
# legend for the two burden sources
lx, ly = 132, 30
for k, (src, (m, name)) in enumerate(mk.items()):
    yy = ly - 5 * k
    fig.lines.append(__import__("matplotlib").lines.Line2D([(lx) / 171.9], [yy / 104], marker=m, color=PAL["ink2"],
                                                           ms=3.2, mew=0, transform=fig.transFigure, ls="none"))
    fig.text((lx + 2.5) / 171.9, yy / 104, name, fontsize=5.5, va="center", ha="left")
panel_letter(fig, axD, "D", dx_mm=-14, dy_mm=2)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
