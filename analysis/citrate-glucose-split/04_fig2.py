"""Figure 2: the red-cell signal of the common FAM234A-region allele, and its absence from FAM234A loss-of-function
carriers in All of Us (reads results/ only)."""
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

fig = new_figure(height_mm=56)
TR = [("glucose", "Glucose"), ("hba1c", "HbA1c"), ("mch", "MCH"), ("t2d_e11", "Type 2 diabetes (E11)")]


def grouped(ax, vals, labels, series, cols, xlim, xlabel):
    n = len(labels)
    h = 0.36
    for j, (name, c) in enumerate(zip(series, cols)):
        for i in range(n):
            y = n - 1 - i + (h / 2 if j == 0 else -h / 2)
            ax.barh(y, vals[j][i], height=h, color=c, lw=0)
    ax.axvline(0, color=INK, lw=0.5)
    for x in (-1.96, 1.96):
        ax.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)), zorder=0)
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels[::-1])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(*xlim)
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlabel(xlabel)
    style_axes(ax)


# ---------------------------------------------------------------- A: per-allele z, Pan-UKB European ancestry
vals = []
for rs in ["rs190196077", "rs17250977"]:
    row = []
    for t, _ in TR:
        x = V[(V.rsid == rs) & (V.source == "Pan-UKB EUR") & (V.trait == t)].iloc[0]
        row.append(x.beta / x.se)
    vals.append(row)
axA = mm_axes(fig, 36, 12, 44, 36)
grouped(axA, vals, [t[1] for t in TR], ["rs190196077-A", "rs17250977-G"], [PAL["magenta"], PAL["blue"]], (-8, 13),
        "z per citrate-lowering allele")
axA.set_xticks([-5, 0, 5, 10])
axA.set_xticklabels(["−5", "0", "5", "10"])
for k, (name, c, sub) in enumerate([("rs190196077-A", PAL["magenta"], "near " + gene("FAM234A")),
                                    ("rs17250977-G", PAL["blue"], gene("ANKH"))]):
    yy = 3.55 - 0.55 * k
    axA.barh(yy, 1.2, left=5.2, height=0.3, color=c, lw=0)
    axA.text(6.8, yy, f"{name}, {sub}", fontsize=5.5, va="center", ha="left")
panel_letter(fig, axA, "A", dx_mm=-34, dy_mm=2)

# ---------------------------------------------------------------- B: All of Us FAM234A burden, pLoF and synonymous
TB = [("glucose", "Blood glucose"), ("hba1c", "HbA1c"), ("mcv", "MCV"), ("mch", "MCH")]
vals = []
for ann in ["pLoF", "synonymous"]:
    row = []
    for t, _ in TB:
        x = B[(B.gene == "FAM234A") & (B.source == f"All of Us {ann}") & (B.trait == t)].iloc[0]
        row.append(x.z)
    vals.append(row)
axB = mm_axes(fig, 118, 12, 48, 36)
grouped(axB, vals, [t[1] for t in TB], ["pLoF", "synonymous"], [PAL["magenta"], PAL["mid"]], (-8, 6),
        gene("FAM234A") + " burden z, All of Us")
axB.set_xticks([-6, -4, -2, 0, 2, 4])
axB.set_xticklabels(["−6", "−4", "−2", "0", "2", "4"])
for k, (name, c) in enumerate([("Loss of function", PAL["magenta"]), ("Synonymous", PAL["mid"])]):
    yy = 3.55 - 0.55 * k
    axB.barh(yy, 0.8, left=2.2, height=0.3, color=c, lw=0)
    axB.text(3.2, yy, name, fontsize=5.5, va="center", ha="left")
panel_letter(fig, axB, "B", dx_mm=-26, dy_mm=2)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
