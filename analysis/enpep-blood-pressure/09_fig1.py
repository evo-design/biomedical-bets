#!/usr/bin/env python3
"""Figure 1 for enpep-blood-pressure: the ENPEP stop-gain lowers ENPEP in CSF and brain yet raises blood pressure.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Circle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
S = N["sumstats (01_sumstats.py)"]
P = N["public_rows (02_public_rows.py)"]
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "enpep-blood-pressure" / "fig1.png"

C_CSF, C_BRAIN, C_PERI, C_BP = PAL["magenta"], PAL["violet"], PAL["blue"], PAL["ink2"]


def forest(ax, rows, xlim, xlabel, zero=0.0):
    """rows: list of (label, est, lo, hi, colour, filled)."""
    for i, (lab, est, lo, hi, col, filled) in enumerate(rows):
        ax.plot([lo, hi], [i, i], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
        ax.scatter([est], [i], s=16, color=col if filled else "white", edgecolor=col, linewidth=0.8, zorder=3)
    ax.axvline(zero, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_ylim(len(rows) - 0.5, -0.6)
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    style_axes(ax)


fig = new_figure(height_mm=84)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 36, 56, 44)
axA.set_xlim(0, 56)
axA.set_ylim(0, 44)
axA.set_aspect("equal")
axA.axis("off")
# gene bar with the stop codon
axA.add_patch(FancyBboxPatch((15, 37.2), 26, 2.6, boxstyle="round,pad=0,rounding_size=0.8", facecolor=PAL["light"],
                             edgecolor=INK, lw=0.5))
axA.plot([26.5, 26.5], [36.6, 40.4], color=C_CSF, lw=1.4, solid_capstyle="butt")
axA.text(28, 41.4, "W413*", ha="left", va="bottom", fontsize=6)
axA.text(13.8, 38.5, "$\\mathcal{ENPEP}$", ha="right", va="center", fontsize=7)
# brain (left) and kidney (right)
axA.add_patch(Ellipse((13, 22), 19, 13, facecolor=PAL["violet_light"], edgecolor=INK, lw=0.5))
axA.add_patch(Ellipse((43, 22), 12, 15, facecolor=PAL["blue_light"], edgecolor=INK, lw=0.5))
axA.add_patch(Circle((37.6, 22), 2.6, facecolor="white", edgecolor="white", lw=0))
axA.text(13, 14.4, "brain, CSF", ha="center", va="top", fontsize=7)
axA.text(43, 14.4, "kidney, blood", ha="center", va="top", fontsize=7)
for x0, x1 in ((24, 15), (32, 41)):
    axA.add_patch(FancyArrowPatch((x0, 36.2), (x1, 29.6), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
axA.text(28, 32.4, "less APA", ha="center", va="center", fontsize=6)
# what APA does in each place
axA.text(13, 22, "Ang III\nraises BP", ha="center", va="center", fontsize=6, linespacing=1.1)
axA.text(44.2, 22, "clears\nAng II", ha="center", va="center", fontsize=6, linespacing=1.1)
# outcome in carriers
axA.add_patch(FancyBboxPatch((12, 1.2), 32, 6.4, boxstyle="round,pad=0,rounding_size=1.2", facecolor="white",
                             edgecolor=INK, lw=0.5))
axA.text(28, 4.4, "carriers: higher BP", ha="center", va="center", fontsize=7)
for x0 in (13, 43):
    axA.add_patch(FancyArrowPatch((x0, 10.4), (28 + (x0 - 28) * 0.45, 7.9), arrowstyle="-|>", mutation_scale=6,
                                  color=INK, lw=0.6))
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=-1)

# ------------------------------------------------------------------ B: ENPEP protein per A allele
axB = mm_axes(fig, 84, 52, 26, 22)
cs = S["csf_stop"]
rowsB = [("CSF, SomaScan", cs["beta"], cs["ci_lo"], cs["ci_hi"], C_CSF, True)]
for key, lab in (("gc_plasma_somascan_pietzner", "Plasma, SomaScan"), ("gc_plasma_olink_loya", "Plasma, Olink")):
    r = P[key]
    rowsB.append((lab, r["beta"], r["ci_lo"], r["ci_hi"], C_PERI, True))
forest(axB, rowsB, (-2.0, 0.25), "ENPEP protein\nper A allele (study units)")
panel_letter(fig, axB, "B", dx_mm=-24, dy_mm=5)

# ------------------------------------------------------------------ C: GTEx v10 ENPEP mRNA
g = pd.read_csv(RES / "gtex_v10_enpep.tsv", sep="\t")
axC = mm_axes(fig, 142, 12, 27, 66)
rowsC = []
for r in g.itertuples():
    col = C_BRAIN if r.group == "brain" else C_PERI
    rowsC.append((f"{r.label} ({r.het})", r.nes, r.ci_lo, r.ci_hi, col, r.p < 0.05))
# leave a gap between the brain tissues and the comparison tissues
nb = int((g.group == "brain").sum())
for i, (lab, est, lo, hi, col, filled) in enumerate(rowsC):
    y = i + (0.7 if i >= nb else 0)
    axC.plot([lo, hi], [y, y], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
    axC.scatter([est], [y], s=16, color=col if filled else "white", edgecolor=col, linewidth=0.8, zorder=3)
ys = [i + (0.7 if i >= nb else 0) for i in range(len(rowsC))]
axC.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
axC.set_yticks(ys)
axC.set_yticklabels([r[0] for r in rowsC])
axC.set_ylim(max(ys) + 0.6, -0.6)
axC.set_xlim(-1.6, 0.6)
axC.set_xticks([-1.5, -1.0, -0.5, 0, 0.5])
axC.set_xticklabels(["−1.5", "−1.0", "−0.5", "0", "0.5"])
axC.set_xlabel("$\\mathcal{ENPEP}$ mRNA per A allele\n(GTEx v10 NES)")
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-31, dy_mm=1)

# ------------------------------------------------------------------ D: systolic blood pressure
axD = mm_axes(fig, 31, 12, 26, 16)
sb = S["sbp_teixeira_stop"]
w = P["gc_sbp_warren"]
rowsD = [("UK Biobank, 2024", sb["beta"], sb["ci_lo"], sb["ci_hi"], C_BP, True),
         ("UK Biobank, 2017", w["beta"], w["ci_lo"], w["ci_hi"], C_BP, True)]
forest(axD, rowsD, (-0.4, 2.5), "Systolic BP per A allele\n(mmHg)")
panel_letter(fig, axD, "D", dx_mm=-28, dy_mm=5)

# ------------------------------------------------------------------ E: hypertension
axE = mm_axes(fig, 84, 12, 26, 16)
bk = P["ot_htn_backman"]
fg = P["finngen_htn_stop"]
rowsE = [("UK Biobank exomes", bk["or"], bk["or_lo"], bk["or_hi"], C_BP, True),
         ("FinnGen R12", fg["or"], fg["or_lo"], fg["or_hi"], C_BP, True)]
forest(axE, rowsE, (0.95, 1.32), "Hypertension odds ratio\nper A allele", zero=1.0)
panel_letter(fig, axE, "E", dx_mm=-26, dy_mm=5)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(f"{OUT}.png", SITE)
print("wrote", OUT, "and", SITE)
