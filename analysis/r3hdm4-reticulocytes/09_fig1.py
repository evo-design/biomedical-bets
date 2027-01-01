#!/usr/bin/env python3
"""Figure 1 for r3hdm4-reticulocytes: R3HDM4 truncating variants raise immature reticulocytes without the signs of
hemolysis that spherocytosis-gene carriers show. Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and
copies the PNG to the site."""
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Wedge

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, gene, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "r3hdm4-reticulocytes" / "fig1.png"

COL = {"R3HDM4": PAL["magenta"], "ANK1": PAL["blue"], "SPTB": PAL["violet"]}
B = pd.read_csv(RES / "burden_traits.tsv", sep="\t")
E = pd.read_csv(RES / "hemolysis_expectation.tsv", sep="\t")
V = pd.read_csv(RES / "variants.tsv", sep="\t")
P = pd.read_csv(RES / "variant_pools.tsv", sep="\t")
FG = pd.read_csv(RES / "finngen_variants.tsv", sep="\t")

AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
       "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V", "Ter": "*"}


def short_hgvsp(h, csq):
    if isinstance(h, str) and ":p." in h:
        s = h.split(":p.")[1]
        for k, v in AA3.items():
            s = s.replace(k, v)
        return "p." + s
    return "splice donor" if "donor" in csq else "splice acceptor"


fig = new_figure(height_mm=118)

# ------------------------------------------------------------------ A: schematic of the two routes
axA = mm_axes(fig, 4, 64, 84, 44)
axA.set_xlim(0, 100)
axA.set_ylim(0, 52)
axA.axis("off")
rng = np.random.default_rng(7)
DOTS = [rng.uniform(-0.62, 0.62, size=(40, 2)) for _ in range(3)]
DOTS = [d[(d ** 2).sum(axis=1) < 0.36] for d in DOTS]


def cell(ax, x, y, r, rna, lysed=False):
    """A red cell of radius r; rna = fraction of the RNA dots kept (1 = most immature)."""
    if lysed:
        for a0 in (20, 140, 260):
            ax.add_patch(Wedge((x, y), r, a0, a0 + 85, width=r * 0.35, facecolor=PAL["magenta_light"],
                               edgecolor=PAL["mid"], lw=0.5))
        return
    ax.add_patch(Circle((x, y), r, facecolor=PAL["magenta_light"], edgecolor=PAL["mauve"], lw=0.6))
    if rna > 0:
        d = DOTS[0][: int(round(rna * len(DOTS[0])))]
        ax.scatter(x + d[:, 0] * r * 1.35, y + d[:, 1] * r * 1.35, s=0.9, color=PAL["violet"], lw=0, zorder=3)


def arrow(ax, x0, x1, y):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>", mutation_scale=5, lw=0.6, color=PAL["ink2"]))


r = 4.2
# lane 1: faster turnover
y1 = 38
axA.text(0, y1 + 9.5, f"Hemolysis ({gene('ANK1')}, {gene('SPTB')})", ha="left", va="bottom", fontsize=6.5)
xs = [8, 24, 40, 56]
cell(axA, xs[0], y1, r, 1.0)
cell(axA, xs[1], y1, r, 0.35)
cell(axA, xs[2], y1, r, 0)
cell(axA, xs[3], y1, r, 0, lysed=True)
for a, b in zip(xs[:-1], xs[1:]):
    arrow(axA, a + r + 1.2, b - r - 1.2, y1)
axA.text(xs[3] + r + 3, y1, "bilirubin up,\nshorter red-cell life\n(lower HbA1c)", ha="left", va="center", fontsize=6)
axA.text((xs[0] + xs[1]) / 2, y1 - r - 2.5, "more reticulocytes made", ha="center", va="top", fontsize=6)
# lane 2: slower maturation
y2 = 11
axA.text(0, y2 + 9.5, f"Slower maturation (proposed for {gene('R3HDM4')})", ha="left", va="bottom", fontsize=6.5)
xs2 = [8, 24, 40, 56]
cell(axA, xs2[0], y2, r, 1.0)
cell(axA, xs2[1], y2, r, 0.9)
cell(axA, xs2[2], y2, r, 0.35)
cell(axA, xs2[3], y2, r, 0)
for a, b in zip(xs2[:-1], xs2[1:]):
    arrow(axA, a + r + 1.2, b - r - 1.2, y2)
axA.text(xs2[3] + r + 3, y2, "bilirubin and HbA1c\nunchanged", ha="left", va="center", fontsize=6)
axA.text((xs2[0] + xs2[1]) / 2, y2 - r - 2.5, "RNA kept longer", ha="center", va="top", fontsize=6)
axA.text(xs2[0], 0.5, "", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-2.5, dy_mm=2.0)

# ------------------------------------------------------------------ B: burden z by trait and gene
ROWS = [("retic_pct", "Reticulocyte %"), ("hlsr_pct", "High light scatter reticulocyte %"),
        ("irf", "Immature reticulocyte fraction"), ("mrv", "Mean reticulocyte volume"),
        ("bilirubin", "Total bilirubin"), ("hb", "Hemoglobin"), ("rbc", "Red cell count"),
        ("hba1c", "HbA1c"), ("mscv", "Mean sphered cell volume")]
axB = mm_axes(fig, 126, 66, 42, 44)
style_axes(axB)
ny = len(ROWS)
for i, (t, lab) in enumerate(ROWS):
    y = ny - 1 - i
    if i % 2 == 0:
        axB.axhspan(y - 0.5, y + 0.5, color=PAL["faint"], lw=0, zorder=0)
    for j, g in enumerate(["ANK1", "SPTB", "R3HDM4"]):
        z = B[(B.gene == g) & (B.trait == t)].z.iloc[0]
        axB.plot(z, y + (j - 1) * 0.24, "o", ms=3.0 if g == "R3HDM4" else 2.6, mfc=COL[g], mec="white", mew=0.3,
                 zorder=4 if g == "R3HDM4" else 3)
axB.axvline(0, color=INK, lw=0.5, zorder=1)
for v in (-1.96, 1.96):
    axB.axvline(v, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axB.set_yticks(range(ny))
axB.set_yticklabels([lab for _, lab in ROWS][::-1])
axB.set_ylim(-0.6, ny - 0.4)
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_xlim(-10, 9)
axB.set_xticks([-8, -4, 0, 4, 8])
axB.set_xlabel("Gene-burden z score")
handles = [Line2D([], [], marker="o", ls="", mfc=COL[g], mec="white", mew=0.3, ms=3.2, label=gene(g))
           for g in ["R3HDM4", "ANK1", "SPTB"]]
axB.legend(handles=handles, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=3, columnspacing=0.8,
           handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, axB, "B", dx_mm=-46, dy_mm=-2.0)

# ------------------------------------------------------------------ C: observed vs expected under hemolysis
axC = mm_axes(fig, 12, 12, 40, 40)
style_axes(axC)
CT = [("bilirubin", "Bilirubin"), ("hba1c", "HbA1c"), ("irf", "IRF"), ("mscv", "MSCV")]
for i, (t, lab) in enumerate(CT):
    e = E[E.trait == t]
    obs = e.observed_z.iloc[0]
    for j, c in enumerate(["ANK1", "SPTB"]):
        ez = e[e.control == c].expected_z.iloc[0]
        axC.plot(i - 0.17 + 0.1 * j, ez, "o", ms=3.0, mfc="white", mec=COL[c], mew=0.8, zorder=3)
    axC.errorbar(i + 0.17, obs, yerr=1.96, fmt="o", ms=3.4, mfc=COL["R3HDM4"], mec="white", mew=0.3,
                 ecolor=COL["R3HDM4"], elinewidth=0.8, capsize=0, zorder=4)
axC.axhline(0, color=INK, lw=0.5)
axC.set_xticks(range(len(CT)))
axC.set_xticklabels([lab for _, lab in CT])
axC.set_xlim(-0.6, len(CT) - 0.4)
axC.set_ylim(-10, 10)
axC.set_yticks([-8, -4, 0, 4, 8])
axC.set_ylabel(f"{gene('R3HDM4')} burden z score")
hC = [Line2D([], [], marker="o", ls="", mfc=COL["R3HDM4"], mec="white", ms=3.2, label="observed"),
      Line2D([], [], marker="o", ls="", mfc="white", mec=PAL["ink2"], mew=0.8, ms=3.0, label="expected if hemolytic")]
axC.legend(handles=hC, loc="upper left", bbox_to_anchor=(0.0, 1.12), ncol=2, columnspacing=0.6, handletextpad=0.2)
panel_letter(fig, axC, "C", dx_mm=-10, dy_mm=2.5)

# ------------------------------------------------------------------ D: per-variant IRF effects
axD = mm_axes(fig, 80, 12, 38, 40)
style_axes(axD)
v = V[(V.trait == "irf") & (V.AC_int >= 3)].sort_values(["protein_pos", "variant_id"])
p = P[P.trait == "irf"].set_index("subset")
rows = [(short_hgvsp(x.hgvsp, x.consequence), x.BETA, x.SE, x.AC_int, "var") for x in v.itertuples()]
pools = [(f"All {int(p.loc['all', 'n_variants'])} variants", "all"), ("Seen 2+ times", "ac2plus"), ("Seen once", "ac1"),
         ("Leave top out", "ac3plus_minus_top")]
for lab, k in pools:
    rows.append((lab, p.loc[k, "beta"], p.loc[k, "se"], None, "pool"))
n = len(rows)
gap = 0.8
ys = []
for i, row in enumerate(rows):
    y = n - 1 - i + (gap if row[4] == "var" else 0)
    ys.append(y)
    lab, b, se, ac, kind = row
    lo, hi = b - 1.96 * se, b + 1.96 * se
    if kind == "var":
        axD.plot([max(lo, -1.6), min(hi, 2.4)], [y, y], color=PAL["mid"], lw=0.7, zorder=2)
        axD.plot(b, y, "s", ms=1.6 + 0.9 * np.sqrt(ac), mfc=COL["R3HDM4"], mec="white", mew=0.3, alpha=0.9, zorder=3)
    else:
        axD.plot([lo, hi], [y, y], color=COL["R3HDM4"], lw=0.9, zorder=2)
        axD.plot(b, y, "D", ms=3.2, mfc=COL["R3HDM4"] if k != "ac1" else "white", mec=COL["R3HDM4"], mew=0.8,
                 zorder=3)
axD.axvline(0, color=INK, lw=0.5)
axD.set_yticks(ys)
axD.set_yticklabels([r[0] for r in rows])
axD.tick_params(axis="y", length=0, labelsize=5.5)
axD.spines["left"].set_visible(False)
axD.set_ylim(-0.7, n - 0.3 + gap)
axD.set_xlim(-1.6, 2.4)
axD.set_xticks([-1, 0, 1, 2])
axD.set_xlabel("IRF effect per allele (SD)")
panel_letter(fig, axD, "D", dx_mm=-22, dy_mm=2.5)

# ------------------------------------------------------------------ E: FinnGen replication
axE = mm_axes(fig, 144, 12, 24, 40)
style_axes(axE)
er = []
for x in FG.sort_values("pos", ascending=False).itertuples():
    aa = x.aa_canonical.split("@")
    er.append((f"p.{aa[0][0]}{aa[1]}{aa[0][-1]}", x.beta, x.sebeta, "var", PAL["dusty"]))
er.append(("FinnGen missense,\npooled", N["fg_ivw_beta"], N["fg_ivw_se"], "pool", PAL["dusty"]))
pr = P[(P.trait == "retic_pct") & (P.subset == "all")].iloc[0]
er.append(("UK Biobank\ntruncating, pooled", pr.beta, pr.se, "pool", COL["R3HDM4"]))
ysE = [5.0, 4.0, 2.8, 0.8]
for (lab, b, se, kind, col), y in zip(er, ysE):
    axE.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=PAL["mid"] if kind == "var" else col, lw=0.8)
    axE.plot(b, y, "s" if kind == "var" else "D", ms=3.0, mfc=col, mec="white", mew=0.3)
axE.axvline(0, color=INK, lw=0.5)
axE.set_yticks(ysE)
axE.set_yticklabels([r[0] for r in er])
axE.tick_params(axis="y", length=0, labelsize=5.5)
axE.spines["left"].set_visible(False)
axE.set_ylim(0.1, 5.7)
axE.set_xlim(-0.1, 0.7)
axE.set_xticks([0, 0.2, 0.4, 0.6])
axE.set_xticklabels(["0", "0.2", "0.4", "0.6"])
axE.set_xlabel("Reticulocyte % effect\nper allele (SD)")
panel_letter(fig, axE, "E", dx_mm=-22, dy_mm=2.5)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, "and", SITE)
