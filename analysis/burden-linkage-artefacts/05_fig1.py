#!/usr/bin/env python3
"""Figure 1: each burden signal rests on one rare variant that a stronger linked variant accounts for.
(A) schematic; (B-D) single-variant association around the PLEKHH2, C2 and VARS1 variants, colored by r2 with the
loss-of-function variant; (E) |z| of each loss-of-function variant before and after conditioning on its linked
variant, with DHPS and ABCG8 p.Trp361Ter for comparison; (F) the reverse, |z| of the linked variant before and after
conditioning on the loss-of-function variant.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SITE, REPO  # noqa: F401
import sys
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
MINUS = "\u2212"
R2_BINS = [(0.5, 1.01, PAL["blue_dark"], "0.5 to 1"), (0.1, 0.5, PAL["blue"], "0.1 to 0.5"),
           (0.01, 0.1, PAL["blue_light"], "0.01 to 0.1"), (-1, 0.01, PAL["light"], "below 0.01")]
LOF_C = PAL["magenta"]
GN = pd.read_csv(RES / "genes.tsv", sep="\t", dtype={"chrom": str})

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 58, 52, 40)
axA.set_xlim(0, 100)
axA.set_ylim(0, 80)
axA.axis("off")
# chromosome with two genes
axA.plot([4, 96], [70, 70], color=INK, lw=0.8)
axA.add_patch(mpatches.Rectangle((14, 66.5), 22, 7, facecolor=PAL["magenta_light"], edgecolor=INK, lw=0.5))
axA.add_patch(mpatches.Rectangle((62, 66.5), 22, 7, facecolor=PAL["blue_light"], edgecolor=INK, lw=0.5))
axA.text(25, 77, "Gene in the\nburden test", ha="center", va="bottom", fontsize=6)
axA.text(73, 77, "Neighboring\nrisk locus", ha="center", va="bottom", fontsize=6)
# haplotypes
hy = [52, 44, 36, 28]
for i, y in enumerate(hy):
    axA.plot([4, 96], [y, y], color=PAL["mid"], lw=0.8)
for y in hy[:2]:     # rare haplotype: loss-of-function allele and the linked allele travel together
    axA.scatter([25], [y], s=22, marker="X", color=LOF_C, lw=0, zorder=3)
    axA.scatter([73], [y], s=22, marker="o", color=PAL["blue_dark"], lw=0, zorder=3)
axA.scatter([73], [hy[2]], s=22, marker="o", color=PAL["blue_dark"], lw=0, zorder=3)
axA.text(2, 58, "Haplotypes", fontsize=6, va="center", ha="left")
axA.scatter([6], [14], s=22, marker="X", color=LOF_C, lw=0)
axA.text(10, 14, "Rare loss-of-function allele", fontsize=6, va="center")
axA.scatter([6], [5], s=22, marker="o", color=PAL["blue_dark"], lw=0)
axA.text(10, 5, "Linked allele with the effect", fontsize=6, va="center")
panel_letter(fig, axA, "A", dx_mm=2, dy_mm=-1)


# ------------------------------------------------------------------ B-D: regional association
def regional(ax, g, xlo, xhi, ymax, label_genes, partner_v, ylab=True):
    R = pd.read_csv(RES / f"regional_{g}.tsv", sep="\t")
    R = R[(R.pos >= xlo) & (R.pos <= xhi)].copy()
    R["absz"] = R.z.abs()
    R = R.sort_values("r2")
    for lo, hi, col, _ in R2_BINS[::-1]:
        d = R[(R.r2 >= lo) & (R.r2 < hi) & (R.r2 < 0.999)]
        ax.scatter(d.pos / 1e6, d.absz, s=3 if lo < 0 else 5, color=col, lw=0, zorder=2 if lo < 0 else 3,
                   rasterized=True)
    p = R[R.v == partner_v].iloc[0]
    ax.scatter([p.pos / 1e6], [p.absz], s=26, marker="^", facecolor="none", edgecolor=INK, lw=0.7, zorder=5)
    lof = R[R.r2 >= 0.999]
    lof = lof[lof.v == N_VARIANT[g]].iloc[0]
    ax.scatter([lof.pos / 1e6], [lof.absz], s=30, marker="X", color=LOF_C, edgecolor="white", lw=0.3, zorder=6)
    ax.set_xlim(xlo / 1e6, xhi / 1e6)
    ax.set_ylim(-0.17 * ymax, ymax)
    ax.spines["left"].set_bounds(0, ymax)
    ax.set_yticks([t for t in ax.get_yticks() if 0 <= t <= ymax])
    # gene track below zero
    gy = -0.09 * ymax
    chrom = R.v.iloc[0].split(":")[0]
    for r in GN[GN.chrom == chrom].itertuples():
        if r.end < xlo or r.start > xhi:
            continue
        ax.plot([max(r.start, xlo) / 1e6, min(r.end, xhi) / 1e6], [gy, gy], color=INK, lw=1.6,
                solid_capstyle="butt", zorder=2)
    for name, xpos, ha in label_genes:
        ax.text(xpos, gy - 0.025 * ymax, name, fontsize=5.5, ha=ha, va="top", style="italic")
    ax.set_xlabel(f"Chromosome {chrom} position (Mb)")
    if ylab:
        ax.set_ylabel("Association |z|")
    style_axes(ax)


N_VARIANT = {"PLEKHH2": "2:43679639:G:A", "C2": "6:31934288:ATGGTGGACAGGGTCAGGAATCAGGAGTC:A",
             "VARS1": "6:31779781:G:A"}
axB = mm_axes(fig, 69, 65, 44, 31)
regional(axB, "PLEKHH2", 43_400_000, 44_000_000, 60,
         [("PLEKHH2", 43.70, "center"), ("ABCG5/8", 43.805, "left"), ("THADA", 43.42, "left")],
         N["PLEKHH2_best_variant"])
axB.set_yticks([0, 20, 40, 60])
panel_letter(fig, axB, "B", dx_mm=-10, dy_mm=1)
axC = mm_axes(fig, 126, 65, 44, 31)
regional(axC, "C2", 31_700_000, 32_750_000, 65,
         [("C2", 31.92, "center"), ("HLA-DRB1, DQA1, DQB1", 32.75, "right")], N["C2_best_variant"])
axC.set_yticks([0, 20, 40, 60])
panel_letter(fig, axC, "C", dx_mm=-10, dy_mm=1)
axD = mm_axes(fig, 12, 13, 44, 31)
regional(axD, "VARS1", 31_700_000, 32_750_000, 18,
         [("VARS1", 31.79, "center"), ("HLA-DRB1, DQA1, DQB1", 32.75, "right")], N["VARS1_strongest_variant"])
axD.set_yticks([0, 5, 10, 15])
panel_letter(fig, axD, "D", dx_mm=-10, dy_mm=1)
# r2 legend inside B (top left, above the low-r2 cloud)
for i, (lo, hi, col, lab) in enumerate(R2_BINS):
    axB.scatter([43.418], [53 - i * 4.6], s=6, color=col, lw=0)
    axB.text(43.428, 53 - i * 4.6, lab, fontsize=5.5, va="center")
axB.text(43.41, 58.5, "r\u00b2 with the rare variant", fontsize=5.5, va="center")

# ------------------------------------------------------------------ E, F: two-way conditioning
rows = [  # (gene, conditioning partner (results/conditional.tsv column prefix), z_L, z_L|X, z_X, z_X|L, group)
    ("PLEKHH2", "best", N["PLEKHH2_z_L"], N["PLEKHH2_best_zcond"], N["PLEKHH2_best_z"],
     N["PLEKHH2_best_zcond_rev"], "bet"),
    ("C2", "best", N["C2_z_L"], N["C2_best_zcond"], N["C2_best_z"], N["C2_best_zcond_rev"], "bet"),
    ("C2", "dr15", N["C2_z_L"], N["C2_named_6_32445274_A_G_zcond"], N["C2_named_6_32445274_A_G_z"],
     N["C2_named_6_32445274_A_G_zcond_rev"], "bet"),
    ("VARS1", "strongest", N["VARS1_z_L"], N["VARS1_strongest_zcond"], N["VARS1_strongest_z"],
     N["VARS1_strongest_zcond_rev"], "bet"),
    ("DHPS", "best", N["DHPS_z_L"], N["DHPS_best_zcond"], N["DHPS_best_z"],
     N["DHPS_best_zcond_rev"], "other"),
    ("ABCG8_W361X", "best", N["ABCG8_W361X_z_L"], N["ABCG8_W361X_best_zcond"], N["ABCG8_W361X_best_z"],
     N["ABCG8_W361X_best_zcond_rev"], "other"),
]
ys = [0, 1, 2, 3, 4.4, 5.4]


def it(name):
    """Italic gene symbol, hyphen kept upright (HLA-DQA1)."""
    return "-".join(gene(p) for p in name.split("-"))


# Row labels from the computed partners: the partner's rsID and its first nearest gene (FinnGen annotation; long
# non-coding RNA genes are left out). The DR15 row is the named tag 6:32445274:A:G (02_locus.py), whose rsID comes
# from the C2 regional table.
COND = pd.read_csv(RES / "conditional.tsv", sep="\t").set_index("gene")
REG_C2 = pd.read_csv(RES / "regional_C2.tsv", sep="\t").set_index("v")


def label(g, tag):
    lof = f"{it('ABCG8')} p.W361*" if g == "ABCG8_W361X" else it(g)
    if tag == "dr15":
        return f"{lof} | DR15 tag {REG_C2.loc['6:32445274:A:G', 'rsids']}"
    rsid = N[f"{g}_{tag}_rsid"]
    near = str(COND.loc[g, f"{tag}_gene"]).split(",")[0]
    return f"{lof} | {rsid}" if near.startswith("LINC") else f"{lof} | {it(near)} {rsid}"


LABELS = [label(r[0], r[1]) for r in rows]


def dumbbell(ax, before, after, labels):
    for y, b, a, r in zip(ys, before, after, rows):
        col = LOF_C if r[6] == "bet" else PAL["ink2"]
        b, a = max(abs(b), 0.025), max(abs(a), 0.025)
        ax.annotate("", xy=(a, y), xytext=(b, y),
                    arrowprops=dict(arrowstyle="-|>", lw=0.6, color=col, shrinkA=2.5, shrinkB=2.2,
                                    mutation_scale=5))
        ax.scatter([b], [y], s=13, color=col, lw=0, zorder=3)
        ax.scatter([a], [y], s=13, facecolor="white", edgecolor=col, lw=0.7, zorder=3)
    ax.axvline(1.96, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(0.02, 60)
    ax.set_xticks([0.1, 1, 10])
    ax.set_xticklabels(["0.1", "1", "10"])
    ax.set_ylim(max(ys) + 0.6, -0.8)
    ax.set_yticks(ys)
    ax.tick_params(axis="y", length=0)
    if labels:
        ax.set_yticklabels(LABELS, fontsize=5.5)
    else:
        ax.set_yticklabels([])
    style_axes(ax)
    ax.spines["left"].set_visible(False)


axE = mm_axes(fig, 92, 13, 34, 33)
dumbbell(axE, [r[2] for r in rows], [r[3] for r in rows], True)
# where the panel r2 exceeds the most the FinnGen allele frequencies allow and capping it moves the conditional |z| by
# more than 0.1 (the VARS1 row), an open diamond marks the conditional |z| with r2 capped at that maximum
for y, r in zip(ys, rows):
    if r[1] in ("best", "strongest") and N[f"{r[0]}_{r[1]}_r2_above_max"]:
        zc = abs(N[f"{r[0]}_{r[1]}_zcond_capped"])
        if abs(zc - max(abs(r[3]), 0.025)) > 0.1:
            axE.scatter([zc], [y], s=12, marker="D", facecolor="white",
                        edgecolor=LOF_C if r[6] == "bet" else PAL["ink2"], lw=0.7, zorder=4)
axE.set_xlabel("|z| of the rare variant")
panel_letter(fig, axE, "E", dx_mm=-31, dy_mm=1)
axF = mm_axes(fig, 135, 13, 34, 33)
dumbbell(axF, [r[4] for r in rows], [r[5] for r in rows], False)
axF.set_xlabel("|z| of the linked variant")
panel_letter(fig, axF, "F", dx_mm=-4, dy_mm=1)
# legend for E
axE.scatter([0.035], [-0.55], s=13, color=PAL["ink2"], lw=0)
axE.text(0.05, -0.55, "alone", fontsize=5.5, va="center")
axE.scatter([0.3], [-0.55], s=13, facecolor="white", edgecolor=PAL["ink2"], lw=0.7)
axE.text(0.43, -0.55, "given the other", fontsize=5.5, va="center")

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1", "and", SITE / "fig1.png")
