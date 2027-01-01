"""Figure 1: a JAML splice-acceptor allele lowers neutrophil counts while the missense Arg119His raises them.
Reads only results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from common import FIG, RES, SITE  # noqa: E402
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
ex = pd.read_csv(RES / "jaml_exons.tsv", sep="\t")
bur = pd.read_csv(RES / "ukb_burden.tsv", sep="\t", dtype={"phenocode": str})
iv = pd.read_csv(RES / "ukb_ivw.tsv", sep="\t")
nm = pd.read_csv(RES / "ukb_named_variants.tsv", sep="\t").set_index("variant_id")
mvp = pd.read_csv(RES / "mvp.tsv", sep="\t")
ann = pd.read_csv(RES / "allele_annotation.tsv", sep="\t").set_index("rsid")

C_SPL, C_MIS, C_FS = PAL["blue"], PAL["magenta"], PAL["sage"]
fig = new_figure(height_mm=100)

# ---------------------------------------------------------------- A: gene model (5' to 3', introns compressed)
axA = mm_axes(fig, 6, 60, 120, 34)
axA.set_axis_off()
scale, gap = 0.08, 9.0          # mm-free data units: exon length x scale; fixed intron width
ex = ex.sort_values("exon").reset_index(drop=True)
x0, xs = 0.0, {}
for _, e in ex.iterrows():
    w = e.length * scale
    xs[int(e.exon)] = (x0, x0 + w)
    x0 += w + gap
total = x0 - gap
axA.set_xlim(-2, total + 2)
axA.set_ylim(-3.2, 4.2)
axA.plot([0, total], [0, 0], color=PAL["ink2"], lw=0.6, zorder=1)


def gx(exon, offset_nt):
    """x position of a base offset_nt into an exon (5' end = 0)."""
    a, _ = xs[exon]
    return a + offset_nt * scale


for _, e in ex.iterrows():
    a, b = xs[int(e.exon)]
    utr5 = e.length - e.coding_nt if e.exon <= 2 else 0
    cod = e.coding_nt
    fc = PAL["blue_light"] if e.exon == 9 else PAL["mid2"]
    if e.exon == 1:                       # non-coding first exon
        axA.add_patch(Rectangle((a, -0.35), b - a, 0.7, fc=PAL["light"], ec=PAL["ink2"], lw=0.4, zorder=2))
        continue
    if e.exon == len(ex):                 # coding start of the last exon, then 3' UTR
        axA.add_patch(Rectangle((a, -0.7), cod * scale, 1.4, fc=fc, ec=PAL["ink2"], lw=0.4, zorder=2))
        axA.add_patch(Rectangle((a + cod * scale, -0.35), b - a - cod * scale, 0.7, fc=PAL["light"], ec=PAL["ink2"],
                                lw=0.4, zorder=2))
        continue
    if utr5:
        axA.add_patch(Rectangle((a, -0.35), utr5 * scale, 0.7, fc=PAL["light"], ec=PAL["ink2"], lw=0.4, zorder=2))
    axA.add_patch(Rectangle((a + utr5 * scale, -0.7), cod * scale, 1.4, fc=fc, ec=PAL["ink2"], lw=0.4, zorder=2))
for _, e in ex.iterrows():
    a, b = xs[int(e.exon)]
    axA.text((a + b) / 2, -1.25, str(int(e.exon)), ha="center", va="top", fontsize=6)
axA.text(-1.5, -1.25, "Exon", ha="right", va="top", fontsize=6)

# variant positions: Arg119His (codon 119), splice acceptor (5' edge of exon 9), frameshift (codon 380, last exon)
e4 = ex[ex.exon == 4].iloc[0]
x_r119 = gx(4, (3 * 119 - 1) - e4.cds_first + 1)
x_spl = xs[9][0] - 0.4
e10 = ex[ex.exon == len(ex)].iloc[0]
x_fs = gx(len(ex), 1137 - e10.cds_first + 1)
for x, c, lab, ha, y in ((x_r119, C_MIS, "Arg119His\nraises counts", "center", 2.9),
                         (x_spl, C_SPL, "c.1006-1G>C, splice acceptor\nlowers counts", "right", 2.9),
                         (x_fs, C_FS, "c.1137del\n(FinnGen)", "left", 2.9)):
    axA.plot([x, x], [0.75, y - 0.9], color=PAL["ink2"], lw=0.5, zorder=3)
    axA.scatter([x], [y - 0.9], s=22, color=c, edgecolor=PAL["ink2"], lw=0.4, zorder=4)
    dx = {"center": 0, "right": 1.0, "left": -1.0}[ha]
    axA.text(x + dx, y - 0.35, lab, ha=ha, va="bottom", fontsize=6, linespacing=1.1)
a9, b9 = xs[9]
axA.annotate("", xy=(a9, -2.15), xytext=(b9, -2.15), arrowprops=dict(arrowstyle="<->", lw=0.5, color=PAL["ink2"],
                                                                     shrinkA=0, shrinkB=0))
axA.text((a9 + b9) / 2, -2.4, f"{N['transcript']['exon9_length']} nt, in frame", ha="center", va="top", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=0)

# ---------------------------------------------------------------- E (top right): burden z across traits
order = [("pLoF", "30140", "Neutrophils"), ("pLoF", "30000", "White cells"), ("pLoF", "30120", "Lymphocytes"),
         ("pLoF", "30130", "Monocytes"), ("pLoF", "30150", "Eosinophils"), ("pLoF", "30200", "Neutrophil %"),
         ("pLoF", "30180", "Lymphocyte %"), ("pLoF", "30080", "Platelets"), ("pLoF", "30020", "Hemoglobin"),
         ("pLoF", "30710", "C-reactive protein"), ("missense|LC", "30140", "Neutrophils, missense")]
axE = mm_axes(fig, 145, 56, 24, 38)
style_axes(axE)
y = np.arange(len(order))[::-1]
zs, cols = [], []
for mask, code, lab in order:
    x = bur[(bur["mask"] == mask) & (bur.phenocode == code)].iloc[0]
    zs.append(x.z_burden)
    cols.append(C_MIS if mask != "pLoF" else (C_SPL if code in ("30140", "30000") else PAL["mid2"]))
axE.barh(y, zs, color=cols, height=0.7, edgecolor="none")
axE.axvline(0, color=PAL["ink2"], lw=0.5)
for xv in (-1.96, 1.96):
    axE.axvline(xv, color=PAL["mid"], lw=0.4, ls=(0, (2, 2)))
axE.set_yticks(y)
axE.set_yticklabels([lab for _, _, lab in order])
axE.set_ylim(-0.6, len(order) - 0.4)
axE.set_xlim(-8, 10)
axE.set_xticks([-5, 0, 5, 10])
axE.set_xlabel("Burden z, UK Biobank")
axE.tick_params(axis="y", length=0)
panel_letter(fig, axE, "B", dx_mm=-28)

# ---------------------------------------------------------------- C: the burden is one allele
axB = mm_axes(fig, 33, 10, 30, 32)
style_axes(axB)
rows = [("all", "All 20 pLoF"), ("splice_only", "Splice acceptor"), ("without_splice", "Other 19 pLoF")]
for i, (s, lab) in enumerate(rows):
    x = iv[(iv.trait == "neut") & (iv.subset == s)].iloc[0]
    c = PAL["mid"] if s == "without_splice" else C_SPL
    axB.errorbar(x.beta, len(rows) - 1 - i, xerr=1.96 * x.se, fmt="o", ms=3.4, color=PAL["ink2"], mfc=c, mew=0.4,
                 elinewidth=0.6, capsize=0)
axB.axvline(0, color=PAL["ink2"], lw=0.5)
axB.set_yticks(range(len(rows)))
axB.set_yticklabels([lab for _, lab in rows][::-1])
axB.set_ylim(-0.6, len(rows) - 0.4)
axB.set_xlim(-0.35, 0.35)
axB.set_xticks([-0.3, 0, 0.3])
axB.set_xlabel("Neutrophils, SD per allele")
axB.tick_params(axis="y", length=0)
panel_letter(fig, axB, "C", dx_mm=-27)

# ---------------------------------------------------------------- D: opposite alleles in two cohorts
axC = mm_axes(fig, 85, 10, 34, 32)
style_axes(axC)
pts = [("rs141143931", "11-118196822-C-G", -0.2), ("rs143034248", "11-118210555-C-T", 0.8)]
for rs, gbid, xc in pts:
    c = C_SPL if rs == "rs141143931" else C_MIS
    u = nm.loc[gbid]
    m = mvp[(mvp.rsid == rs) & (mvp.statistic == "minimum")].iloc[0]
    for dx, b, se, mk in ((0, u.beta_neut, u.se_neut, "o"), (0.4, m.beta, m.se, "s")):
        axC.errorbar(xc + dx, b, yerr=1.96 * se, fmt=mk, ms=3.4, color=PAL["ink2"], mfc=c, mew=0.4, elinewidth=0.6,
                     capsize=0)
axC.axhline(0, color=PAL["ink2"], lw=0.5)
axC.set_xticks([0, 1])
axC.set_xticklabels(["Splice acceptor", "Arg119His"])
axC.set_xlim(-0.6, 1.6)
axC.set_ylim(-0.3, 0.3)
axC.set_yticks([-0.2, 0, 0.2])
axC.set_ylabel("Neutrophils, SD per allele")
axC.tick_params(axis="x", length=0)
axC.errorbar([], [], fmt="o", ms=3, color=PAL["ink2"], mfc="white", mew=0.4, label="UK Biobank")
axC.errorbar([], [], fmt="s", ms=3, color=PAL["ink2"], mfc="white", mew=0.4, label="MVP")
axC.legend(loc="upper left", fontsize=6, handletextpad=0.2)
panel_letter(fig, axC, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: frequencies in Finns and other Europeans
axD = mm_axes(fig, 139, 10, 30, 32)
style_axes(axD)
al = [("rs141143931", "Splice\nacceptor", C_SPL), ("rs143034248", "Arg119His", C_MIS), ("rs776782688", "c.1137del", C_FS)]
for i, (rs, lab, c) in enumerate(al):
    f, n = ann.loc[rs, "gnomade_fin"], ann.loc[rs, "gnomade_nfe"]
    axD.plot([i, i], [n, f], color=PAL["mid"], lw=0.8, zorder=1)
    axD.scatter([i], [n], s=16, marker="o", color="white", edgecolor=PAL["ink2"], lw=0.5, zorder=2)
    axD.scatter([i], [f], s=16, marker="o", color=c, edgecolor=PAL["ink2"], lw=0.4, zorder=3)
axD.set_yscale("log")
axD.set_ylim(1e-5, 6e-2)
axD.set_xticks(range(len(al)))
axD.set_xticklabels([lab for _, lab, _ in al], fontsize=6)
axD.set_xlim(-0.5, len(al) - 0.5)
axD.set_ylabel("Allele frequency, gnomAD")
axD.tick_params(axis="x", length=0)
axD.scatter([], [], s=12, color=PAL["mid"], edgecolor=PAL["ink2"], lw=0.4, label="Finnish")
axD.scatter([], [], s=12, color="white", edgecolor=PAL["ink2"], lw=0.5, label="Other European")
axD.legend(loc="upper left", fontsize=6, handletextpad=0.1, bbox_to_anchor=(-0.02, 1.06))
panel_letter(fig, axD, "E", dx_mm=-14)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy2(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
