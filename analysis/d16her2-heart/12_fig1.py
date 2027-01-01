#!/usr/bin/env python3
"""Figure 1 for d16her2-heart. Reads results/ tables and numbers.json; writes figures/fig1.{pdf,png} and the site PNG."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "d16her2-heart" / "fig1.png"
C_N, C_C, C_T, C_G = PAL["magenta"], PAL["violet_mid"], PAL["blue"], PAL["mid"]   # normal heart, cells, tumour, other

grp = pd.read_csv(RES / "group_shares.tsv", sep="\t").set_index("group")
fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: schematic of the exon 16 skip
axA = mm_axes(fig, 2, 62, 44, 40)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
y = 3.2
boxes = [(0.6, 2.0, "15"), (4.3, 1.4, "16"), (7.4, 2.0, "17")]
for x0, w, lab in boxes:
    axA.add_patch(Rectangle((x0, y - 0.6), w, 1.2, facecolor=PAL["light"] if lab != "16" else PAL["magenta_light"],
                            edgecolor=INK, lw=0.5))
    axA.text(x0 + w / 2, y, lab, ha="center", va="center", fontsize=6)
axA.plot([0, 0.6], [y, y], color=INK, lw=0.5)
axA.plot([9.4, 10], [y, y], color=INK, lw=0.5)
t = np.linspace(0, np.pi, 60)


def arc(x1, x2, h, color, lw, up=True):
    xs = x1 + (x2 - x1) * (1 - np.cos(t)) / 2
    ys = y + (0.6 + h * np.sin(t)) * (1 if up else -1)
    axA.plot(xs, ys, color=color, lw=lw, solid_capstyle="round")


arc(2.6, 4.3, 1.3, PAL["ink2"], 0.8)
arc(5.7, 7.4, 1.3, PAL["ink2"], 0.8)
arc(2.6, 7.4, 2.0, C_N, 1.1, up=False)
axA.text(5.0, y + 2.5, "exon 16 included (HER2)", ha="center", va="bottom", fontsize=6)
axA.text(5.0, y - 3.0, "exon 16 skipped (d16HER2)", ha="center", va="top", fontsize=6)
axA.text(5.0, 8.6, "d16HER2 lacks 16 residues\nnext to the membrane", ha="center", va="center", fontsize=6)
axA.text(0.0, y + 1.0, gene("ERBB2"), ha="left", va="bottom", fontsize=6)

# ------------------------------------------------------------------ B: share by group
axB = mm_axes(fig, 80, 60, 32, 44)
rowsB = [("GTEx atrial appendage", "Heart - Atrial Appendage", C_N),
         ("GTEx left ventricle", "Heart - Left Ventricle", C_N),
         ("GTEx aorta", "Artery - Aorta", C_N),
         ("Living atrial appendage", "Living atrial appendage", C_N),
         ("Non-failing left ventricle", "Non-failing left ventricle", C_N),
         ("Diseased left ventricle", "Diseased left ventricle", C_N),
         ("Cardiac fibroblasts", "Cardiac fibroblasts", C_C),
         ("iPSC cardiomyocytes", "iPSC cardiomyocytes", C_C),
         ("Vascular smooth muscle", "Vascular smooth muscle cells", C_C),
         ("GTEx breast", "Breast - Mammary Tissue", C_G),
         ("HER2-zero tumors", "TCGA-BRCA tumour, HER2-zero", C_T),
         ("HER2-low tumors", "TCGA-BRCA tumour, HER2-low", C_T),
         ("HER2-positive tumors", "TCGA-BRCA tumour, HER2-positive", C_T)]
hp = grp.loc["TCGA-BRCA tumour, HER2-positive"]
axB.axvspan(100 * hp.ci_lo, 100 * hp.ci_hi, color=PAL["blue_light"], alpha=0.5, lw=0, zorder=0)
for i, (lab, key, col) in enumerate(rowsB):
    r = grp.loc[key]
    yy = len(rowsB) - 1 - i
    axB.plot([100 * r.ci_lo, 100 * r.ci_hi], [yy, yy], color=col, lw=0.8, zorder=2)
    axB.scatter([100 * r.median_share], [yy], s=14, color=col, edgecolor="none", zorder=3)
axB.set_yticks(range(len(rowsB)))
axB.set_yticklabels([r[0] for r in rowsB][::-1])
axB.set_ylim(-0.6, len(rowsB) - 0.4)
axB.set_xlim(0, 7)
axB.set_xlabel("d16HER2 share of " + gene("ERBB2") + " RNA (%)")
style_axes(axB)

# ------------------------------------------------------------------ C: robustness of the heart share
axC = mm_axes(fig, 145, 62, 24, 34)
s = N["shares"]
q = s["gtex_quality"]["Heart - Atrial Appendage"]
o = s["ordering_by_reference"]
p6 = N["gtex_portal"]["heart_aa"]
rowsC = [("Default", o["share_20"]["heart_aa"], o["share_20"]["her2pos"]),
         ("≥ 50 reads", o["share_50"]["heart_aa"], o["share_50"]["her2pos"]),
         ("Exon 15–16 reference", o["share_inc1_20"]["heart_aa"], o["share_inc1_20"]["her2pos"]),
         ("Exon 16–17 reference", o["share_inc2_20"]["heart_aa"], o["share_inc2_20"]["her2pos"]),
         ("Flanking reference", o["share_flank_20"]["heart_aa"], o["share_flank_20"]["her2pos"]),
         ("GTEx alignment", p6["median_portal"], None),
         ("Short ischemic time", q["median_lowest_isch_quartile"], None),
         ("Ventilator donors", q["median_hardy0"], None)]
for i, (lab, h, tv) in enumerate(rowsC):
    yy = len(rowsC) - 1 - i
    tv = o["share_20"]["her2pos"] if tv is None else tv
    axC.plot([100 * tv, 100 * h], [yy, yy], color=PAL["light"], lw=1.0, zorder=1)
    axC.scatter([100 * tv], [yy], s=12, color=C_T, edgecolor="none", zorder=3)
    axC.scatter([100 * h], [yy], s=12, color=C_N, edgecolor="none", zorder=3)
axC.set_yticks(range(len(rowsC)))
axC.set_yticklabels([r[0] for r in rowsC][::-1])
axC.set_ylim(-0.6, len(rowsC) - 0.4)
axC.set_xlim(2, 7)
axC.set_xlabel("Share (%)")
axC.legend(handles=[Line2D([], [], marker="o", ls="", color=C_N, ms=3, label="atrial appendage"),
                    Line2D([], [], marker="o", ls="", color=C_T, ms=3, label="HER2-positive")],
           loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1, fontsize=6)
style_axes(axC)

# ------------------------------------------------------------------ D: absolute d16HER2 per sample
axD = mm_axes(fig, 13, 13, 52, 36)
A = pd.read_csv(RES / "abundance_samples.tsv.gz", sep="\t", low_memory=False)
A = A[A.share.notna()]
tum = (A.source == "TCGA") & (A.tissue == "tumour")
rowsD = [("GTEx\nAA", A.group == "Heart - Atrial Appendage", C_N),
         ("GTEx\nLV", A.group == "Heart - Left Ventricle", C_N),
         ("GTEx\naorta", A.group == "Artery - Aorta", C_N),
         ("HER2\nzero", tum & (A.her2 == "HER2-zero"), C_T),
         ("HER2\nlow", tum & (A.her2 == "HER2-low"), C_T),
         ("HER2\npos.", tum & (A.her2 == "HER2-positive"), C_T),
         ("Other\namp.", tum & (A.gistic_erbb2 == 2) & (A.project != "TCGA-BRCA"), C_T)]
rng = np.random.default_rng(0)
vmaxD = -np.inf  # highest plotted value, so the y range covers every sample
for i, (lab, m, col) in enumerate(rowsD):
    v = np.log10(A.loc[m, "d16_tpm"].clip(lower=0.01))
    vmaxD = max(vmaxD, float(v.max()))
    axD.scatter(i + rng.uniform(-0.28, 0.28, len(v)), v, s=1.2, color=col, alpha=0.45, edgecolor="none", zorder=2)
    qq = np.percentile(v, [25, 50, 75])
    axD.add_patch(Rectangle((i - 0.3, qq[0]), 0.6, qq[2] - qq[0], facecolor="none", edgecolor=INK, lw=0.5, zorder=3))
    axD.plot([i - 0.3, i + 0.3], [qq[1], qq[1]], color=INK, lw=0.9, zorder=4)
hm = np.log10(A.loc[A.group == "Heart - Atrial Appendage", "d16_tpm"].median())
axD.axhline(hm, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
axD.set_xticks(range(len(rowsD)))
axD.set_xticklabels([r[0] for r in rowsD], fontsize=6)
axD.set_yticks([-2, -1, 0, 1, 2, 3])
axD.set_yticklabels(["≤0.01", "0.1", "1", "10", "100", "1,000"])
axD.set_ylim(-2.1, max(3.1, vmaxD + 0.1))
axD.set_ylabel("d16HER2 RNA (TPM)")
style_axes(axD)

# ------------------------------------------------------------------ E: tumor-to-heart margin, total HER2 vs d16HER2
axE = mm_axes(fig, 92, 13, 28, 36)
R = pd.read_csv(RES / "abundance_ratios.tsv", sep="\t")
norms = [("erbb2_tpm", "TPM"), ("erbb2_hk", "Housekeeping\nscaled"), ("erbb2_jpm", "Junction\nreads")]
for i, (nm, lab) in enumerate(norms):
    r = R[(R.tumour == "BRCA HER2-positive") & (R.heart == "Heart AA") & (R.normalisation == nm)].iloc[0]
    yy = len(norms) - 1 - i
    for dy, c, a, lo, hi, mk in [(0.14, PAL["ink2"], r.ratio_total, r.ratio_total_lo, r.ratio_total_hi, "s"),
                                 (-0.14, C_N, r.ratio_d16, r.ratio_d16_lo, r.ratio_d16_hi, "o")]:
        axE.plot([lo, hi], [yy + dy, yy + dy], color=c, lw=0.8)
        axE.scatter([a], [yy + dy], s=14, color=c, marker=mk, edgecolor="none", zorder=3)
axE.set_xscale("log")
axE.set_xlim(1, 40)
axE.set_xticks([1, 3, 10, 30])
axE.set_xticklabels(["1", "3", "10", "30"])
axE.set_yticks(range(len(norms)))
axE.set_yticklabels([n[1] for n in norms][::-1])
axE.set_ylim(-0.6, len(norms) - 0.4)
axE.set_xlabel("HER2-positive tumor / atrial appendage (fold)")
axE.legend(handles=[Line2D([], [], marker="s", ls="", color=PAL["ink2"], ms=3, label="total HER2"),
                    Line2D([], [], marker="o", ls="", color=C_N, ms=3, label="d16HER2")],
           loc="upper left", bbox_to_anchor=(-0.02, 1.08), fontsize=6)
style_axes(axE)

# ------------------------------------------------------------------ F: genome-wide skip base rate in heart
axF = mm_axes(fig, 139, 13, 30, 36)
X = pd.read_csv(RES / "exon_skip_genome.tsv.gz", sep="\t", low_memory=False)
X = X[X.aa_inc >= 200]
e16 = N["baserate_genome"]["aa"]["erbb2_exon16_share"]
for sub, col, lab in [(X, PAL["mid"], "all exons"),
                      (X[X.skip_annotated], PAL["violet_mid"], "annotated skip")]:
    v = np.sort(np.clip(sub.aa_share.to_numpy(), 1e-4, 1))
    axF.plot(v, np.arange(1, len(v) + 1) / len(v), color=col, lw=1.0, label=lab)
axF.axvline(e16, color=C_N, lw=0.8)
axF.text(e16 * 1.15, 0.08, gene("ERBB2") + "\nexon 16", fontsize=6, ha="left", va="bottom")
axF.set_xscale("log")
axF.set_xlim(1e-4, 1)
axF.set_xticks([1e-4, 1e-3, 1e-2, 1e-1, 1])
axF.set_xticklabels(["≤0.01", "0.1", "1", "10", "100"])
axF.set_ylim(0, 1.02)
axF.set_xlabel("Exon skip share in heart (%)")
axF.set_ylabel("Cumulative fraction of exons")
axF.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=6)
style_axes(axF)

for ax, L, dx, dy in [(axA, "A", 0, 1.5), (axB, "B", -36, 1.5), (axC, "C", -29, 7.5), (axD, "D", -12, 1.5),
                      (axE, "E", -20, 1.5), (axF, "F", -12, 1.5)]:
    panel_letter(fig, ax, L, dx_mm=dx, dy_mm=dy)
audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, SITE)
