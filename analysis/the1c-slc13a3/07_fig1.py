#!/usr/bin/env python3
"""Figure 1 for the1c-slc13a3. Reads results/ tables and numbers.json; writes figures/fig1.{pdf,png} and the site PNG.

A  Schematic, drawn 5' to 3' along the transcript (SLC13A3 is on the minus strand): canonical exon 10 -> exon 11
   splicing, the THE1C element in intron 10 whose exon splices to exon 11, and the predicted protein.
B  Share of samples positive (>= 5 reads and share >= 0.05) and detected (>= 2 reads) in TCGA and GTEx.
C  Per-sample junction reads against reads entering exon 11 from other exons: TCGA melanoma and GTEx kidney cortex
   (high SLC13A3 expression from its own promoter).
D  Melanoma positivity by quartile of MLANA reference-junction reads (Wilson 95% intervals).
E  CCLE cell lines with >= 5 junction reads."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = str(HERE / "figures" / "fig1")
SITE = REPO / "site" / "assets" / "figures" / "the1c-slc13a3" / "fig1.png"
NUM = json.load(open(HERE / "numbers.json"))
T, G, P, C = NUM["tcga"], NUM["gtex"], NUM["protein"], NUM["ccle"]

C_MEL, C_TE, C_NORM, C_SKIN, C_OTHER = PAL["blue"], PAL["magenta"], PAL["sage"], PAL["peach"], PAL["mid"]

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 3, 58, 104, 42)
axA.set_xlim(0, 100)
axA.set_ylim(0, 100)
axA.axis("off")
y0, eh = 70, 10


def exon(x0, x1, y=y0, face=INK, edge=INK, h=eh):
    axA.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, facecolor=face, edgecolor=edge, lw=0.6, zorder=3))


def arc(x0, x1, up=True, color=INK, h=14, ls="-"):
    ys = y0 + eh / 2 if up else y0 - eh / 2
    yt = ys + (h if up else -h)
    axA.plot([x0, (x0 + x1) / 2, x1], [ys, yt, ys], color=color, lw=0.7, ls=ls, zorder=2)


axA.plot([2, 99], [y0, y0], color=INK, lw=0.6, zorder=1)
# THE1C element (same strand as SLC13A3). Within the element, the exon, ATG and donor are drawn to scale: on the
# minus strand the element's 5' end is its highest coordinate, the exon model runs from there to the donor, and the
# rest of the element (3' of the donor) stays intronic.
ta, tb = 40, 61
te_len = P["te_end"] - P["te_start"] + 1
xd = ta + (tb - ta) * (P["te_end"] - P["donor"] + 1) / te_len          # donor (end of the THE1C exon)
xatg = ta + (tb - ta) * (P["te_end"] - P["atg_genomic"] + 1.5) / te_len  # middle of the ATG
axA.add_patch(Rectangle((ta, y0 - 4), tb - ta, 8, facecolor=PAL["wheat"], edgecolor="none", zorder=2))
exon(4, 12)                                        # exon 10
exon(ta, xd, face=C_TE, edge=C_TE)                 # THE1C exon (5' end of the element to the donor; start unknown)
exon(76, 83)                                       # exon 11
exon(88, 93)                                       # exon 12
exon(96.5, 99.5)                                   # exon 13 (truncated)
arc(12, 76, up=True, color=INK, h=16)
arc(xd, 76, up=False, color=C_TE, h=12)
for x, lab in [(8, "10"), (79.5, "11"), (90.5, "12"), (98, "13")]:
    axA.text(x, y0 + eh / 2 + 1.5, lab, ha="center", va="bottom", fontsize=6)
axA.text(4, y0 - eh / 2 - 2, f"{gene('SLC13A3')} exons, 5′ to 3′", ha="left", va="top", fontsize=6)
axA.text(ta + 3, y0 - 7, "THE1C", ha="center", va="top", fontsize=6)
axA.text((xd + 76) / 2, y0 - eh / 2 - 13, "junction", ha="center", va="top", fontsize=6)
axA.plot([xatg, xatg], [y0 + eh / 2, y0 + eh / 2 + 4], color=INK, lw=0.6)
axA.text(xatg, y0 + eh / 2 + 4.5, "ATG", ha="center", va="bottom", fontsize=6)

# protein bars (scaled to residues)
L = P["canonical_length"]
x0p, wp = 24, 74
sc = wp / L
yc, yn, bh = 28, 12, 6
axA.add_patch(Rectangle((x0p, yc - bh / 2), wp, bh, facecolor=PAL["light"], edgecolor=INK, lw=0.5))
cut = x0p + P["lost_residues"] * sc
axA.plot([cut, cut], [yc - bh / 2, yc + bh / 2], color=INK, lw=0.5)
nov = P["novel_residues"] * sc
axA.add_patch(Rectangle((cut - nov, yn - bh / 2), nov, bh, facecolor=C_TE, edgecolor=INK, lw=0.5))
axA.add_patch(Rectangle((cut, yn - bh / 2), x0p + wp - cut, bh, facecolor=PAL["light"], edgecolor=INK, lw=0.5))
axA.plot([cut, cut], [yn + bh / 2, yc - bh / 2], color=INK, lw=0.4, ls=(0, (2, 1.5)))
axA.text(x0p - 1.5, yc, f"SLC13A3, {L} residues", ha="right", va="center", fontsize=6)
axA.text(cut - nov - 1.5, yn, f"predicted, {P['predicted_length']} residues", ha="right", va="center", fontsize=6)
axA.text(cut - nov / 2, yn - bh / 2 - 1.5, f"{P['novel_residues']} new", ha="center", va="top", fontsize=6)
axA.text((cut + x0p + wp) / 2, yn - bh / 2 - 1.5, f"{P['shared_c_terminal']} shared", ha="center", va="top",
         fontsize=6)
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=-3)

# ------------------------------------------------------------------ B: prevalence
axB = mm_axes(fig, 136, 60, 32, 38)
style_axes(axB)
rows = [("Melanoma, primary", T["primary"], C_MEL),
        ("Melanoma, metastatic", T["metastatic"], C_MEL),
        (f"{T['n_other_tumour_types']} other tumor types", T["other_tumour"], C_OTHER),
        ("Adjacent normal", T["normal"], C_OTHER),
        (f"GTEx, {G['tissues']} tissues", dict(n=G["n"], positive=G["positive"], detected=G["detected"]), C_NORM),
        ("GTEx skin", dict(n=G["skin_n"], positive=G["skin_positive"], detected=G["skin_detected"]), C_SKIN)]
for i, (lab, d, col) in enumerate(rows):
    y = len(rows) - 1 - i
    det, pos = 100 * d["detected"] / d["n"], 100 * d["positive"] / d["n"]
    axB.barh(y, det, height=0.7, color=col, alpha=0.35, lw=0)
    axB.barh(y, pos, height=0.7, color=col, lw=0)
    axB.text(max(det, pos) + 1.5, y, f"{d['positive']:,}/{d['n']:,}", va="center", ha="left", fontsize=6)
axB.set_yticks(range(len(rows)))
axB.set_yticklabels([r[0] for r in rows][::-1])
axB.set_xlim(0, 60)
axB.set_xticks([0, 20, 40, 60])
axB.set_xlabel("Samples (%)")
axB.tick_params(axis="y", length=0)
panel_letter(fig, axB, "B", dx_mm=-31, dy_mm=-1)

# ------------------------------------------------------------------ C: junction vs other exon 11 reads
axC = mm_axes(fig, 13, 10, 38, 36)
style_axes(axC)
s = pd.read_csv(RES / "tcga_samples.tsv", sep="\t")
g = pd.read_csv(RES / "gtex_samples.tsv", sep="\t")
mel = s[s.group.isin(["SKCM_primary", "SKCM_metastatic"])]
rng = np.random.default_rng(7)


def jit(n):
    return np.exp(rng.uniform(-0.12, 0.12, n))


for df, col, lab, ms in [(g[g.SMTSD == "Kidney - Cortex"], C_NORM, "GTEx kidney cortex", 5),
                         (mel[~mel.positive], PAL["blue_light"], "Melanoma, negative", 5),
                         (mel[mel.positive], C_MEL, "Melanoma, positive", 6)]:
    other = (df.acceptor_total - df.reads).clip(lower=0) + 1
    axC.scatter(other * jit(len(df)), (df.reads + 1) * jit(len(df)), s=ms, color=col, lw=0, alpha=0.8,
                label=lab, rasterized=True)
axC.set_xscale("log")
axC.set_yscale("log")
axC.set_xlim(0.7, 3000)
axC.set_ylim(0.7, 30000)
axC.set_xlabel("Other reads into exon 11 + 1")
axC.set_ylabel("THE1C junction reads + 1")
axC.legend(loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0, markerscale=1.5)
panel_letter(fig, axC, "C", dx_mm=-11, dy_mm=1)

# ------------------------------------------------------------------ D: positivity by MLANA quartile
axD = mm_axes(fig, 69, 10, 30, 36)
style_axes(axD)
q = pd.read_csv(RES / "tcga_mlana_quartiles.tsv", sep="\t")
x = q.MLANA_quartile.values
yv = 100 * q.frac_pos.values
axD.bar(x, yv, width=0.65, color=C_MEL, lw=0)
axD.errorbar(x, yv, yerr=[yv - 100 * q.lo, 100 * q.hi - yv], fmt="none", ecolor=INK, elinewidth=0.5, capsize=1.2,
             capthick=0.5)
axD.set_xticks(x)
axD.set_xticklabels([f"{int(np.floor(m + 0.5)):,}" for m in q.MLANA_median], fontsize=6)   # round half up
axD.set_xlabel(f"Median {gene('MLANA')} reads, by quartile")
axD.set_ylabel("Melanomas positive (%)")
axD.set_ylim(0, 50)
panel_letter(fig, axD, "D", dx_mm=-10, dy_mm=1)

# ------------------------------------------------------------------ E: CCLE lines
axE = mm_axes(fig, 130, 10, 38, 38)
style_axes(axE)
top = C["top"]
ys = np.arange(len(top))[::-1]
axE.barh(ys, [t["reads"] for t in top], height=0.7, color=[C_MEL if t["melanoma"] else C_OTHER for t in top], lw=0)
axE.set_yticks(ys)
axE.set_yticklabels([t["line"] for t in top], fontsize=5.5)
axE.set_xscale("log")
axE.set_xlim(3, 400)
axE.set_xlabel("Junction reads")
axE.tick_params(axis="y", length=0)
axE.scatter([], [], marker="s", s=8, color=C_MEL, label="Melanoma")
axE.scatter([], [], marker="s", s=8, color=C_OTHER, label="Glioma")
axE.legend(loc="lower right", fontsize=5.5, handletextpad=0.1, borderaxespad=0)
panel_letter(fig, axE, "E", dx_mm=-20, dy_mm=1)

audit_text(fig)
save(fig, OUT)
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(OUT + ".png", SITE)
print("wrote", OUT)
