#!/usr/bin/env python3
"""Figure 1: at matched depth and read length, normal samples carry the RPL22 NJ about as often as tumours.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import polars as pl
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

from rpl import HERE, REPO, RES, SLUG  # noqa: E402

NB = json.load(open(HERE / "numbers.json"))
rd = lambda n: pl.read_csv(RES / n, separator="\t")
NORM, TUM = PAL["blue"], PAL["magenta"]

fig = new_figure(height_mm=62)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 4, 8, 38, 48)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
ex_y, ex_h = 5.0, 1.2
ax.add_patch(FancyBboxPatch((0.2, ex_y), 2.8, ex_h, boxstyle="round,pad=0,rounding_size=0.15", fc=PAL["mid2"], ec="none"))
ax.add_patch(FancyBboxPatch((6.4, ex_y), 3.4, ex_h, boxstyle="round,pad=0,rounding_size=0.15", fc=PAL["mid2"], ec="none"))
ax.add_patch(FancyBboxPatch((6.4, ex_y), 0.7, ex_h, boxstyle="round,pad=0,rounding_size=0.1", fc=PAL["violet_mid"], ec="none"))
ax.plot([3.0, 6.4], [ex_y + ex_h / 2] * 2, color=INK, lw=0.5)
ax.text(1.6, ex_y + ex_h / 2, "Exon 2", ha="center", va="center", fontsize=6)
ax.text(8.45, ex_y + ex_h / 2, "Exon 3", ha="center", va="center", fontsize=6)
t = np.linspace(0, np.pi, 60)
# NJ above the exons, canonical below (sashimi style)
xs = 3.0 + (7.1 - 3.0) * (1 - np.cos(t)) / 2
ax.plot(xs, ex_y + ex_h + 2.4 * np.sin(t), color=TUM, lw=0.9)
ax.text(5.05, ex_y + ex_h + 2.6, "Neojunction (NJ)", ha="center", va="bottom", fontsize=6)
xs = 3.0 + (6.4 - 3.0) * (1 - np.cos(t)) / 2
ax.plot(xs, ex_y - 1.9 * np.sin(t), color=PAL["ink2"], lw=0.9)
ax.text(4.7, ex_y - 2.1, "Canonical", ha="center", va="top", fontsize=6)
ax.text(0.2, 9.9, gene("RPL22") + " (minus strand, shown 5\u2032 to 3\u2032)", ha="left", va="top", fontsize=5.5)
res = NB["protein"]["deleted"].split("-")
ax.text(5.0, 1.6, f"NJ skips {NB['protein']['exon3_first6']}, the first 6 nt of exon 3:\n"
        f"residues {res[0]}\u2013{res[1]} ({NB['protein']['residues'][0]}, {NB['protein']['residues'][1]}) "
        f"of {NB['protein']['length']} lost, in frame", ha="center", va="top", fontsize=5.5, linespacing=1.3)
panel_letter(fig, ax, "A", dx_mm=-3, dy_mm=1.5)

# ---------------- B: informative positives ----------------
ax = mm_axes(fig, 64, 13, 28, 43)
style_axes(ax)
rows = [("GTEx LCL", "lcl", NORM), ("GTEx skin", "skin", NORM), ("GTEx fibroblasts", "fibroblasts", NORM),
        ("GEUVADIS LCL", "geuv", NORM), ("All GTEx normal", "gtex_normal", NORM),
        ("TCGA STAD", "stad", TUM), ("TCGA OV", "ov", TUM), ("All TCGA", "tcga", TUM)]
def get(key, D):
    if key == "geuv":
        d = NB["sra_lcl_skin"][f"LCL_GEUVADIS_ERP001942|{D}"]
        return d["pct"], d["lo"], d["hi"]
    d = NB[f"inf_{D}"][key]
    return d["pct"], d["lo"], d["hi"]
ys = np.arange(len(rows))[::-1].astype(float)
ys[5:] -= 0.6
for y, (lab, key, col) in zip(ys, rows):
    for D, off, fc in (("D_donor", 0.17, col), ("D_canon", -0.17, "white")):
        p, lo, hi = get(key, D)
        ax.plot([lo, hi], [y + off] * 2, color=col, lw=0.8, solid_capstyle="butt", zorder=2)
        ax.plot(p, y + off, "o", ms=3.4, mfc=fc, mec=col, mew=0.8, zorder=3)
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows])
ax.set_xlim(0, 27)
ax.set_ylim(ys.min() - 0.7, ys.max() + 0.7)
ax.set_xlabel("Informative samples with NJ \u2265 1% (%)")
ax.tick_params(axis="y", length=0)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc=INK, mec=INK, ms=3.4, label="All donor reads"),
                   Line2D([], [], marker="o", ls="", mfc="white", mec=INK, ms=3.4, label="Canonical only")],
          loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-22)

# ---------------- C: positives by depth ----------------
ax = mm_axes(fig, 104, 13, 29, 43)
style_axes(ax)
db = rd("depth_bins.tsv").filter(pl.col("depth_bin") != "0")
bins = ["1-29", "30-99", "100-299", ">=300"]
labels = ["1\u201329", "30\u201399", "100\u2013299", "\u2265300"]
for src, col, off, lab in (("GTEx_normal_2x76", NORM, -0.12, "GTEx normal"), ("TCGA_2x75", TUM, 0.12, "TCGA tumors")):
    s = db.filter(pl.col("source") == src)
    xs, ps = [], []
    for i, b in enumerate(bins):
        r = s.filter(pl.col("depth_bin") == b).row(0, named=True)
        if r["n"] == 0:
            continue
        ax.plot([i + off] * 2, [100 * r["lo95"], 100 * r["hi95"]], color=col, lw=0.8, zorder=2)
        xs.append(i + off)
        ps.append(100 * r["frac"])
    ax.plot(xs, ps, "-o", color=col, ms=3.2, lw=0.8, mec=col, label=lab, zorder=3)
ax.set_xticks(range(len(bins)))
ax.set_xticklabels(labels, fontsize=5.5)
ax.set_ylim(0, 30)
ax.set_xlabel("NJ + canonical reads")
ax.set_ylabel("Samples with NJ \u2265 1% (%)")
ax.set_ylim(0, 30)
ax.set_xlim(-0.5, len(bins) - 0.5)
ax.axvline(2.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.legend(loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-8)

# ---------------- D: tissue-matched usage ----------------
ax = mm_axes(fig, 147, 13, 23, 43)
style_axes(ax)
mt = NB["matched_tissue"]
order = [("STAD", "Stomach"), ("OV", "Ovary"), ("ESCA", "Esophagus"), ("GBM", "Brain"), ("ALL_2x75", "All")]
ys = np.arange(len(order))[::-1].astype(float)
ys[-1] -= 0.4
for y, (k, lab) in zip(ys, order):
    d = mt[k]
    ax.plot([d["lo"], d["hi"]], [y, y], color=PAL["violet"], lw=0.8, zorder=2)
    ax.plot(d["ratio"], y, "o", ms=3.4, color=PAL["violet"], zorder=3)
ax.axvline(1, color=PAL["mid"], lw=0.6, zorder=1)
ax.set_xscale("log", base=2)
ax.set_xlim(0.4, 2.5)
ax.set_xticks([0.5, 1, 2])
ax.set_xticklabels(["0.5", "1", "2"])
ax.set_yticks(ys)
ax.set_yticklabels([o[1] for o in order])
ax.tick_params(axis="y", length=0)
ax.set_ylim(ys.min() - 0.7, ys.max() + 0.7)
ax.set_xlabel("NJ share,\ntumor / normal tissue")
panel_letter(fig, ax, "D", dx_mm=-17)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
