#!/usr/bin/env python3
"""Figure 1: tumours and normal tissues use the GNAS NJ at the same low level, far below the 1% cut-off.
Reads results/ and numbers.json only (panel D from results/depth_usage.tsv, written by 03_usage.py); writes
figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import polars as pl
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

from gnas import HERE, REPO, RES, SLUG, MIN_LOCAL  # noqa: E402

NB = json.load(open(HERE / "numbers.json"))
rd = lambda n: pl.read_csv(RES / n, separator="\t")
NORM, TUM = PAL["blue"], PAL["magenta"]
rng = np.random.default_rng(1)

fig = new_figure(height_mm=64)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 3, 4, 42, 52)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
ex_y, ex_h = 5.2, 1.2
ax.add_patch(FancyBboxPatch((0.2, ex_y), 2.6, ex_h, boxstyle="round,pad=0,rounding_size=0.15", fc=PAL["mid2"], ec="none"))
ax.add_patch(FancyBboxPatch((5.9, ex_y), 4.0, ex_h, boxstyle="round,pad=0,rounding_size=0.15", fc=PAL["mid2"], ec="none"))
# peptide-encoding stretch in the shifted frame (nt 30-56 of exon 13), schematic
x0 = 8.3
ax.add_patch(FancyBboxPatch((x0, ex_y), 1.0, ex_h, boxstyle="round,pad=0,rounding_size=0.08",
                            fc=PAL["violet_mid"], ec="none"))
ax.plot([2.8, 5.9], [ex_y + ex_h / 2] * 2, color=INK, lw=0.5)
ax.text(1.5, ex_y + ex_h / 2, "Exon 12", ha="center", va="center", fontsize=6)
ax.text(7.1, ex_y + ex_h / 2, "Exon 13", ha="center", va="center", fontsize=5.5)
t = np.linspace(0, np.pi, 60)
xs = 2.8 + (6.15 - 2.8) * (1 - np.cos(t)) / 2
ax.plot(xs, ex_y + ex_h + 2.3 * np.sin(t), color=TUM, lw=0.9)
ax.text(4.5, ex_y + ex_h + 2.5, "Neojunction (NJ), 2 nt later", ha="center", va="bottom", fontsize=6)
xs = 2.8 + (5.9 - 2.8) * (1 - np.cos(t)) / 2
ax.plot(xs, ex_y - 1.8 * np.sin(t), color=PAL["ink2"], lw=0.9)
ax.text(4.35, ex_y - 2.0, "Canonical", ha="center", va="top", fontsize=6)
ax.text(0.2, 9.95, gene("GNAS") + " (plus strand), last two exons", ha="left", va="top", fontsize=5.5)
mp = NB["nj_protein_mane"]
ax.text(5.0, 1.9, f"The NJ shifts the reading frame of exon 13:\nthe last {mp['residues_replaced']} residues of G\u03b1s give way to\n"
        f"{mp['new_residues']} new ones that carry SLLLPSFHL (violet)", ha="center", va="top",
        fontsize=5.5, linespacing=1.3)
panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=1.5)

# ---------------- B: fraction of libraries at or above each usage ----------------
ax = mm_axes(fig, 57, 13, 30, 43)
style_axes(ax)
cdf = rd("usage_cdf.tsv").filter(pl.col("x") > 0)
for lab, col in (("TCGA_primary", TUM), ("GTEx", NORM)):
    d = cdf.filter((pl.col("set") == lab) & (pl.col("frac_ge") > 0))
    ax.plot(100 * d["x"].to_numpy(), d["frac_ge"].to_numpy(), color=col, lw=0.9)
    mx = NB["pan"][lab]["max_pct"]
    nn = NB["pan"][lab]["n_depth1k"]
    ax.plot([mx], [1 / nn], "o", ms=2.2, color=col, mec="none")
ax.axvline(1.0, color=INK, lw=0.5, ls=(0, (3, 2)))
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(1e-3, 3)
ax.set_ylim(3e-5, 1.2)
ax.set_xticks([1e-3, 1e-2, 1e-1, 1])
ax.set_xticklabels(["0.001", "0.01", "0.1", "1"])
ax.set_yticks([1e-4, 1e-3, 1e-2, 1e-1, 1])
ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
ax.set_xlabel("NJ usage (%)")
ax.set_ylabel("Libraries at or above (%)")
ax.text(1.0 * 0.85, 0.5, "1% cut-off", rotation=90, ha="right", va="center", fontsize=5.5)
ax.plot([1.3e-3, 2.6e-3], [1.6e-4, 1.6e-4], color=TUM, lw=0.9)
ax.text(3e-3, 1.6e-4, "TCGA tumors", va="center", fontsize=5.5)
ax.plot([1.3e-3, 2.6e-3], [6.5e-5, 6.5e-5], color=NORM, lw=0.9)
ax.text(3e-3, 6.5e-5, "GTEx normal", va="center", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------- C: median usage per TCGA project and GTEx tissue ----------------
ax = mm_axes(fig, 100, 13, 24, 43)
style_axes(ax)
bc = rd("usage_by_cohort.tsv").filter(pl.col("n_depth1k") > 0)
bt = rd("usage_by_tissue.tsv").filter(pl.col("n_depth1k") > 0)
for i, (d, col, lab) in enumerate(((bc, TUM, "TCGA_primary"), (bt, NORM, "GTEx"))):
    y = 100 * d["median_usage"].to_numpy()
    x = i + rng.uniform(-0.18, 0.18, len(y))
    ax.scatter(x, y, s=5, color=col, edgecolors="none", alpha=0.85, zorder=3)
    m = NB["pan"][lab]["median_pct"]
    ax.plot([i - 0.3, i + 0.3], [m, m], color=INK, lw=0.8, zorder=4)
ax.set_xlim(-0.6, 1.6)
ax.set_xticks([0, 1])
ax.set_xticklabels([f"TCGA\nprojects", f"GTEx\ntissues"])
ax.set_ylim(-0.003, 0.08)
ax.set_yticks([0, 0.02, 0.04, 0.06, 0.08])
ax.set_ylabel("Median NJ usage (%)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D: usage against local depth ----------------
ax = mm_axes(fig, 139, 13, 30, 43)
style_axes(ax)
du = rd("depth_usage.tsv")
for lab, col, z in (("GTEx", NORM, 2), ("TCGA_primary", TUM, 3)):
    d = du.filter(pl.col("set") == lab)
    assert d.height > 0 and d["depth"].min() >= MIN_LOCAL
    u = 100 * (d["nj"] / d["depth"]).to_numpy()
    ax.scatter(d["depth"].to_numpy(), u, s=1.2, color=col, edgecolors="none", alpha=0.35, zorder=z, rasterized=True)
ax.axhline(1.0, color=INK, lw=0.5, ls=(0, (3, 2)))
ax.set_xscale("log")
ax.set_xlim(MIN_LOCAL * 0.9, 1.2e5)
ax.set_ylim(-0.03, 1.25)
ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0, 1.25])
ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1", "1.25"])
ax.set_xlabel("NJ + canonical reads")
ax.set_ylabel("NJ usage (%)")
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote fig1")
