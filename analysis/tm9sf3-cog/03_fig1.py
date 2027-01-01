#!/usr/bin/env python3
"""Figure 1: TM9SF3's fitness and genetic-interaction profiles track all eight COG subunits.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and site/assets/figures/tm9sf3-cog/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, save, style_axes  # noqa: E402

RES = HERE / "results"
NJ = json.loads((HERE / "numbers.json").read_text())
N = NJ["01_compute"]
FOC, PAR, COGC, OTH, INK2 = PAL["magenta"], PAL["blue"], PAL["violet_mid"], PAL["mid"], PAL["ink2"]
DS = [("DepMap M1g", "DepMap", PAL["dusty"]), ("HAP1 qGI", "HAP1", PAL["sage"]),
      ("Sanger Project Score", "Project Score", PAL["wheat"])]
COG = [f"COG{i}" for i in range(1, 9)]


def letter(fig, x_mm, y_mm, s):
    W, H = fig.get_size_inches() * 25.4
    fig.text(x_mm / W, y_mm / H, s, fontsize=9, fontweight="bold", color=INK, ha="left", va="top")


H_MM = 112
fig = new_figure(H_MM)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 1, 60, 48, 49)
ax.set_xlim(0, 48)
ax.set_ylim(0, 49)
ax.axis("off")
for k, y in enumerate([12, 19, 26]):           # Golgi cisternae
    xs = np.linspace(9, 41, 60)
    ax.plot(xs, y + 2.2 * ((xs - 25) / 16) ** 2, color=OTH, lw=2.6, solid_capstyle="round")
ax.text(42.5, 20, "Golgi\ncisternae", fontsize=6, ha="left", va="center", linespacing=1.1)
ax.add_patch(Ellipse((15, 38.5), 5.2, 5.2, facecolor="white", edgecolor=OTH, lw=1.6))
ax.text(15, 43.2, "vesicle", fontsize=6, ha="center", va="bottom")
ax.add_patch(Ellipse((22.5, 34.5), 7.5, 4.4, facecolor=COGC, edgecolor="none"))
ax.add_patch(Ellipse((29.5, 34.5), 7.5, 4.4, facecolor=PAL["violet_light"], edgecolor="none"))
ax.text(22.5, 34.5, "A", fontsize=6, ha="center", va="center")
ax.text(29.5, 34.5, "B", fontsize=6, ha="center", va="center")
ax.text(26, 38.3, "COG complex (lobes A, B)", fontsize=6, ha="left", va="bottom")
ax.plot([26, 26], [32.3, 28.6], color=INK2, lw=0.6)
# TM9SF3: nine transmembrane segments in the middle cisterna
for j in range(9):
    x = 20.5 + 1.05 * j
    ax.plot([x, x], [17.6, 20.6], color=FOC, lw=1.0, solid_capstyle="round")
ax.text(25, 15.6, "TM9SF3", fontsize=6.5, ha="center", va="top")
letter(fig, 1, H_MM - 1, "A")


# ------------------------------------------------------------------ B, C: COG set score across all genes
allg = pd.read_csv(RES / "cog_setscore_all_genes.tsv", sep="\t")


def setscore_panel(x0, ds, lab, xmax, ticks, lab_ha, cog_y):
    ax = mm_axes(fig, x0, 66, 50, 40)
    style_axes(ax)
    g = allg[allg["dataset"] == ds]
    bins = np.arange(-4, xmax + 0.5, 0.5)
    h, e = np.histogram(g["Zc"].clip(upper=xmax - 0.01), bins=bins)
    ax.bar(e[:-1], np.where(h > 0, h, np.nan), width=0.5, align="edge", color=PAL["light"], edgecolor="none")
    ax.set_yscale("log")
    ax.set_ylim(0.6, 8000)
    cogv = g[g["gene"].isin(COG)]["Zc"].to_numpy()
    for v in cogv:
        ax.plot([v, v], [0.6, 2.2], color=COGC, lw=1.0)
    for (name, col, yy), ha in zip((("TM9SF3", FOC, 60), ("TM9SF2", PAR, 12)), lab_ha):
        v = g.loc[g["gene"] == name, "Zc"].iloc[0]
        ax.plot([v, v], [0.6, yy], color=col, lw=0.9)
        ax.scatter([v], [yy], s=14, color=col, zorder=3, lw=0)
        dx = {"center": 0, "right": -0.012 * (xmax + 4), "left": 0.012 * (xmax + 4)}[ha]
        ax.text(v + dx, yy * (1.6 if ha == "center" else 1.0), gene(name), fontsize=6, ha=ha,
                va="bottom" if ha == "center" else "center")
    if cog_y > 50:   # label above the histogram, with a leader to the ticks
        ax.plot([np.mean(cogv)] * 2, [3.6, cog_y * 0.85], color=INK2, lw=0.4)
    ax.text(np.mean(cogv), cog_y, "COG subunits", fontsize=6, ha="center", va="bottom")
    ax.set_xlim(-4, xmax)
    ax.set_xticks(ticks)
    ax.set_xlabel(f"COG set score, {lab} (Zc)")
    ax.set_ylabel("Genes")
    return ax


setscore_panel(62, "DepMap M1g", "DepMap", 26, [0, 5, 10, 15, 20, 25], ("center", "center"), 3.2)
letter(fig, 51, H_MM - 1, "B")
setscore_panel(120, "HAP1 qGI", "HAP1", 9, [-3, 0, 3, 6, 9], ("right", "left"), 150)
letter(fig, 110, H_MM - 1, "C")

# ------------------------------------------------------------------ D: TM9SF3 z with each COG subunit
mem = pd.read_csv(RES / "tm9sf3_cog_member_z.tsv", sep="\t")
ax = mm_axes(fig, 12, 11, 50, 40)
style_axes(ax)
offs = [-0.22, 0.0, 0.22]
for (ds, lab, col), dx in zip(DS, offs):
    s = mem[mem["dataset"] == ds].set_index("member").loc[COG, "z"]
    ax.scatter(np.arange(8) + dx, s.to_numpy(), s=13, color=col, lw=0, label=lab, zorder=3)
ax.axhline(0, color=INK2, lw=0.5)
ax.set_xticks(range(8))
ax.set_xticklabels([str(i) for i in range(1, 9)])
ax.set_xlabel("COG subunit")
ax.set_ylabel(gene("TM9SF3") + " similarity (z)")
ax.set_ylim(-0.5, 7.2)
ax.set_xlim(-0.6, 7.6)
ax.legend(loc="upper left", ncol=3, frameon=False, columnspacing=0.8, handletextpad=0.1, borderaxespad=0.0,
          bbox_to_anchor=(0.0, 1.06))
letter(fig, 1, 56, "D")

# ------------------------------------------------------------------ E: TM9SF3's top DepMap partners
top = pd.read_csv(RES / "tm9sf3_top_partners.tsv", sep="\t")
t = top[top["dataset"] == "DepMap M1g"].head(12)
ax = mm_axes(fig, 84, 11, 30, 42)
style_axes(ax)
y = np.arange(len(t))[::-1]
ax.barh(y, t["z"], height=0.68, color=[COGC if c else OTH for c in t["is_cog"]], lw=0)
ax.set_yticks(y)
ax.set_yticklabels([gene(p) for p in t["partner"]], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 10.8)
ax.set_xticks([0, 5, 10])
ax.set_xlabel(gene("TM9SF3") + " similarity,\nDepMap (z)")
letter(fig, 66, 56, "E")

# ------------------------------------------------------------------ F: the TM9SF paralogs
fam = pd.read_csv(RES / "cog_set_scores.tsv", sep="\t")
fam = fam[fam["set"] == "COG1-8"]
ax = mm_axes(fig, 130, 11, 40, 40)
style_axes(ax)
fams = ["TM9SF1", "TM9SF2", "TM9SF3", "TM9SF4"]
w = 0.26
for k, (ds, lab, col) in enumerate(DS):
    s = fam[fam["dataset"] == ds].set_index("gene").loc[fams, "Zc"]
    ax.bar(np.arange(4) + (k - 1) * w, s.to_numpy(), width=w, color=col, lw=0)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(range(4))
ax.set_xticklabels([gene(g) for g in fams], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.set_ylabel("COG set score (Zc)")
ax.set_ylim(-1, 8.5)
letter(fig, 119, 56, "F")

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "tm9sf3-cog"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
