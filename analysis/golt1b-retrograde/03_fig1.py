#!/usr/bin/env python3
"""Figure 1: GOLT1B's closest DepMap partners are the machinery that receives Golgi-to-ER retrograde carriers.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and site/assets/figures/golt1b-retrograde/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, save, style_axes  # noqa: E402

RES = HERE / "results"
NJ = json.loads((HERE / "numbers.json").read_text())
FOC, MACH, MACH2, OTH, INK2 = PAL["magenta"], PAL["violet_mid"], PAL["violet_light"], PAL["mid"], PAL["ink2"]
DS = [("DepMap M1g", "DepMap", PAL["dusty"]), ("HAP1 qGI", "HAP1", PAL["sage"]),
      ("K562 Perturb-seq", "K562", PAL["wheat"])]
SNARE, NRZ = ["STX18", "USE1", "BNIP1"], ["NBAS", "RINT1", "ZW10"]
MACHINERY = SNARE + NRZ


def letter(fig, x_mm, y_mm, s):
    W, H = fig.get_size_inches() * 25.4
    fig.text(x_mm / W, y_mm / H, s, fontsize=9, fontweight="bold", color=INK, ha="left", va="top")


H_MM = 112
fig = new_figure(H_MM)

# ------------------------------------------------------------------ A: schematic (proteins, so roman labels)
ax = mm_axes(fig, 1, 60, 50, 49)
ax.set_xlim(0, 50)
ax.set_ylim(0, 49)
ax.axis("off")
ax.plot([2, 48], [10, 10], color=OTH, lw=2.6, solid_capstyle="round")
ax.text(47, 6.5, "ER membrane", fontsize=6, ha="right", va="center")
ax.plot(np.linspace(14, 38, 50), 44 + 1.5 * ((np.linspace(14, 38, 50) - 26) / 12) ** 2, color=OTH, lw=2.6,
        solid_capstyle="round")
ax.text(39.5, 45, "Golgi", fontsize=6, ha="left", va="center")
ax.add_patch(Circle((26, 31), 3.2, facecolor="white", edgecolor=OTH, lw=1.6))
ax.annotate("", xy=(26, 35.0), xytext=(26, 41.6), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.6,
                                                                   mutation_scale=6))
ax.text(30.2, 31, "retrograde\ncarrier", fontsize=6, ha="left", va="center", linespacing=1.1)
# NRZ tether: a stalk rising from the ER
for k, (x, y, lab) in enumerate([(15.5, 13.6, "ZW10"), (15.5, 18.4, "RINT1"), (15.5, 23.2, "NBAS")]):
    ax.add_patch(FancyBboxPatch((x - 3.6, y - 2.0), 7.2, 4.0, boxstyle="round,pad=0,rounding_size=1.2",
                                facecolor=MACH, edgecolor="none"))
    ax.text(x, y, lab, fontsize=5.5, ha="center", va="center")
ax.text(15.5, 27.0, "NRZ tether", fontsize=6, ha="center", va="bottom")
# SNARE in the membrane
for k, lab in enumerate(SNARE):
    x = 29 + 4.4 * k
    ax.plot([x, x], [10, 16.5], color=MACH, lw=2.4, solid_capstyle="round")
    ax.text(x, 18.0, lab, fontsize=5.5, ha="center", va="bottom", rotation=90)
ax.text(33.4, 24.6, "SNARE", fontsize=6, ha="center", va="bottom")
# GOLT1B in the membrane
for j in range(4):
    ax.plot([42.2 + 1.0 * j] * 2, [8.6, 11.4], color=FOC, lw=1.0, solid_capstyle="round")
ax.text(43.7, 13.0, "GOLT1B?", fontsize=6, ha="center", va="bottom")
letter(fig, 1, H_MM - 1, "A")

# ------------------------------------------------------------------ B: GOLT1B's top DepMap partners
top = pd.read_csv(RES / "golt1b_top_partners.tsv", sep="\t")
t = top[top["dataset"] == "DepMap M1g"].head(12)
ax = mm_axes(fig, 72, 66, 26, 41)
style_axes(ax)
y = np.arange(len(t))[::-1]
cols = [MACH if p in MACHINERY else (MACH2 if p == "C19orf25" else OTH) for p in t["partner"]]
ax.barh(y, t["z"], height=0.68, color=cols, lw=0)
ax.set_yticks(y)
ax.set_yticklabels([gene(p) for p in t["partner"]], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 8)
ax.set_xticks([0, 4, 8])
ax.set_xlabel(gene("GOLT1B") + " similarity,\nDepMap (z)")
letter(fig, 54, H_MM - 1, "B")

# ------------------------------------------------------------------ C: GOLT1B z with each machinery subunit
nm = pd.read_csv(RES / "golt1b_named_partners.tsv", sep="\t")
ax = mm_axes(fig, 116, 66, 54, 41)
style_axes(ax)
order = ["BNIP1", "USE1", "STX18", "NBAS", "RINT1", "ZW10"]
for (ds, lab, col), dx in zip(DS, [-0.22, 0.0, 0.22]):
    s = nm[nm["dataset"] == ds].set_index("partner").loc[order, "z"]
    ax.scatter(np.arange(6) + dx, s.to_numpy(), s=13, color=col, lw=0, label=lab, zorder=3)
ax.axhline(0, color=INK2, lw=0.5)
ax.axvline(2.5, color=PAL["light"], lw=0.6, zorder=0)
ax.set_xticks(range(6))
ax.set_xticklabels([gene(g) for g in order], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.text(1, 8.4, "SNARE", fontsize=6, ha="center", va="top")
ax.text(4, 8.4, "NRZ tether", fontsize=6, ha="center", va="top")
ax.set_ylabel(gene("GOLT1B") + " similarity (z)")
ax.set_ylim(-0.5, 8.5)
ax.set_xlim(-0.6, 5.6)
ax.legend(loc="upper right", ncol=3, frameon=False, columnspacing=0.8, handletextpad=0.1, borderaxespad=0.0,
          bbox_to_anchor=(1.0, 0.93))
letter(fig, 103, H_MM - 1, "C")

# ------------------------------------------------------------------ D: HAP1 SNARE set score across all genes
allg = pd.read_csv(RES / "setscore_all_genes.tsv", sep="\t")
g = allg[(allg["dataset"] == "HAP1 qGI") & (allg["set"] == "SNARE")]
ax = mm_axes(fig, 13, 11, 46, 40)
style_axes(ax)
bins = np.arange(-5, 6.01, 0.4)
h, e = np.histogram(g["Zc"].clip(-4.99, 5.99), bins=bins)
ax.bar(e[:-1], np.where(h > 0, h, np.nan), width=0.4, align="edge", color=PAL["light"], edgecolor="none")
ax.set_yscale("log")
ax.set_ylim(0.6, 8000)
for m in SNARE:
    v = g.loc[g["gene"] == m, "Zc"].iloc[0]
    ax.plot([v, v], [0.6, 2.2], color=MACH, lw=1.0)
ax.text(2.3, 3.0, "SNARE subunits", fontsize=6, ha="center", va="bottom")
v = g.loc[g["gene"] == "GOLT1B", "Zc"].iloc[0]
ax.plot([v, v], [0.6, 40], color=FOC, lw=0.9)
ax.scatter([v], [40], s=14, color=FOC, lw=0, zorder=3)
ax.text(v + 0.2, 40, gene("GOLT1B"), fontsize=6, ha="left", va="center")
ax.set_xlim(-5, 6)
ax.set_xlabel("SNARE set score, HAP1 (Zc)")
ax.set_ylabel("Genes")
letter(fig, 1, 56, "D")

# ------------------------------------------------------------------ E: K562 similarity is not specific
ax = mm_axes(fig, 74, 11, 46, 40)
style_axes(ax)
groups = [("SNARE", None), ("EIF2B1-5", "EIF2B1-5"), ("FARSA/FARSB", "FARSA/FARSB"), ("SRP68", "SRP68")]
labels = ["SNARE", gene("EIF2B1") + "-" + gene("5"), gene("FARSA") + ",\n" + gene("FARSB"), gene("SRP68")]
w = 0.26
for k, (ds, lab, col) in enumerate(DS):
    key = {"DepMap M1g": ("depmap", "M1g"), "HAP1 qGI": ("qgi", None), "K562 Perturb-seq": ("k562", None)}[ds]
    d = NJ["01_compute"][key[0]] if key[1] is None else NJ["01_compute"][key[0]][key[1]]
    vals = [d["SNARE_mean_z"]] + [d[f"alt_mean_z_{a}"] for _, a in groups[1:]]
    ax.bar(np.arange(4) + (k - 1) * w, vals, width=w, color=col, lw=0)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(range(4))
ax.set_xticklabels(labels, fontsize=6)
ax.tick_params(axis="x", length=0)
ax.set_ylabel(gene("GOLT1B") + " similarity (mean z)")
ax.set_ylim(-1.5, 5.2)
letter(fig, 62, 56, "E")

# ------------------------------------------------------------------ F: OpenCell interactors (proteins, roman)
it = pd.read_csv(RES / "interactions_golt1b.tsv", sep="\t")
ps = it.loc[it["source"] == "OpenCell", "partners"].iloc[0].split(";")
mach_like = set(MACHINERY) | {"SCFD1"}
ps = sorted(ps, key=lambda p: (p not in mach_like, p))
ax = mm_axes(fig, 125, 8, 46, 46)
ax.set_xlim(-2.05, 2.05)
ax.set_ylim(-1.75, 1.75)
ax.set_aspect("equal")
ax.axis("off")
ang = np.pi / 2 - np.arange(len(ps)) * 2 * np.pi / len(ps)
for a, p in zip(ang, ps):
    x, y = np.cos(a), np.sin(a)
    ax.plot([0, 0.86 * x], [0, 0.86 * y], color=PAL["light"], lw=0.6, zorder=1)
    ax.scatter([x], [y], s=16, color=MACH if p in mach_like else OTH, lw=0, zorder=3)
    ax.text(1.14 * x, 1.14 * y, p, fontsize=5.5, ha="left" if x > 0.15 else ("right" if x < -0.15 else "center"),
            va="center")
ax.scatter([0], [0], s=30, color=FOC, lw=0, zorder=3)
ax.text(0, -0.2, "GOLT1B", fontsize=6, ha="center", va="top")
letter(fig, 124, 56, "F")

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "golt1b-retrograde"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
