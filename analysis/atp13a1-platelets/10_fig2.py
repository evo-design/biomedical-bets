#!/usr/bin/env python3
"""Figure 2: the common-variant platelet signal at ATP13A1.

(A) common genome-wide significant variants within 1 Mb (Pan-UKB, European ancestry) against the per-allele effect of
truncating ATP13A1 variants; (B) haplotypes of the two common ATP13A1 alleles; (C) their platelet-count effects next
to the truncating alleles; (D) effect of the 3' UTR deletion on ATP13A1 and MAU2 expression (GTEx v8).
Reads results/ only.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import RES, SLUG, START37, END37  # noqa: E402

FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
L = json.load(open(RES / "numbers_locus.json"))
NB = json.load(open(RES / "numbers_burden.json"))
C = pd.read_csv(RES / "common_variants_30080.tsv", sep="\t")
G = pd.read_csv(RES / "gtex_rs3841260.tsv", sep="\t")
PLT, DELC, SNVC = PAL["magenta"], PAL["blue"], PAL["violet"]
fig = new_figure(height_mm=60)

# ------------------------------------------------------------------ A: locus
ax = mm_axes(fig, 13, 14, 48, 40)
style_axes(ax)
mb = C.pos / 1e6
ax.scatter(mb, C.beta_EUR, s=3, c=PAL["mid"], lw=0, zorder=2)
a = L["alleles"]
for key, c in [("rs3841260_30080", DELC), ("rs45522544_30080", SNVC)]:
    ax.scatter(a[key]["pos37"] / 1e6, a[key]["beta_EUR"], s=16, c=c, lw=0, zorder=3)
plof = NB["burden"]["pLoF"]["30080"]
ax.axhline(plof["per_allele"], color=PLT, lw=0.8, ls=(0, (3, 2)))
ax.axhspan(plof["per_allele_lo"], plof["per_allele_hi"], color=PAL["magenta_light"], lw=0, zorder=0)
ax.axhline(0, color=INK, lw=0.4)
ax.add_patch(Rectangle((START37 / 1e6, -0.66), (END37 - START37) / 1e6, 0.05, fc=INK, ec="none"))
ax.text((START37 + END37) / 2e6 + 0.04, -0.635, gene("ATP13A1"), fontsize=6, ha="left", va="center")
ax.text(18.78, plof["per_allele"] + 0.03, "Truncating alleles", fontsize=6, ha="left", va="bottom")
ax.text(a["rs45522544_30080"]["pos37"] / 1e6 + 0.06, a["rs45522544_30080"]["beta_EUR"], "p.Glu556Lys", fontsize=6,
        va="center")
ax.annotate("3′ UTR deletion", xy=(a["rs3841260_30080"]["pos37"] / 1e6, a["rs3841260_30080"]["beta_EUR"]),
            xytext=(20.02, -0.14), fontsize=6, ha="left", va="center",
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK, shrinkA=1, shrinkB=2.5))
ax.set_xlim(18.74, 20.79)
ax.set_ylim(-0.68, 0.3)
ax.set_xlabel("Chromosome 19 position (Mb, GRCh37)")
ax.set_ylabel("Platelet count (SD per allele)")
panel_letter(fig, ax, "A", dx_mm=-11, dy_mm=1.5)

# ------------------------------------------------------------------ B: haplotypes (1000 Genomes Europeans)
ld = L["ld"]["EUR"]
ax = mm_axes(fig, 66, 14, 33, 40)
ax.set_xlim(0, 33)
ax.set_ylim(0, 40)
ax.axis("off")
haps = [("No deletion", 1 - ld["af_del"], None, None),
        ("Deletion", ld["af_del"] - ld["af_e556k"], DELC, None),
        ("Deletion and p.Glu556Lys", ld["af_e556k"], DELC, SNVC)]
for i, (name, f, c1, c2) in enumerate(haps):
    y = 31 - i * 11.5
    ax.plot([2, 31], [y, y], color=PAL["ink2"], lw=0.8)
    if c1:
        ax.add_patch(Rectangle((7, y - 1.6), 2.4, 3.2, fc=c1, ec="none"))
    if c2:
        ax.add_patch(Rectangle((22, y - 1.6), 2.4, 3.2, fc=c2, ec="none"))
    ax.text(2, y + 2.6, f"{name}, {100 * f:.1f}%", fontsize=6, ha="left", va="bottom")
ax.text(8.2, 0.5, "3′ UTR", fontsize=6, ha="center", va="bottom")
ax.text(23.2, 0.5, "Codon 556", fontsize=6, ha="center", va="bottom")
panel_letter(fig, ax, "B", dx_mm=-1, dy_mm=1.5)

# ------------------------------------------------------------------ C: effects on platelet count
ax = mm_axes(fig, 111, 14, 18, 40)
style_axes(ax, grid=True)
items = [("Truncating", plof["per_allele"], (plof["per_allele_hi"] - plof["per_allele"]) / 1.96, PLT),
         ("Deletion", a["rs3841260_30080"]["beta_EUR"], a["rs3841260_30080"]["se_EUR"], DELC),
         ("p.Glu556Lys", a["rs45522544_30080"]["beta_EUR"], a["rs45522544_30080"]["se_EUR"], SNVC)]
for i, (nm, b, se, c) in enumerate(items):
    ax.bar(i, b, width=0.65, color=c, lw=0)
    ax.plot([i, i], [b - 1.96 * se, b + 1.96 * se], color=INK, lw=0.6)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(range(3))
ax.set_xticklabels([x[0] for x in items], rotation=40, ha="right", rotation_mode="anchor")
ax.tick_params(axis="x", length=0)
ax.set_ylim(-0.6, 0.3)
ax.set_ylabel("Platelet count (SD per allele)")
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=1.5)

# ------------------------------------------------------------------ D: GTEx eQTL of the deletion
ax = mm_axes(fig, 146, 14, 23, 40)
style_axes(ax, grid=True)
at = G[G.geneSymbol == "ATP13A1"].sort_values("nes")
x = np.linspace(-0.3, 0.3, len(at))
ax.scatter(x, at.nes, s=7, c=DELC, lw=0, zorder=3)
gt = L["gtex"]
ax.scatter([0.45], [gt["whole_blood_atp13a1_nes"]], s=10, facecolors="white", edgecolors=DELC, lw=0.7, zorder=3)
ax.scatter([1.45], [gt["mau2_whole_blood_nes"]], s=10, c=PAL["ink2"], lw=0, zorder=3)   # significant eQTL: filled
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks([0.1, 1.45])
ax.set_xticklabels([gene("ATP13A1"), gene("MAU2")])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.55, 1.9)
ax.set_ylim(-0.3, 0.6)
ax.set_ylabel("Effect of the deletion on RNA (NES)")
panel_letter(fig, ax, "D", dx_mm=-11, dy_mm=1.5)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("10_fig2.py: done")
