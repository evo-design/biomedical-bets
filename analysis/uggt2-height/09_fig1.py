#!/usr/bin/env python3
"""Figure 1: UGGT2 truncating variants go with greater height in UK Biobank, and the main allele replicates in MVP.
Reads results/ (including the MVP regional points written by 02_external.py) and numbers.json only; writes
figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from common import RES, HERE, SLUG, GENE_SPAN
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text

N = json.load(open(HERE / "numbers.json"))
pv = pd.read_csv(RES / "plof_variants.tsv", sep="\t")
bur = pd.read_csv(RES / "burden_rows.tsv", sep="\t")
mvp = pd.read_csv(RES / "mvp_region_points.tsv.gz", sep="\t")
A = N["allelic"]
UKB, MVP, FG = PAL["violet"], PAL["blue"], PAL["magenta"]

fig = new_figure(height_mm=100)

# ---------------------------------------------------------------- A: pLoF positions along UGGT2
ax = mm_axes(fig, 12, 66, 102, 26)
L = N["protein_length"]
ax.set_xlim(-15, L + 15)
ax.set_yscale("log")
ax.set_ylim(0.35, 6000)
ax.add_patch(Rectangle((1, 0.42), L, 0.2, color=PAL["mid2"], lw=0))
p = pv   # all pLoF variants; splice-site variants sit at the coding residue next to them (residue_plot)
if p.residue_plot.isna().any():
    raise RuntimeError("pLoF variants without a plotting position")
for r in p.itertuples():
    c = PAL["violet_mid"] if r.BETA > 0 else PAL["mid"]
    if r.variant_id == A["top_variant"]:
        c = UKB
    ax.plot([r.residue_plot, r.residue_plot], [0.7, max(r.AC, 1.0)], color=c, lw=0.7 if c != UKB else 1.2,
            solid_capstyle="butt")
    if "splice" in r.consequence:
        ax.scatter([r.residue_plot], [max(r.AC, 1.0)], s=4, color=c, lw=0, zorder=3)
top = p[p.variant_id == A["top_variant"]].iloc[0]
ax.text(top.residue_plot + 25, top.AC, "p.Arg941Ter", va="center", ha="left")
ax.spines[["top", "right", "bottom"]].set_visible(False)
ax.set_xticks([1, 500, 1000, L])
ax.tick_params(axis="x", length=0, pad=4)
ax.set_yticks([1, 10, 100, 1000])
ax.set_yticklabels(["1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_ylabel("Allele count")
ax.set_xlabel("UGGT2 residue")
ax.legend(handles=[Line2D([], [], color=PAL["violet_mid"], lw=1.2, label="Taller carriers"),
                   Line2D([], [], color=PAL["mid"], lw=1.2, label="Shorter carriers"),
                   Line2D([], [], color=PAL["ink2"], lw=0, marker="o", markersize=2, label="Splice site")],
          loc="upper left", bbox_to_anchor=(0.02, 1.1), ncol=1, fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- B: burden z across traits
ax = mm_axes(fig, 148, 58, 20, 34)
pl = bur[bur.burden_set == "pLoF"].set_index("trait")
tr = [("Standing height", "Height"), ("Standing height, men", "Height, men"),
      ("Standing height, women", "Height, women"), ("Sitting height", "Sitting height"),
      ("Comparative height at age 10", "Height at age 10"), ("Weight", "Weight"),
      ("Weight adjusted for height", "Weight for height"), ("Body mass index", "Body mass index")]
for i, (t, lab) in enumerate(tr):
    core = i < 5
    ax.barh(len(tr) - 1 - i, pl.loc[t, "z_burden"], height=0.65, color=PAL["violet_light"] if core else PAL["mid2"],
            edgecolor=UKB if core else PAL["mid"], linewidth=0.5, zorder=2)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(tr))[::-1])
ax.set_yticklabels([x[1] for x in tr])
ax.set_xlim(0, 6.5)
ax.set_xticks([0, 3, 6])
ax.set_xlabel("pLoF burden z")
style_axes(ax)
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "B", dx_mm=-27)

# ---------------------------------------------------------------- C: UK Biobank allelic split
ax = mm_axes(fig, 34, 12, 26, 34)
rows = [("p.Arg941Ter", A["top_beta"], A["top_ci"], UKB),
        (f"Other {A['n_rest']} pLoF", A["ivw_rest"]["beta"], A["ivw_rest"]["ci"], UKB),
        (f"All {A['n_distinct']} pLoF", A["ivw_all"]["beta"], A["ivw_all"]["ci"], UKB),
        ("Rare synonymous", A["synonymous"]["beta"], A["synonymous"]["ci"], PAL["ink2"])]
for i, (lab, b, ci, c) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.plot(ci, [y, y], color=c, lw=0.9, zorder=2)
    ax.scatter([b], [y], s=14, color=c, zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
ax.set_yticks(range(len(rows))[::-1])
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.05, 0.2)
ax.set_xticks([0, 0.1, 0.2])
ax.set_xticklabels(["0", "0.1", "0.2"])
ax.set_xlabel("Height per allele (SD)")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-30)

# ---------------------------------------------------------------- D: p.Arg941Ter across cohorts
ax = mm_axes(fig, 82, 12, 22, 34)
co = [("UK Biobank", A["top_beta"], A["top_ci"], UKB), ("FinnGen", N["finngen"]["beta"], N["finngen"]["ci"], FG),
      ("MVP", N["mvp"]["beta"], N["mvp"]["ci"], MVP)]
for i, (lab, b, ci, c) in enumerate(co):
    y = len(co) - 1 - i
    ax.plot(ci, [y, y], color=c, lw=0.9, zorder=2)
    ax.scatter([b], [y], s=16, color=c, zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
ax.set_yticks(range(len(co))[::-1])
ax.set_yticklabels([c[0] for c in co])
ax.set_ylim(-0.6, len(co) - 0.4)
ax.set_xlim(-0.05, 0.22)
ax.set_xticks([0, 0.1, 0.2])
ax.set_xticklabels(["0", "0.1", "0.2"])
ax.set_xlabel("Height per allele (SD)")
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-18)

# ---------------------------------------------------------------- E: MVP region
ax = mm_axes(fig, 120, 12, 48, 34)
m = mvp
lp = -np.log10(m.p_value.clip(lower=1e-300))
pos_mb = m.base_pair_location / 1e6
is_top = m.top == 1
assert is_top.sum() == 1
ax.scatter(pos_mb[~is_top], lp[~is_top], s=2, color=PAL["mid"], lw=0, zorder=2, rasterized=False)
ax.scatter(pos_mb[is_top], lp[is_top], s=22, color=MVP, lw=0, zorder=3)
tp = m[is_top].iloc[0]
ax.annotate("p.Arg941Ter", xy=(tp.base_pair_location / 1e6, -np.log10(tp.p_value)), xytext=(95.0, 19.5),
            ha="left", va="bottom", arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.5, shrinkA=1, shrinkB=3))
ax.axhline(-np.log10(5e-8), color=PAL["mid"], lw=0.5, ls="--", zorder=1)
g0, g1 = GENE_SPAN[1] / 1e6, GENE_SPAN[2] / 1e6
ax.add_patch(Rectangle((g0, 23.4), g1 - g0, 1.0, color=PAL["mid2"], lw=0, zorder=1))
ax.text(g1 + 0.05, 23.9, "UGGT2", ha="left", va="center", style="italic")
ax.set_ylim(0, 25)
ax.set_xlim(94.8, 97.06)
ax.set_xticks([95, 96, 97])
ax.set_xlabel("Chromosome 13 (Mb)")
ax.set_ylabel("MVP height −log10 P")
style_axes(ax)
panel_letter(fig, ax, "E", dx_mm=-12)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy2(str(out) + ".png", site / "fig1.png")
print("fig1 written")
