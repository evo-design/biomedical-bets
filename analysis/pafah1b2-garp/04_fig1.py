#!/usr/bin/env python3
"""Figure 1: PAFAH1B2 loss restores the growth of VPS52-null HAP1 cells, reproducibly and only with GARP queries.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/pafah1b2-garp/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Arc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "pafah1b2-garp"
N = json.loads((HERE / "numbers.json").read_text())["02_analysis"]
MAG, GREY, LIGHT, BLUE = PAL["magenta"], PAL["mid"], PAL["light"], PAL["blue"]

fig = new_figure(height_mm=120)

# ---------------------------------------------------------------- (A) schematic
ax = mm_axes(fig, 2, 63, 52, 50)
ax.set_xlim(0, 52)
ax.set_ylim(0, 50)
ax.set_aspect("equal")
ax.axis("off")
# endosome
ax.add_patch(Circle((9, 34), 6.5, fc=PAL["faint"], ec=PAL["ink2"], lw=0.6))
ax.text(9, 25.3, "Endosome", ha="center", va="top", fontsize=6)
# Golgi stack (trans face toward the left)
for i, r in enumerate((7.5, 9.5, 11.5)):
    ax.add_patch(Arc((50, 36), 2 * r, 2 * r * 1.25, theta1=145, theta2=215, lw=2.2, color=PAL["wheat"]))
ax.text(41, 25.3, "Golgi", ha="center", va="top", fontsize=6)
# vesicles moving from endosome to Golgi
for x in (19, 24.5):
    ax.add_patch(Circle((x, 36), 1.3, fc="white", ec=PAL["ink2"], lw=0.6))
ax.add_patch(FancyArrowPatch((17, 39.5), (33, 39.5), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
# GARP tether on the trans-Golgi face
for k, (dx, dy) in enumerate(((0, 0), (1.6, 1.2), (1.6, -1.2), (3.2, 0))):
    ax.add_patch(Circle((32.2 + dx, 34.5 + dy), 0.95, fc=PAL["sage"], ec="none"))
ax.text(34, 31.4, "GARP", ha="center", va="top", fontsize=6)
ax.text(26, 47, "Endosome-to-Golgi return", ha="center", va="center", fontsize=6)
# PAFAH Ib complex
ax.add_patch(Circle((13, 10), 2.6, fc=MAG, ec="none"))
ax.add_patch(Circle((18.6, 10), 2.6, fc=GREY, ec="none"))
ax.add_patch(Circle((15.8, 14.8), 2.6, fc=PAL["light"], ec=PAL["ink2"], lw=0.5))
ax.text(13, 5.6, gene("PAFAH1B2"), ha="center", va="top", fontsize=5.5)
ax.text(21.5, 5.6, gene("PAFAH1B3"), ha="left", va="top", fontsize=5.5)
ax.text(19.2, 15.5, "LIS1 (" + gene("PAFAH1B1") + ")", ha="left", va="center", fontsize=5.5)
ax.text(31, 9.5, "PAFAH Ib\nphospholipase", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0)

# ---------------------------------------------------------------- (B) fitness of single and double mutants
ax = mm_axes(fig, 74, 70, 38, 44)
style_axes(ax)
rows = []
for q in ("VPS52", "VPS54"):
    rows += [(gene("PAFAH1B2"), N["smf_PAFAH1B2_rich"], GREY, "none"),
             (gene(q), N[f"smf_{q}_rich"], GREY, "none"),
             ("Both, expected", N[f"expected_noGI_pafah1b2_{q}"], "white", PAL["ink2"]),
             ("Both, observed", N[f"dmf_pafah1b2_{q}"], MAG, "none")]
ypos = [0, 1, 2, 3, 4.8, 5.8, 6.8, 7.8]
for (lab, v, fc, ec), y in zip(rows, ypos):
    ax.barh(y, v, height=0.72, color=fc, edgecolor=ec if ec != "none" else fc, lw=0.5)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(ypos)
ax.set_yticklabels([r[0] for r in rows])
ax.invert_yaxis()
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-1.85, 0.35)
ax.set_xticks([-1.5, -1, -0.5, 0])
ax.set_xlabel("Growth relative to wild type (log2)")
for y0, q in ((1.5, "VPS52"), (6.3, "VPS54")):
    ax.text(0.33, y0, gene(q) + " query", ha="right", va="center", fontsize=6, rotation=90)
panel_letter(fig, ax, "B", dx_mm=-30)

# ---------------------------------------------------------------- (C) replicate screens and paralog controls
rep = pd.read_csv(RES / "garp_screens_s4.tsv", sep="\t")
ax = mm_axes(fig, 130, 70, 39, 44)
style_axes(ax)
genes = ["PAFAH1B2", "PAFAH1B3", "PAFAH1B1"]
rng = np.random.default_rng(0)
for i, g in enumerate(genes):
    col = MAG if g == "PAFAH1B2" else GREY
    r52 = rep[(rep.gene == g) & (rep["query"] == "VPS52")]
    r54 = rep[(rep.gene == g) & (rep["query"] == "VPS54")]
    x = i - 0.12 + rng.uniform(-0.08, 0.08, len(r52))
    ax.scatter(x, r52.qgi, s=14, color=col, edgecolor="white", lw=0.3, zorder=3)
    ax.scatter([i + 0.2], r54.qgi, s=14, marker="s", facecolor="white", edgecolor=col, lw=0.8, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xticks(range(3))
ax.set_xticklabels([gene(g) for g in genes])
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(-0.9, 2.0)
ax.set_ylabel("qGI score")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=PAL["ink2"], ms=3.5, label=gene("VPS52") + " screens"),
                   Line2D([], [], marker="s", ls="", mfc="white", mec=PAL["ink2"], ms=3.5,
                          label=gene("VPS54") + " screen")],
          loc="upper right", fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- (D) PAFAH1B2 across all 222 query screens
prof = pd.read_csv(RES / "pafah1b2_profile.tsv", sep="\t")
ax = mm_axes(fig, 13, 11, 66, 44)
style_axes(ax)
oth = prof[~prof.garp]
ax.scatter(oth.query_smf, oth.pafah1b2_qgi, s=7, color=GREY, edgecolor="none", alpha=0.8, zorder=2)
g = prof[prof.garp]
ax.scatter(g.query_smf, g.pafah1b2_qgi, s=18, color=MAG, edgecolor="white", lw=0.3, zorder=3)
for r in g.itertuples():
    ax.annotate(gene(r.query), (r.query_smf, r.pafah1b2_qgi), xytext=(5, 0), textcoords="offset points",
                ha="left", va="center", fontsize=6)
t = prof.loc[prof.pafah1b2_qgi.idxmin()]
ax.annotate(gene(t["query"]), (t.query_smf, t.pafah1b2_qgi), xytext=(5, -2), textcoords="offset points",
            ha="left", va="center", fontsize=6)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xlabel("Fitness of the query knockout (log2)")
ax.set_ylabel(gene("PAFAH1B2") + " qGI score")
ax.set_ylim(-0.75, 1.95)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- (E) specificity among VPS52 suppressors
v = pd.read_csv(RES / "vps52_screen_ranked.tsv", sep="\t")
v = v[(v.qgi > 0) & (v.fdr < 0.05)]
ax = mm_axes(fig, 101, 11, 68, 44)
style_axes(ax)
base = v[(v.gene != "PAFAH1B2") & v.named.isna()]
ax.scatter(base.qgi, base.n_sig_nongarp, s=6, color=GREY, edgecolor="none", alpha=0.7, zorder=2)
nm = v[v.named.notna()]
ax.scatter(nm.qgi, nm.n_sig_nongarp, s=12, color=BLUE, edgecolor="white", lw=0.3, zorder=3)
p = v[v.gene == "PAFAH1B2"].iloc[0]
ax.scatter([p.qgi], [p.n_sig_nongarp], s=20, color=MAG, edgecolor="white", lw=0.3, zorder=4)
ax.annotate(gene("PAFAH1B2"), (p.qgi, p.n_sig_nongarp), xytext=(0, 9), textcoords="offset points",
            ha="center", va="bottom", fontsize=6,
            arrowprops=dict(arrowstyle="-", color=INK, lw=0.5, shrinkA=0, shrinkB=2))
ax.axvline(1.0, ymax=0.8, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xlabel("qGI score with " + gene("VPS52") + " loss")
ax.set_ylabel("Other screens with an interaction")
ax.set_xlim(0, 2.6)
ax.set_ylim(-2, 75)
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=BLUE, ms=3.5, label="Suppressors named in the source paper"),
                   Line2D([], [], marker="o", ls="", color=GREY, ms=3, label="Other positive interactions")],
          loc="upper right", fontsize=6)
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
