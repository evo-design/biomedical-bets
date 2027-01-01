#!/usr/bin/env python3
"""Figure 1: TMEM39A knockout suppresses PIGO loss in HAP1 cells, and only PIGO loss.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and site/assets/figures/tmem39a-pigo/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import FULL_W_MM, INK, PAL, audit_text, gene, mm_axes, new_figure, save, style_axes  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())["01_compute"]
HIT, REF, CTRL, LIGHT, INK2 = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["light"], PAL["ink2"]


def letter(fig, x_mm, y_mm, s):
    W, H = fig.get_size_inches() * 25.4
    fig.text(x_mm / W, y_mm / H, s, fontsize=9, fontweight="bold", color=INK, ha="left", va="top")


H_MM = 118
fig = new_figure(H_MM)

# ---------------------------------------------------------------- A: schematic of GPI synthesis
ax = mm_axes(fig, 2, 64, 50, 50)
ax.set_xlim(0, 50)
ax.set_ylim(0, 50)
ax.axis("off")
steps = [(["PIGA"], "first step", REF),
         (["PIGM", "PIGV"], "add the first\ntwo mannoses", CTRL),
         (["PIGO"], "adds phosphoethanolamine\nto the third mannose", HIT),
         (["PIGT"], "transamidase joins\nGPI to the protein", REF)]
ys = [45, 33.5, 22, 10.5]
for (gl, what, col), y in zip(steps, ys):
    ax.add_patch(FancyBboxPatch((4, y - 3.2), 14, 6.4, boxstyle="round,pad=0,rounding_size=1.2", facecolor=col,
                                edgecolor="none", alpha=0.55 if col == CTRL else 0.9))
    ax.text(11, y, ", ".join(gene(g) for g in gl), ha="center", va="center", fontsize=6.5)
    ax.text(20.5, y, what, ha="left", va="center", fontsize=6, linespacing=1.15)
for y0, y1 in zip(ys[:-1], ys[1:]):
    ax.annotate("", xy=(11, y1 + 3.6), xytext=(11, y0 - 3.6),
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6, mutation_scale=6))
# knockout mark beside PIGO
ax.plot([0.4, 3.0], [20.7, 23.3], color=INK, lw=0.9)
ax.plot([0.4, 3.0], [23.3, 20.7], color=INK, lw=0.9)
ax.annotate("", xy=(11, 0.6), xytext=(11, 10.5 - 3.6),
            arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6, mutation_scale=6))
ax.text(20.5, 2.2, "GPI-anchored protein\nat the cell surface", ha="left", va="center", fontsize=6,
        linespacing=1.15)
letter(fig, 1, H_MM - 1, "A")

# ---------------------------------------------------------------- B: TMEM39A across the 222 query screens
prof = pd.read_csv(RES / "tmem39a_profile.tsv", sep="\t")
ax = mm_axes(fig, 69, 68, 50, 44)
style_axes(ax)
sig = prof["fdr"] < 0.05
named = prof["query"].isin(["PIGO", "PIGA", "PIGT", "PTAR1"])
ax.scatter(prof.loc[~named & ~sig, "rank_desc"], prof.loc[~named & ~sig, "qgi"], s=6, facecolor="none",
           edgecolor=CTRL, lw=0.5)
ax.scatter(prof.loc[~named & sig, "rank_desc"], prof.loc[~named & sig, "qgi"], s=6, color=INK2, lw=0)
for q, col, dx, dy, ha in (("PIGO", HIT, 10, -0.03, "left"), ("PIGA", REF, 12, -0.42, "center"),
                           ("PIGT", REF, -12, 0.42, "center"), ("PTAR1", INK2, -8, 0.06, "right")):
    r = prof[prof["query"] == q].iloc[0]
    filled = r["fdr"] < 0.05
    ax.scatter([r["rank_desc"]], [r["qgi"]], s=20, facecolor=col if filled else "white", edgecolor=col, lw=0.9,
               zorder=3)
    ax.annotate(gene(q), (r["rank_desc"], r["qgi"]), xytext=(r["rank_desc"] + dx, r["qgi"] + dy), fontsize=6,
                ha=ha, va="center",
                arrowprops=None if q in ("PIGO", "PTAR1") else dict(arrowstyle="-", color=INK2, lw=0.4,
                                                                     shrinkA=0, shrinkB=2.5))
for yv in (0.3, -0.3):
    ax.axhline(yv, color=INK2, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xlim(-8, 232)
ax.set_ylim(-0.95, 1.3)
ax.set_xlabel("Query screen, ranked by " + gene("TMEM39A") + " score")
ax.set_ylabel(gene("TMEM39A") + " interaction score (qGI)")
letter(fig, 58, H_MM - 1, "B")

# ---------------------------------------------------------------- C: growth of single and double mutants
ax = mm_axes(fig, 140, 68, 29, 44)
style_axes(ax)
smf_t, smf_o = N["s17_pigo_TMEM39A_lib_smf"], N["s17_pigo_query_smf"]
exp_, obs = N["tmem39a_pigo_expected_dmf"], N["s17_pigo_TMEM39A_DMF"]
labels = [gene("TMEM39A"), gene("PIGO"), "Both, expected", "Both, observed"]
vals = [smf_t, smf_o, exp_, obs]
y = np.arange(4)[::-1]
for yi, v, k in zip(y, vals, range(4)):
    if k == 2:
        ax.barh(yi, v, height=0.62, facecolor="white", edgecolor=INK2, lw=0.6)
    else:
        ax.barh(yi, v, height=0.62, color=HIT if k == 3 else CTRL, lw=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(y)
ax.set_yticklabels(labels)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-1.45, 0.35)
ax.set_xticks([-1.0, -0.5, 0.0])
ax.set_xlabel("Growth relative to\nwild type (log2)")
letter(fig, 122, H_MM - 1, "C")

# ---------------------------------------------------------------- D: the GPI screens, with positive controls
gs = pd.read_csv(RES / "gpi_screens_selected_genes.tsv", sep="\t")
ax = mm_axes(fig, 13, 11, 62, 42)
style_axes(ax)
cols = ["PIGO_123_min", "PIGA_330_rich", "PIGT_171_min", "PIGT_403_rich"]
xl = [gene("PIGO"), gene("PIGA"), gene("PIGT"), gene("PIGT") + "\n(second screen)"]
genes = [("TMEM39A", HIT, "o", 0.0), ("PIGM", REF, "s", -0.22), ("PIGV", REF, "^", 0.22), ("PGAP2", REF, "D", 0.11)]
offs = {"TMEM39A": 0.0, "PIGM": -0.24, "PIGV": 0.24, "PGAP2": 0.12}
offs["TMEM39A"] = -0.12
for g, col, mk, _ in genes:
    sub = gs[gs["gene"] == g].set_index("screen").loc[cols]
    for j, (c, r) in enumerate(sub.iterrows()):
        filled = r["fdr"] < 0.05
        ax.scatter([j + offs[g]], [r["qgi"]], s=22 if g == "TMEM39A" else 16, marker=mk,
                   facecolor=col if filled else "white", edgecolor=col, lw=0.9, zorder=3)
for g, col, mk, _ in genes:
    ax.scatter([], [], s=16, marker=mk, facecolor=col, edgecolor=col, lw=0.9, label=gene(g))
ax.axhline(0, color=INK2, lw=0.5, zorder=1)
ax.axhline(0.3, color=INK2, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xticks(range(4))
ax.set_xticklabels(xl)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.5, 3.5)
ax.set_ylim(-0.25, 1.3)
ax.set_ylabel("Interaction score (qGI)")
ax.set_xlabel("Query knockout screen")
ax.legend(loc="upper right", ncol=4, frameon=False, columnspacing=0.8, handletextpad=0.2, borderaxespad=0.0,
          bbox_to_anchor=(1.0, 1.04))
letter(fig, 1, 57, "D")

# ---------------------------------------------------------------- E: no slow-growth artefact
ax = mm_axes(fig, 99, 11, 70, 42)
style_axes(ax)
p = prof.dropna(subset=["query_fitness"])
oth = p[p["query"] != "PIGO"]
ax.scatter(oth.loc[oth["fdr"] >= 0.05, "query_fitness"], oth.loc[oth["fdr"] >= 0.05, "qgi"], s=6,
           facecolor="none", edgecolor=CTRL, lw=0.5)
ax.scatter(oth.loc[oth["fdr"] < 0.05, "query_fitness"], oth.loc[oth["fdr"] < 0.05, "qgi"], s=6, color=INK2, lw=0)
for q, col, dx, dy, ha in (("PIGO", HIT, 0.1, 0.0, "left"), ("PIGT", REF, -0.1, -0.2, "right"),
                           ("PIGA", REF, 0.08, -0.16, "left"), ("PTAR1", INK2, 0.1, 0.0, "left")):
    r = p[p["query"] == q].iloc[0]
    ax.scatter([r["query_fitness"]], [r["qgi"]], s=20, facecolor=col if r["fdr"] < 0.05 else "white",
               edgecolor=col, lw=0.9, zorder=3)
    ax.annotate(gene(q), (r["query_fitness"], r["qgi"]), xytext=(r["query_fitness"] + dx, r["qgi"] + dy),
                fontsize=6, ha=ha, va="center")
ax.axhline(0, color=INK2, lw=0.5, zorder=1)
ax.axvline(N["pigo_query_fitness"], color=INK2, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xlabel("Fitness of the query knockout (log2)")
ax.set_ylabel(gene("TMEM39A") + " interaction score (qGI)")
ax.set_ylim(-0.95, 1.3)
letter(fig, 86, 57, "E")

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "tmem39a-pigo"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
