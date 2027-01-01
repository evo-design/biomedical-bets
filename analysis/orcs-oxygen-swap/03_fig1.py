#!/usr/bin/env python3
"""Figure 1: the BioGRID-ORCS record labelled high oxygen carries the authors' low-oxygen results, and the benchmark
built from it rewards the inverted biology.

Reads results/ (step 01) and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to
site/assets/figures/orcs-oxygen-swap/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "orcs-oxygen-swap"
LOW = PAL["magenta"]      # genes the authors call essential at 1% O2
HIGH = PAL["blue"]        # genes the authors call essential at 21% O2
GREY = PAL["mid"]
num = json.loads((HERE / "numbers.json").read_text())

gt = pd.read_csv(RES / "gene_table.tsv", sep="\t")
gl = pd.read_csv(RES / "guide_lfc_gene.tsv", sep="\t", index_col=0)
comp = pd.read_csv(RES / "composition.tsv", sep="\t", dtype={"screen": str})
bench = pd.read_csv(RES / "benchmark_scores.tsv", sep="\t", dtype={"entry": str})

fig = new_figure(height_mm=100)

# ---------------------------------------------------------------- (A) schematic of the swap
ax = mm_axes(fig, 4, 55, 52, 42)
ax.set_xlim(0, 52)
ax.set_ylim(0, 42)
ax.axis("off")


def box(x, y, w, h, text, ec):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6", fc="white", ec=ec, lw=0.9))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6, linespacing=1.15)


ax.text(10.5, 40.5, "Authors' table", ha="center", va="center", fontsize=6.5)
ax.text(42.5, 40.5, "ORCS record", ha="center", va="center", fontsize=6.5)
# list sizes come from numbers.json; the example genes must belong to the list they illustrate
EX21, EX1 = ("GLRX5", "FXN"), ("PEX5", "VHL")
_g = gt[gt.screen == 1145].set_index("gene")
assert _g.loc[list(EX21), "in_jain_21pct_list"].all() and _g.loc[list(EX1), "in_jain_1pct_list"].all()
n21, n1 = num["01_compare"]["jain_n_21pct_list"], num["01_compare"]["jain_n_1pct_list"]
box(1.5, 24, 18, 11, f"Needed at 21% O$_2$\n{n21} genes\n" + gene(EX21[0]) + ", " + gene(EX21[1]), HIGH)
box(1.5, 5, 18, 11, f"Needed at 1% O$_2$\n{n1} genes\n" + gene(EX1[0]) + ", " + gene(EX1[1]), LOW)
box(35.5, 24, 14, 11, "1145\nlabeled\nhigh oxygen", PAL["ink2"])
box(35.5, 5, 14, 11, "1146\nlabeled\nlow oxygen", PAL["ink2"])
for (y0, y1, col) in ((29.5, 10.5, HIGH), (10.5, 29.5, LOW)):
    ax.add_patch(FancyArrowPatch((21.6, y0), (33.6, y1), arrowstyle="-|>", mutation_scale=7, color=col, lw=1.0,
                                 shrinkA=0, shrinkB=0))
panel_letter(fig, ax, "A", dx_mm=-3.5, dy_mm=-3)


# ---------------------------------------------------------------- (B, C) gene-by-gene p-values
def scatter(ax, col, xlabel):
    d = gt[gt.screen == 1145].sort_values(["in_jain_1pct_list", "in_jain_21pct_list"])
    x = -np.log10(d[col].clip(lower=1e-8))
    y = -np.log10(d["orcs_p"].clip(lower=1e-8))
    c = np.where(d["in_jain_1pct_list"], LOW, np.where(d["in_jain_21pct_list"], HIGH, GREY))
    sz = np.where(d["in_jain_1pct_list"] | d["in_jain_21pct_list"], 5, 2)
    ax.scatter(x, y, s=sz, c=c, lw=0, rasterized=True)
    ax.plot([0, 7], [0, 7], ls=(0, (2, 2)), color=PAL["ink2"], lw=0.5)
    ax.set_xlim(-0.2, 7)
    ax.set_ylim(-0.2, 7)
    ax.set_xticks([0, 2, 4, 6])
    ax.set_yticks([0, 2, 4, 6])
    ax.set_xlabel(xlabel)
    ax.set_ylabel("ORCS 1145, −log$_{10}$ p")
    style_axes(ax)


ax = mm_axes(fig, 69, 62, 36, 32)
scatter(ax, "jain_pval_21v1", "Authors' 1% O$_2$ test, −log$_{10}$ p")
panel_letter(fig, ax, "B", dx_mm=-11)
ax = mm_axes(fig, 126, 62, 36, 32)
scatter(ax, "jain_pval_1v21", "Authors' 21% O$_2$ test, −log$_{10}$ p")
panel_letter(fig, ax, "C", dx_mm=-11)
ax.scatter([], [], s=6, c=LOW, lw=0, label="Authors' 1% list")
ax.scatter([], [], s=6, c=HIGH, lw=0, label="Authors' 21% list")
ax.legend(loc="upper left", bbox_to_anchor=(0.1, 1.02), handletextpad=0.1)

# ---------------------------------------------------------------- (D) raw guide counts
ax = mm_axes(fig, 13, 12, 40, 34)
style_axes(ax)
groups = [("1145 hits", gl[gl.orcs_1145_hit], LOW), ("1146 hits", gl[gl.orcs_1146_hit], HIGH),
          ("Other genes", gl[~(gl.orcs_1145_hit | gl.orcs_1146_hit)], GREY)]
rng = np.random.default_rng(0)
for i, (lab, d, col) in enumerate(groups):
    v = d["lfc21v1_median"].to_numpy()
    if lab == "Other genes":
        v = rng.choice(v, 600, replace=False)
    xj = i + rng.uniform(-0.28, 0.28, len(v))
    ax.scatter(xj, v, s=1.6, color=col, lw=0, rasterized=True)
    ax.plot([i - 0.34, i + 0.34], [np.median(d["lfc21v1_median"])] * 2, color=INK, lw=0.8)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(range(3))
ax.set_xticklabels(["1145\nhits", "1146\nhits", "Other\ngenes"])
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(-4, 2.5)
ax.set_ylabel("Guide counts, log$_2$ (21% / 1% O$_2$)")
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- (E) composition of flagged genes
ax = mm_axes(fig, 72, 12, 40, 34)
style_axes(ax)
order = [("BioGRID-ORCS 2.0.19", "1145"), ("AssayBench", "1145"), ("BioGRID-ORCS 2.0.19", "1146"),
         ("AssayBench", "1146")]
labels = ["ORCS\n1145", "Bench\n1145", "ORCS\n1146", "Bench\n1146"]
for i, (src, s) in enumerate(order):
    r = comp[(comp.source == src) & (comp.screen == s)].iloc[0]
    b = 0
    for val, col in ((r.in_authors_1pct_list, LOW), (r.in_authors_21pct_list, HIGH), (r.in_neither_list, GREY)):
        ax.bar(i, val, bottom=b, width=0.65, color=col, lw=0)
        b += val
ax.set_xticks(range(4))
ax.set_xticklabels(labels)
ax.set_xlim(-0.6, 3.6)
ax.set_ylabel("Genes flagged as hits")
ax.set_ylim(0, 230)
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------------------------------------------------------------- (F) benchmark consequence
ax = mm_axes(fig, 130, 12, 36, 34)
style_axes(ax)
w = 0.36
for i, entry in enumerate(["1145", "1146"]):
    for j, (rk, col) in enumerate((("authors_21pct_statistic", HIGH), ("authors_1pct_statistic", LOW))):
        v = bench[(bench.entry == entry) & (bench.ranking == rk)]["hits_in_top100"].iloc[0]
        ax.bar(i + (j - 0.5) * w, max(v, 0.8), width=w * 0.92, color=col, lw=0)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Entry 1145\n(high oxygen)", "Entry 1146\n(low oxygen)"])
ax.set_ylabel("Benchmark hits among\ntop 100 predicted genes")
ax.set_ylim(0, 105)
ax.set_xlim(-0.6, 1.6)
ax.legend(handles=[Patch(color=HIGH, lw=0, label="Ranked by 21% test"), Patch(color=LOW, lw=0, label="Ranked by 1% test")],
          loc="upper center", bbox_to_anchor=(0.5, 1.22), ncol=1)
panel_letter(fig, ax, "F", dx_mm=-12)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote", HERE / "figures" / "fig1.png")
