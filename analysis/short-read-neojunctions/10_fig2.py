#!/usr/bin/env python3
"""Figure 2: consequences for TCGA neojunction calls, and the same short-read loss across junctions whose spanning reads
have exact genomic copies. Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies the PNG to
site/assets/figures/short-read-neojunctions/fig2.png."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from srn import HERE, REPO, RES  # noqa: E402

SHORT, LONG, COPY, FREE = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
N = json.load(open(HERE / "numbers.json"))
PR = pl.read_csv(RES / "tcga_rule1pct_by_project.tsv", separator="\t").filter(pl.col("n") >= 30)
TP = pl.read_csv(RES / "tcga_groups.tsv", separator="\t")
L = pl.read_csv(RES / "junction_loss.tsv", separator="\t")
WG = pl.read_csv(RES / "junction_loss_within_gene.tsv", separator="\t")
rng = np.random.default_rng(11)

fig = new_figure(62)

# ---------------------------------------------------------------- A: per-tumour 1% rule by TCGA project
ax = mm_axes(fig, 12, 12, 34, 42)
cls = ["2x48/2x50", "1x76", "2x75/2x76"]
cols = [SHORT, PAL["mid"], LONG]
for i, (c, col) in enumerate(zip(cls, cols)):
    v = PR.filter(pl.col("rl_class") == c)["pct_rf1"].to_numpy()
    ax.scatter(i + rng.uniform(-0.22, 0.22, len(v)), v, s=6, color=col, lw=0, alpha=0.85, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=0.9, zorder=4)
# SRA runs with at least 100 reads at the copy-free exon 1->2 junction, mates up to 80 nt and from 81 nt
for i, key, col in [(3, "rule1_le80", SHORT), (4, "rule1_ge81", LONG)]:
    ax.scatter([i], [N["dose_summary"][key]["pct"]], s=12, marker="D", color=col, lw=0, zorder=3)
ax.axhline(10, color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)))
ax.set_yscale("symlog", linthresh=1)
ax.set_ylim(0, 80)
ax.set_yticks([0, 1, 10, 50])
ax.set_yticklabels(["0", "1", "10", "50"])
ax.set_xticks(range(5))
ax.set_xticklabels(["2x48/50", "1x76", "2x75/76", "SRA\n≤80 nt", "SRA\n≥81 nt"], fontsize=5.5)
ax.set_xlim(-0.6, 4.6)
ax.set_ylabel("Samples with neojunction ≥1% (%)")
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- B: junction-level scatter (UNC 2x48 vs 1x76)
d = L.filter(pl.col("scored_unc") & pl.col("f48").is_not_null())
ax = mm_axes(fig, 61, 12, 36, 42)
for st, col, mk in [("top_expressed", FREE, "o"), ("ribosomal", COPY, "o")]:
    e = d.filter(pl.col("set").is_in([st] + (["core"] if st == "ribosomal" else [])))
    xj = e["f48"].to_numpy() + rng.uniform(-0.012, 0.012, e.height)
    ax.scatter(xj, e["rel_unc"].to_numpy(), s=3, color=col, lw=0, alpha=0.6, marker=mk, zorder=2,
               label="ribosomal-protein genes" if st == "ribosomal" else "other highly expressed genes")
core = d.filter(pl.col("set") == "core")
lab = {"RPL22_e2_e3": "exon 2→3", "RPL22_e1_e2": "exon 1→2", "RPL22_NJ": "neojunction", "RPL22_e3_e4": "exon 3→4"}
for row in core.filter(pl.col("junction").is_in(list(lab))).iter_rows(named=True):
    ax.scatter([row["f48"]], [row["rel_unc"]], s=14, facecolor="none", edgecolor=PAL["ink"], lw=0.7, zorder=4)
    dx = -0.04 if row["f48"] > 0.5 else 0.04
    ax.text(row["f48"] + dx, row["rel_unc"], lab[row["junction"]], fontsize=5.5, va="center",
            ha="right" if dx < 0 else "left")
ax.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)))
ax.set_yscale("log")
ax.set_ylim(0.05, 500)
ax.set_xlim(-0.06, 1.06)
ax.set_xlabel("48-nt spanning reads with a genomic copy")
ax.set_ylabel("Read loss at 2x48 vs 1x76 (fold)")
ax.legend(loc="upper left", fontsize=5.5, markerscale=1.8)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------------------------------------------------------- C: loss by copy class, both contrasts
ax = mm_axes(fig, 110, 12, 30, 42)
classes = [("none", lambda f: f == 0, FREE), ("<50%", lambda f: (f > 0) & (f < 0.5), PAL["violet_mid"]),
           ("≥50%", lambda f: f >= 0.5, COPY)]
pos = 0
ticks, tlabs = [], []
for tag, fcol, rcol, okc in [("UNC", "f48", "rel_unc", "scored_unc"), ("STAD", "f50", "rel_stad", "scored_stad")]:
    e = L.filter(pl.col(okc) & pl.col(fcol).is_not_null())
    f = e[fcol].to_numpy()
    rv = e[rcol].to_numpy()
    for nm, sel, col in classes:
        v = rv[sel(f)]
        q1, med, q3 = np.quantile(v, [0.25, 0.5, 0.75])
        ax.add_patch(mpatches.Rectangle((pos - 0.35, q1), 0.7, q3 - q1, fc=col, ec=PAL["ink"], lw=0.5, zorder=3))
        ax.plot([pos - 0.35, pos + 0.35], [med, med], color=PAL["ink"], lw=0.9, zorder=4)
        ticks.append(pos)
        tlabs.append(nm)
        pos += 1
    ax.text(pos - 2, 300, "UNC 2x48\nvs 1x76" if tag == "UNC" else "STAD 2x50\nvs 2x75", ha="center", va="top", fontsize=5.5)
    pos += 0.6
ax.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)))
ax.set_yscale("log")
ax.set_ylim(0.3, 300)
ax.set_xticks(ticks)
ax.set_xticklabels(tlabs, fontsize=5.5, rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.7, pos - 0.9)
ax.set_ylabel("Read loss (fold)")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: within-gene comparison
ax = mm_axes(fig, 152, 12, 18, 42)
v = np.sort(WG["log2_diff"].to_numpy())
ax.barh(np.arange(len(v)), 2 ** v - 1, left=1, height=0.8, color=[COPY if x > 0 else FREE for x in v], lw=0)
ax.set_xscale("log")
ax.set_xlim(0.3, 200)
ax.axvline(1, color=PAL["ink2"], lw=0.5)
ax.set_yticks([])
ax.set_ylim(-1, len(v))
ax.set_xlabel("Copy vs\ncopy-free (fold)")
ax.set_ylabel("Genes")
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-6)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "short-read-neojunctions"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
