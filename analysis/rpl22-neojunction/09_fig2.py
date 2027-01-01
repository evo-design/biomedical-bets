#!/usr/bin/env python3
"""Figure 2: read length, not tissue, sets the measured RPL22 NJ share.
Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import polars as pl
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

from rpl import HERE, REPO, RES, SLUG  # noqa: E402

NB = json.load(open(HERE / "numbers.json"))
rd = lambda n: pl.read_csv(RES / n, separator="\t")
NORM, TUM = PAL["blue"], PAL["magenta"]
rng = np.random.default_rng(7)   # jitter only

fig = new_figure(height_mm=112)

# ---------------- A: genomic copies of junction k-mers ----------------
ax = mm_axes(fig, 13, 66, 26, 40)
style_axes(ax)
L = [24, 32, 40, 48]
x = np.arange(len(L))
can = [NB["kmer_copies"][f"canonical_{k}"]["n"] for k in L]
nj = [NB["kmer_copies"][f"NJ_{k}"]["n"] for k in L]
ax.bar(x - 0.2, can, width=0.36, color=PAL["mid"], label="Canonical")
ax.bar(x + 0.2, nj, width=0.36, color=TUM, label="NJ")
ax.plot(x + 0.2, [0.15] * len(L), "_", color=TUM, ms=5, mew=1.2)
ax.set_xticks(x)
ax.set_xticklabels([str(k) for k in L])
ax.set_xlabel("Junction-spanning k-mer (nt)")
ax.set_ylabel("Exact copies elsewhere in hg38")
ax.set_ylim(0, 12)
ax.legend(handles=[Line2D([], [], marker="s", ls="", color=PAL["mid"], ms=4, label="Canonical"),
                   Line2D([], [], marker="_", ls="", color=TUM, ms=5, mew=1.2, label="NJ (none)")],
          loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------- B: pooled share by cohort and read length ----------------
ax = mm_axes(fig, 58, 66, 50, 40)
style_axes(ax)
g76 = rd("gtex_tissue_pooled_2x76.tsv").filter((pl.col("n") >= 10) & ~pl.col("cancer_line"))
tpc = rd("tcga_project_by_readlength.tsv")
gl = NB["gtex_long_reads"]
cats = [("GTEx\n2x76", 100 * g76["pooled_psi"].to_numpy(), NORM, NORM),
        ("GTEx\n2x250", np.array([gl["pct"]]), NORM, "white"),
        ("TCGA\n2x75", 100 * tpc.filter(pl.col("rl_class") == "2x75/2x76")["pooled_psi"].to_numpy(), TUM, TUM),
        ("TCGA\n1x76", 100 * tpc.filter(pl.col("rl_class") == "1x76")["pooled_psi"].to_numpy(), TUM, "white"),
        ("TCGA\n2x48/50", 100 * tpc.filter(pl.col("rl_class") == "2x48/2x50")["pooled_psi"].to_numpy(), TUM, PAL["magenta_light"])]
for i, (lab, v, ec, fc) in enumerate(cats):
    jx = i + (rng.uniform(-0.22, 0.22, len(v)) if len(v) > 1 else np.zeros(1))
    ax.plot(jx, v, "o", ms=2.6, mfc=fc, mec=ec, mew=0.6, ls="")
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=INK, lw=0.6)
ax.set_yscale("log")
ax.set_ylim(0.01, 10)
ax.set_yticks([0.01, 0.1, 1, 10])
ax.set_yticklabels(["0.01", "0.1", "1", "10"])
ax.set_xticks(range(len(cats)))
ax.set_xticklabels([c[0] for c in cats], fontsize=5.5)
ax.set_xlim(-0.6, len(cats) - 0.4)
ax.set_ylabel("Pooled NJ share (%)")
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------- C: SRA pooled share by mate length ----------------
ax = mm_axes(fig, 126, 66, 42, 40)
style_axes(ax)
pb = rd("sra_pooled_by_length.tsv").filter(pl.col("scope") == "test_runs")
bins = ["<=40", "41-55", "56-80", "81-110", ">110"]
labs = ["\u226440", "41\u201355", "56\u201380", "81\u2013110", ">110"]
for cls, col, lab, off in (("PPN", NORM, "Normal", -0.08), ("cancer_or_line", TUM, "Cancer or cell line", 0.08)):
    s = pb.filter(pl.col("cls") == cls)
    v = [100 * s.filter(pl.col("rlbin") == b)["pooled_psi"][0] for b in bins]
    ax.plot(np.arange(len(bins)) + off, v, "-o", color=col, ms=3, lw=0.8, label=lab)
ax.set_yscale("log")
ax.set_ylim(0.01, 10)
ax.set_yticks([0.01, 0.1, 1, 10])
ax.set_yticklabels(["0.01", "0.1", "1", "10"])
ax.set_xticks(range(len(bins)))
ax.set_xticklabels(labs, fontsize=5.5)
ax.set_xlabel("SRA mate length (nt)")
ax.set_ylabel("Pooled NJ share (%)")
ax.legend(loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------------- D: the SRA test, split by mate length ----------------
ax = mm_axes(fig, 13, 12, 44, 38)
style_axes(ax)
st = NB["sra_test"]
parts = [("mate<81", "< 81 nt"), ("mate>=81", "\u2265 81 nt"), ("all", "All")]
for j, (cls, col, off) in enumerate((("PPN", NORM, -0.13), ("cancer_or_line", TUM, 0.13))):
    for i, (pk, _) in enumerate(parts):
        d = st[f"{cls}|{pk}"]
        ax.plot([i + off] * 2, [d["lo"], d["hi"]], color=col, lw=0.8)
        ax.plot(i + off, d["pct"], "o", ms=3.2, color=col)
ax.axhline(1, color=PAL["mid"], lw=0.6, ls=(0, (2, 2)))
ax.set_yscale("log")
ax.set_ylim(0.002, 10)
ax.set_yticks([0.01, 0.1, 1, 10])
ax.set_yticklabels(["0.01", "0.1", "1", "10"])
ax.set_xticks(range(len(parts)))
ax.set_xticklabels([p[1] for p in parts])
ax.set_xlim(-0.5, len(parts) - 0.5)
ax.set_xlabel("SRA mate length")
ax.set_ylabel("Informative runs with NJ \u2265 1% (%)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=NORM, ms=3.2, label="Normal"),
                   Line2D([], [], marker="o", ls="", color=TUM, ms=3.2, label="Cancer or cell line")],
          loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------- E: TCGA tumour vs adjacent normal, matched read length ----------------
ax = mm_axes(fig, 84, 12, 84, 38)
style_axes(ax)
tn = rd("tcga_tumour_vs_normal.tsv").filter(pl.col("scope") == "matched").sort("log2_T_over_N", descending=True)
xs = np.arange(tn.height)
for i, r in enumerate(tn.iter_rows(named=True)):
    col = TUM if not r["includes_parity"] else PAL["violet"]
    lo, hi = max(r["lo95"], -3.5), min(r["hi95"], 3.5)
    ax.plot([i, i], [lo, hi], color=col, lw=0.8)
    if r["hi95"] > 3.5:
        ax.plot(i, 3.5, marker="^", ms=2.6, color=col)
    ax.plot(i, r["log2_T_over_N"], "o", ms=3.2, color=col)
ax.axhline(0, color=PAL["mid"], lw=0.6)
ax.set_xticks(xs)
ax.set_xticklabels(tn["project"].to_list(), rotation=90, fontsize=5.5)
ax.set_xlim(-0.6, tn.height - 0.4)
ax.set_ylim(-3.6, 3.8)
ax.set_ylabel("log2 NJ share, tumor / adjacent normal")
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
