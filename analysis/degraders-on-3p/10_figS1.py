#!/usr/bin/env python3
"""Supplementary Figure S1 for degraders-on-3p."""
import json, os, sys
import numpy as np
import pandas as pd

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401
from figstyle import *  # noqa

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results"
OUT = f"{REPO}/analysis/degraders-on-3p/figures/figS1"

fig = new_figure(height_mm=92)

# A: TCGA per-type CRBN / VHL mRNA difference
bt = pd.read_csv(f"{RES}/tcga_expr_by_type.tsv", sep="\t")
c = bt[bt.gene == "CRBN"].set_index("type").diff_mean_log2.sort_values()
v = bt[(bt.gene == "VHL") & (bt.type != "KIRC")].set_index("type").diff_mean_log2
axA = mm_axes(fig, 12, 56, 50, 30)
style_axes(axA)
xs = np.arange(len(c))
axA.axhline(0, color=PAL["mid"], lw=0.5)
axA.scatter(xs, c.values, s=9, color=PAL["blue"], zorder=3, label="CRBN")
vv = v.reindex(c.index)
axA.scatter(xs, vv.values, s=9, facecolor="white", edgecolor=PAL["violet"], lw=0.7, zorder=3, label="VHL")
axA.set_xticks(xs)
axA.set_xticklabels(c.index, rotation=90, fontsize=5.5)
axA.set_xlim(-0.8, len(c) - 0.2)
axA.set_ylim(-0.85, 0.15)
axA.set_ylabel("mRNA change with 3p loss (log2)")
axA.legend(loc="lower right", handletextpad=0.1, fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-11, dy_mm=3)

# B: CPTAC CRBN protein vs 3p copy ratio (cohort-centered)
lg = pd.read_csv(f"{RES}/cptac_crbn_points.tsv", sep="\t")
x = lg[lg.gene == "CRBN"].dropna(subset=["protein"]).copy()
x["p_c"] = x.protein - x.groupby("cohort").protein.transform("mean")
x["cn_c"] = x.cn3p - x.groupby("cohort").cn3p.transform("mean")
axB = mm_axes(fig, 77, 56, 36, 30)
style_axes(axB)
axB.scatter(x.cn_c, x.p_c, s=2, color=PAL["blue"], alpha=0.5, lw=0, rasterized=True)
b = np.polyfit(x.cn_c, x.p_c, 1)
xx = np.linspace(-0.8, 0.9, 10)
axB.plot(xx, np.polyval(b, xx), color=INK, lw=0.8)
axB.set_xlim(-0.85, 0.95)
axB.set_ylim(-1.6, 1.6)
axB.set_xlabel("3p copy ratio, centered (log2)")
axB.set_ylabel("CRBN protein, centered (log2)")
panel_letter(fig, axB, "B", dx_mm=-11, dy_mm=3)

# C: calibration over expressed 3p genes (TCGA and DepMap)
gt = pd.read_csv(f"{RES}/tcga_3p_gene_effects.tsv", sep="\t")
gd = pd.read_csv(f"{RES}/depmap_3p_gene_effects.tsv", sep="\t")
axC = mm_axes(fig, 128, 56, 41, 30)
style_axes(axC)
bins = np.linspace(-1.2, 0.4, 33)
axC.hist(gt.loss_effect, bins=bins, color=PAL["blue_light"], edgecolor="white", lw=0.3, label="TCGA tumors")
axC.hist(gd.loss_effect, bins=bins, histtype="step", color=PAL["violet"], lw=0.7, label="DepMap lines")
ymax = axC.get_ylim()[1]
for g, yy in [("CRBN", 0.95), ("VHL", 0.8), ("DCAF1", 0.65)]:
    val = float(gt.set_index("gene").loss_effect[g])
    axC.annotate(g, xy=(val, ymax * 0.45), xytext=(-1.15, ymax * yy), fontsize=6, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=0))
axC.set_ylim(0, ymax * 1.12)
axC.set_xlabel("Effect of 3p loss on mRNA (log2)")
axC.set_ylabel("3p genes")
axC.legend(loc="upper right", fontsize=6, handletextpad=0.3)
panel_letter(fig, axC, "C", dx_mm=-11, dy_mm=3)

# D: CRISPR gene effects of degrader E3 receptors
L = pd.read_csv(f"{RES}/depmap_receptor_crispr.tsv", sep="\t", index_col=0)
order = ["VHL", "KEAP1", "DCAF15", "FEM1B", "RNF114", "DCAF11", "CRBN", "DCAF16", "KLHDC2"]
data = [L[f"crispr_{g}"].dropna().values if f"crispr_{g}" in L else np.array([]) for g in order]
axD = mm_axes(fig, 14, 11, 48, 31)
style_axes(axD)
parts = axD.violinplot(data, positions=range(len(order)), widths=0.8, showextrema=False)
for i, pc in enumerate(parts["bodies"]):
    pc.set_facecolor(PAL["magenta_light"] if order[i] in ("CRBN", "VHL") else PAL["light"])
    pc.set_edgecolor(INK)
    pc.set_linewidth(0.4)
    pc.set_alpha(1)
for i, dd in enumerate(data):
    axD.plot([i - 0.2, i + 0.2], [np.median(dd)] * 2, color=INK, lw=0.8)
axD.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
axD.axhline(-0.5, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
axD.set_xticks(range(len(order)))
axD.set_xticklabels(order, rotation=90)
axD.set_ylim(-2.2, 1.0)
axD.set_ylabel("CRISPR gene effect (Chronos)")
panel_letter(fig, axD, "D", dx_mm=-11, dy_mm=0.5)

# E: per-lineage Spearman correlation of ARV-825 viability with CRBN mRNA
bl = pd.read_csv(f"{RES}/prism_by_lineage.tsv", sep="\t").sort_values("rho")
axE = mm_axes(fig, 95, 11, 22, 31)
style_axes(axE)
ys = np.arange(len(bl))
axE.axvline(0, color=PAL["mid"], lw=0.5)
axE.scatter(bl.rho, ys, s=np.clip(bl.n / 3, 4, 40), color=PAL["blue"], edgecolor="white", lw=0.3, zorder=3)
axE.set_yticks(ys)
axE.set_yticklabels(bl.lineage, fontsize=5.5)
axE.set_ylim(len(bl) - 0.4, -0.6)
axE.set_xlim(-0.5, 0.3)
axE.set_xlabel("Spearman rho")
panel_letter(fig, axE, "E", dx_mm=-30, dy_mm=0.5)

# F: ARV-825 viability vs CRBN protein (CCLE), lineage-centered
a = pd.read_csv(f"{RES}/prism_arv825_plot.tsv", sep="\t", index_col=0).dropna(subset=["prot_CRBN", "ARV-825"])
a = a[a.groupby("lineage").lineage.transform("size") >= 2]
a["y"] = a["ARV-825"] - a.groupby("lineage")["ARV-825"].transform("mean")
a["x"] = a.prot_CRBN - a.groupby("lineage").prot_CRBN.transform("mean")
axF = mm_axes(fig, 132, 11, 37, 31)
style_axes(axF)
for st, col in [("intact", PAL["blue"]), ("loss", PAL["magenta"]), ("gain", PAL["mid"]), ("between", PAL["mid"])]:
    m = a.status == st
    axF.scatter(a.x[m], a.y[m], s=4, color=col, alpha=0.7, lw=0, label={"intact": "3p intact", "loss": "3p loss", "gain": "other"}.get(st))
b = np.polyfit(a.x, a.y, 1)
xx = np.linspace(a.x.quantile(0.01), a.x.quantile(0.99), 10)
axF.plot(xx, np.polyval(b, xx), color=INK, lw=0.8)
axF.set_xlabel("CRBN protein, lineage-centered (log2)")
axF.set_ylabel("ARV-825 viability, lineage-centered (log2)")
axF.legend(loc="upper right", fontsize=6, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, axF, "F", dx_mm=-11, dy_mm=0.5)

audit_text(fig)
save(fig, OUT)
json.dump({"figS1F_n_lines": int(len(a)), "figS1A_n_types": int(len(c))}, open(f"{RES}/numbers_figS1.json", "w"), indent=1)
print("saved", OUT, "n F =", len(a))
