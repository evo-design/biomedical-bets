"""Figure 1: in OneK1K blood, the 10x pool sets the donor's unspliced fraction, and age estimates follow the model."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
import figstyle as fs  # noqa: E402

R = HERE / "results"
d = pd.read_csv(R / "onek1k_donors.tsv", sep="\t")
pl = pd.read_csv(R / "onek1k_pools.tsv", sep="\t")
gm = pd.read_csv(R / "onek1k_global_models.tsv", sep="\t").set_index("model")
lin = pd.read_csv(R / "onek1k_lineage_models.tsv", sep="\t")
gl = pd.read_csv(R / "onek1k_gene_models.tsv", sep="\t").set_index("model")
P = fs.PAL
N = json.load(open(HERE / "numbers.json"))

fig = fs.new_figure(112)
# ---------------- A: donor unspliced fraction by pool
axA = fs.mm_axes(fig, 12, 66, 88, 40)
order = d.groupby("pool").uf.median().sort_values().index
xpos = {p: i for i, p in enumerate(order)}
rng = np.random.default_rng(0)
x = d.pool.map(xpos).values + rng.uniform(-0.28, 0.28, len(d))
axA.scatter(x, d.uf, s=1.6, color=P["blue"], alpha=0.55, lw=0, zorder=2)
med = d.groupby("pool").uf.median().loc[order]
axA.scatter(np.arange(len(order)), med.values, marker="_", s=14, color=P["ink"], lw=0.8, zorder=3)
axA.set_xlim(-1, len(order))
axA.set_xticks([0, 24, 49, len(order) - 1])
axA.set_xticklabels(["1", "25", "50", str(len(order))])
axA.set_xlabel("10x pool, ordered by median")
axA.set_ylabel("Unspliced share of counts (%)")
fs.style_axes(axA)
fs.panel_letter(fig, axA, "A", dx_mm=-10)

# ---------------- B: pool mean age vs pool mean unspliced fraction
axB = fs.mm_axes(fig, 113, 66, 22, 40)
axB.scatter(pl.age, pl.uf, s=5, color=P["violet_mid"], edgecolor=P["violet"], lw=0.3, zorder=2)
b = np.polyfit(pl.age, pl.uf, 1)
xx = np.array([pl.age.min(), pl.age.max()])
axB.plot(xx, np.polyval(b, xx), color=P["ink2"], lw=0.6)
axB.set_xlabel("Pool mean age (y)")
axB.set_ylabel("Pool mean unspliced (%)")
fs.style_axes(axB)
fs.panel_letter(fig, axB, "B", dx_mm=-9)

# ---------------- C: depth vs unspliced fraction (donors)
axC = fs.mm_axes(fig, 148, 66, 22, 40)
axC.scatter(10 ** d.logdepth / 1000, d.uf, s=1.6, color=P["sage"], alpha=0.6, lw=0)
axC.set_xscale("log")
axC.set_xticks([2, 3, 5])
axC.set_xticklabels(["2", "3", "5"])
axC.minorticks_off()
axC.set_xlabel("Counts per cell (k)")
axC.set_ylabel("Unspliced share (%)")
fs.style_axes(axC)
fs.panel_letter(fig, axC, "C", dx_mm=-9)
axC.set_ylim(axA.get_ylim())

# ---------------- D: age estimate by model
axD = fs.mm_axes(fig, 32, 10, 30, 40)
models = [("unadjusted", "None"), ("depth", "Depth"), ("cell_types", "Cell types"), ("pool", "Pool"),
          ("pool_cell_types", "Pool + cell types"), ("pool_cell_types_depth", "Pool + cell types\n+ depth")]
for i, (m, lab) in enumerate(models):
    r = gm.loc[m]
    c = P["magenta"] if m.startswith("pool") else P["ink2"]
    axD.plot([r.lo, r.hi], [i, i], color=c, lw=0.8)
    axD.scatter([r.beta_pp_per_50y], [i], s=10, color=c, zorder=3)
axD.axvline(0, color=P["mid"], lw=0.5, zorder=0)
axD.set_yticks(range(len(models)))
axD.set_yticklabels([lab for _, lab in models])
axD.invert_yaxis()
axD.set_xlabel("Age effect (% points per 50 y)")
axD.tick_params(axis="y", length=0)
axD.spines["left"].set_visible(False)
fs.style_axes(axD)
fs.panel_letter(fig, axD, "D", dx_mm=-26)

# ---------------- E: per-lineage t without and with pool terms
short = {"central memory CD4-positive, alpha-beta T cell": "CM CD4 T",
         "naive thymus-derived CD4-positive, alpha-beta T cell": "Naive CD4 T",
         "natural killer cell": "NK",
         "effector memory CD8-positive, alpha-beta T cell": "EM CD8 T",
         "naive B cell": "Naive B",
         "effector memory CD4-positive, alpha-beta T cell": "EM CD4 T",
         "naive thymus-derived CD8-positive, alpha-beta T cell": "Naive CD8 T",
         "memory B cell": "Memory B",
         "regulatory T cell": "Treg",
         "transitional stage B cell": "Transitional B",
         "CD14-positive monocyte": "CD14 monocyte",
         "gamma-delta T cell": "γδ T",
         "central memory CD8-positive, alpha-beta T cell": "CM CD8 T",
         "CD4-positive, alpha-beta cytotoxic T cell": "CD4 CTL",
         "CD14-low, CD16-positive monocyte": "CD16 monocyte",
         "mucosal invariant T cell": "MAIT",
         "CD16-negative, CD56-bright natural killer cell, human": "CD56-bright NK"}
lin = lin.sort_values("t_unadjusted").reset_index(drop=True)
axE = fs.mm_axes(fig, 92, 10, 30, 40)
bt = N["lin_bonferroni_t"]  # Bonferroni threshold for 17 cell types (normal quantile), from 02_onek1k.py
for i, r in lin.iterrows():
    axE.plot([r.t_unadjusted, r.t_pool], [i, i], color=P["light"], lw=0.8, zorder=1)
    axE.scatter([r.t_unadjusted], [i], s=7, color=P["ink2"], zorder=2)
    axE.scatter([r.t_pool], [i], s=7, color=P["magenta"], zorder=3)
for v in (-bt, bt):
    axE.axvline(v, color=P["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axE.axvline(0, color=P["mid"], lw=0.5, zorder=0)
axE.set_yticks(range(len(lin)))
axE.set_yticklabels([short[c] for c in lin.cell_type], fontsize=5.5)
axE.set_ylim(len(lin) - 0.4, -0.6)
axE.set_xlabel("Age t statistic")
axE.tick_params(axis="y", length=0)
axE.spines["left"].set_visible(False)
axE.scatter([], [], s=7, color=P["ink2"], label="No pool terms")
axE.scatter([], [], s=7, color=P["magenta"], label="Pool terms")
axE.legend(loc="lower center", bbox_to_anchor=(0.5, 0.99), ncol=2, fontsize=5.5, columnspacing=0.8)
fs.style_axes(axE)
fs.panel_letter(fig, axE, "E", dx_mm=-21)

# ---------------- F: genes with an age association of unspliced share
axF = fs.mm_axes(fig, 141, 10, 29, 40)
gms = [("unadjusted", "None"), ("pool", "Pool"), ("pool_offset", "Pool +\noffset"), ("pool_cell_types", "Pool +\ncell types")]
vals = [gl.loc[m, "fdr05"] for m, _ in gms]
cols = [P["ink2"], P["magenta_light"], P["magenta_light"], P["magenta"]]
axF.bar(range(len(gms)), vals, color=cols, width=0.7)
for i, v in enumerate(vals):
    axF.text(i, v + 15, f"{v:,}", ha="center", va="bottom", fontsize=5.5)
axF.set_xticks(range(len(gms)))
axF.set_xticklabels([lab for _, lab in gms], fontsize=5.5)
axF.set_ylabel("Genes at FDR < 0.05")
axF.set_ylim(0, max(vals) * 1.18)
fs.style_axes(axF)
fs.panel_letter(fig, axF, "F", dx_mm=-9)

fs.audit_text(fig)
out = HERE / "figures" / "fig1"
fs.save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "onek1k-unspliced-pools"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
