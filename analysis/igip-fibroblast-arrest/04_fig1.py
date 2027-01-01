"""Figure 1: IGIP RNA rises in quiescent and senescent human fibroblasts; the peptide has not been detected.

    python3 analysis/igip-fibroblast-arrest/04_fig1.py

Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

R = A / "results"
N = json.load(open(A / "numbers.json"))
rc = pd.read_csv(R / "rna_contrasts.tsv", sep="\t")
fig = new_figure(height_mm=112)
IG = gene("IGIP")

# ---------------------------------------------------------------- A: 19 fibroblast contrasts and 2 endothelial
ax = mm_axes(fig, 15, 66, 52, 40)
style_axes(ax)
groups = [("Seven\nmodels", (rc.dataset == "GSE130727") & (rc.cls == "fib_sen")),
          ("Five\nstrains", rc.dataset == "GSE63577"),
          ("LF1", (rc.dataset == "GSE268487") & (rc.cls == "fib_sen")),
          ("IMR-90\nvs Q", (rc.dataset == "GSE227766") & (rc.cls == "fib_sen")),
          ("Held-\nout", rc.dataset.isin(["GSE56293", "GSE61130"]) | ((rc.dataset == "GSE19018") & (rc.cls == "fib_sen"))),
          ("Endo-\nthelial", rc.cls == "endo_sen")]
rng = np.random.default_rng(1)
for i, (lab, m) in enumerate(groups):
    v = rc[m].IGIP.values
    x = i + rng.uniform(-0.18, 0.18, len(v))
    col = PAL["sage"] if lab.startswith("Endo") else PAL["blue"]
    ax.scatter(x, v, s=11, color=col, edgecolor=INK, linewidth=0.3, zorder=3)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[0] for g in groups], fontsize=6)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(-0.3, 3.0)
ax.set_ylabel(f"{IG} RNA (log2 change)")
panel_letter(fig, ax, "A", dx_mm=-12)

# ---------------------------------------------------------------- B: growth arrest versus senescence
ax = mm_axes(fig, 83, 66, 34, 40)
style_axes(ax)
r = N["imr90_ribo"]
labs = ["Q vs P", "S vs Q", "Q vs C", "IR vs Q", "Etop vs Q", "Old vs\nyoung"]
vals = [N["lf1"]["q_vs_p"], N["lf1"]["s_vs_q"], r["RNA_quiescent_vs_cycling"], r["RNA_irradiated_vs_quiescent"],
        r["RNA_etoposide_vs_quiescent"], N["old_nonsenescent"]]
x = np.array([0, 1, 2.4, 3.4, 4.4, 5.8])
cols = [PAL["mid"], PAL["blue"], PAL["mid"], PAL["blue"], PAL["blue"], PAL["mid2"]]
ax.bar(x, vals, width=0.7, color=cols, edgecolor=INK, linewidth=0.3)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(x)
ax.set_xticklabels(labs, rotation=60, ha="right", fontsize=6)
ax.set_ylim(-0.4, 2.5)
ax.text(0.5, 2.45, "LF1", ha="center", va="top", fontsize=6)
ax.text(3.4, 2.45, "IMR-90", ha="center", va="top", fontsize=6)
ax.set_ylabel(f"{IG} RNA (log2 change)")
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: IMR-90 replicative senescence stages
ax = mm_axes(fig, 135, 66, 33, 40)
style_axes(ax)
f = N["imr90_stages"]["fpkm"]
st = [1, 2, 3, 4]
ax.plot(st, [f[str(s)] for s in st], color=INK, lw=0.6, zorder=2)
ax.scatter(st, [f[str(s)] for s in st], s=16, color=PAL["blue"],
           edgecolor=INK, linewidth=0.3, zorder=3)
ax.set_xticks(st)
ax.set_xticklabels(["1", "2", "3", "4"])
ax.set_xlim(0.6, 4.4)
ax.set_ylim(0, 2.0)
ax.set_xlabel("IMR-90 stage\n(1 early, 4 senescent)")
ax.set_ylabel(f"{IG} RNA (FPKM)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: reads per library, RNA-seq and ribosome profiling
ax = mm_axes(fig, 15, 12, 44, 38)
style_axes(ax)
fc = pd.read_csv(R / "footprint_counts.tsv", sep="\t")
order = ["C", "Q", "IR", "E"]
names = {"C": "Cycling", "Q": "Quiescent", "IR": "Irradiated", "E": "Etoposide"}
for assay, dx, c, mk in [("RNA", -0.17, PAL["blue"], "o"), ("Ribo", 0.17, PAL["violet_mid"], "s")]:
    s = fc[fc.assay == assay]
    for i, grp in enumerate(order):
        v = s[s.group == grp].IGIP.values
        ax.scatter(i + dx + rng.uniform(-0.06, 0.06, len(v)), v, s=11, marker=mk, color=c, edgecolor=INK,
                   linewidth=0.3, zorder=3)
ax.set_yscale("log")
ax.set_ylim(0.7, 2000)
ax.set_xticks(range(4))
ax.set_xticklabels([names[g] for g in order], fontsize=6)
ax.set_xlim(-0.5, 3.5)
ax.set_ylabel(f"{IG} reads per library")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.2, mfc=PAL["blue"], mec=INK, mew=0.3, label="RNA-seq"),
                   Line2D([], [], marker="s", ls="", ms=3.2, mfc=PAL["violet_mid"], mec=INK, mew=0.3, label="Footprints")],
          loc="center right", fontsize=6, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-12)

# ---------------------------------------------------------------- E: 82 donors, RNA against age
ax = mm_axes(fig, 76, 12, 36, 38)
style_axes(ax)
dp = pd.read_csv(R / "donor_rna_points.tsv", sep="\t")
d = N["donor"]
ax.scatter(dp.age, dp.IGIP_log2cpm, s=8, color=PAL["dusty"], edgecolor=INK, linewidth=0.25, zorder=3)
xx = np.array([dp.age.min(), dp.age.max()])
b = d["slope"] / 10
ax.plot(xx, dp.IGIP_log2cpm.mean() + b * (xx - dp.age.mean()), color=INK, lw=0.7, zorder=4)
ax.set_xlabel("Donor age (years)")
ax.set_ylabel(f"{IG} RNA (log2 CPM)")
panel_letter(fig, ax, "E", dx_mm=-12)

# ---------------------------------------------------------------- F: GTEx median expression by tissue
ax = mm_axes(fig, 145, 12, 23, 38)
style_axes(ax)
gt = pd.read_csv(R / "gtex.tsv", sep="\t")
pick = list(gt.head(5).tissue) + ["Skin - Sun Exposed (Lower leg)", "Cells - Cultured fibroblasts"]
lab = {"Brain - Cerebellar Hemisphere": "Cerebellar hemisphere", "Brain - Cerebellum": "Cerebellum",
       "Brain - Spinal cord (cervical c-1)": "Spinal cord", "Brain - Frontal Cortex (BA9)": "Frontal cortex",
       "Nerve - Tibial": "Tibial nerve", "Skin - Sun Exposed (Lower leg)": "Skin, sun-exposed",
       "Cells - Cultured fibroblasts": "Cultured fibroblasts"}
v = [gt[gt.tissue == t].median_tpm.iloc[0] for t in pick]
yy = np.arange(len(pick))[::-1]
ax.barh(yy, v, height=0.65, color=[PAL["mid2"]] * 5 + [PAL["dusty"], PAL["blue"]], edgecolor=INK, linewidth=0.3)
ax.set_yticks(yy)
ax.set_yticklabels([lab[t] for t in pick], fontsize=6)
ax.set_ylim(-0.6, len(pick) - 0.4)
ax.set_xlim(0, 95)
ax.set_xlabel("GTEx median TPM")
panel_letter(fig, ax, "F", dx_mm=-24)

audit_text(fig)
out = A / "figures" / "fig1"
save(fig, str(out))
site = A.parents[1] / "site" / "assets" / "figures" / A.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
