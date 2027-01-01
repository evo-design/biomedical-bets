"""Figure 1: bulk ASCL1 rises with adult age, but not within neurons; it tracks glial content and is highest in OPCs.
Reads results/ only; writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/ascl1-aging-cortex/."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.nonparametric.smoothers_lowess import lowess

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
b = pd.read_csv(RES / "bulk_models.tsv", sep="\t")
pts = pd.read_csv(RES / "braincloud_points.tsv", sep="\t")
jm = pd.read_csv(RES / "jeffries_models.tsv", sep="\t").set_index("cls")
jl = pd.read_csv(RES / "jeffries_levels.tsv", sep="\t").set_index("cls")
mc = pd.read_csv(RES / "marker_corr.tsv", sep="\t").set_index("panel")
fr = pd.read_csv(RES / "frohlich_rows.tsv", sep="\t")
ps = pd.read_csv(RES / "psychad_rows.tsv", sep="\t")

fig = new_figure(height_mm=112)

# ---------------- A: BrainCloud lifespan ----------------
ax = mm_axes(fig, 13, 67, 46, 38)
style_axes(ax)
p = pts[pts.age >= 0.2]
ax.scatter(p.age, p.ASCL1, s=3, color=PAL["mid"], lw=0, zorder=2)
lw = lowess(p.ASCL1.values, np.log10(p.age.values), frac=0.5, it=0, return_sorted=True)
ax.plot(10 ** lw[:, 0], lw[:, 1], color=PAL["blue"], lw=1.2, zorder=3)
ax.axvline(25, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xscale("log")
ax.set_xticks([0.3, 1, 3, 10, 30])
ax.set_xticklabels(["0.3", "1", "3", "10", "30"])
ax.set_xlim(0.18, 95)
ax.set_xlabel("Age (years, log scale)")
ax.set_ylabel(f"{gene('ASCL1')} RNA (log2, BrainCloud)")
ax.text(27, ax.get_ylim()[1], "adults", ha="left", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------- B: forest plot of adult age associations ----------------
rows = [("GTEx cortex", "GTEx cortex", "base"), ("GSE11882", "GSE11882 frontal", "base"), ("GSE53890", "GSE53890", "base"),
        ("BrainCloud", "BrainCloud", "base"), ("GSE71620", "GSE71620", "base"),
        ("UKBEC frontal", "UKBEC frontal", "sex+RIN+PMI"), ("UKBEC temporal", "UKBEC temporal", "sex+RIN+PMI"),
        ("UKBEC occipital", "UKBEC occipital", "sex+RIN+PMI")]
mark = {"GTEx cortex": "markers", "GSE11882": "markers", "GSE53890": "markers", "BrainCloud": "quality+markers",
        "GSE71620": "markers", "UKBEC frontal": "quality+markers", "UKBEC temporal": "quality+markers",
        "UKBEC occipital": "quality+markers"}
ax = mm_axes(fig, 88, 67, 38, 38)
style_axes(ax)
ys = []
for i, (ds, lab, model) in enumerate(rows):
    y = len(rows) - i - (0.6 if i >= 3 else 0)
    ys.append(y)
    r = b[(b.dataset == ds) & (b.period == "adult") & (b.model == model) & (b.gene == "ASCL1")].iloc[0]
    rm = b[(b.dataset == ds) & (b.period == "adult") & (b.model == mark[ds]) & (b.gene == "ASCL1")].iloc[0]
    col = PAL["violet"] if i < 3 else PAL["blue"]
    ax.plot([r.ci_lo, r.ci_hi], [y, y], color=col, lw=0.8, zorder=2)
    ax.scatter([r.r], [y], s=14, color=col, zorder=3, lw=0)
    ax.scatter([rm.r], [y], s=12, facecolor="white", edgecolor=col, lw=0.7, zorder=4)
    ax.text(-0.47, y, f"{lab} ({int(r.n)})", ha="right", va="center", fontsize=6)
ax.axvline(0, color=INK, lw=0.5)
ax.set_xlim(-0.45, 0.75)
ax.set_ylim(0.3, len(rows) + 0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel(f"Partial r of {gene('ASCL1')} with adult age")
ax.text(0.73, ys[0] + 0.55, "selection cohorts", ha="right", va="bottom", fontsize=6)
ax.text(0.73, ys[3] + 0.55, "held out", ha="right", va="bottom", fontsize=6)
ax.scatter([-0.40], [ys[0]], s=14, color=PAL["ink2"], lw=0)
ax.text(-0.35, ys[0], "model", va="center", fontsize=6)
ax.scatter([-0.40], [ys[1]], s=12, facecolor="white", edgecolor=PAL["ink2"], lw=0.7)
ax.text(-0.35, ys[1], "+ markers", va="center", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-24)

# ---------------- C: ASCL1 level by nuclear cell class ----------------
order = ["opc", "ast", "inb", "micro", "endo", "ext", "oli"]
names = {"opc": "OPCs", "ast": "Astrocytes", "inb": "Inhibitory neurons", "micro": "Microglia", "endo": "Endothelial",
         "ext": "Excitatory neurons", "oli": "Oligodendrocytes"}
ax = mm_axes(fig, 152, 67, 17, 38)
style_axes(ax)
for i, c in enumerate(order):
    col = PAL["magenta"] if c == "opc" else (PAL["blue"] if c in ("ext", "inb") else PAL["mid"])
    ax.barh(len(order) - i, jl.loc[c, "median_cp10k"], height=0.7, color=col, lw=0)
ax.set_yticks(range(len(order), 0, -1))
ax.set_yticklabels([names[c] for c in order])
ax.set_xlim(0, 0.5)
ax.set_xticks([0, 0.25, 0.5])
ax.set_xticklabels(["0", "0.25", "0.5"])
ax.set_xlabel("Median per 10,000")
panel_letter(fig, ax, "C", dx_mm=-26)

# ---------------- D: within-class age association in three nuclear datasets ----------------
ax = mm_axes(fig, 33, 12, 62, 40)
style_axes(ax)
cats = [("Excitatory neurons", "ext", "Exc_Neurons", "EN_"), ("Inhibitory neurons", "inb", "In_Neurons", "IN_"),
        ("OPCs", "opc", "OPC", "OPC"), ("Astrocytes", "ast", "Astrocytes", "Astro"), ("All nuclei", None, "full_pseudobulk", None)]
off = {"J": 0.22, "F": 0.0, "P": -0.22}
cols = {"J": PAL["ink2"], "F": PAL["red"], "P": PAL["sage"]}  # dataset colors, distinct from the class colors of C and E
la = ps[ps.group == "Late_Adulthood"]
for i, (lab, jc, fc, pc) in enumerate(cats):
    y = len(cats) - i
    if jc is not None:
        ax.scatter([jm.loc[jc, "t"]], [y + off["J"]], s=14, color=cols["J"], lw=0, zorder=3)
    f = fr[(fr.table.isin(["Table S9", "Table S10"])) & (fr.assay == fc)].iloc[0]
    ax.scatter([f.t], [y + off["F"]], s=14, color=cols["F"], lw=0, zorder=3)
    if pc is not None:
        sub = la[la.assay.str.startswith(pc)] if pc.endswith("_") else la[la.assay == pc]
        ax.scatter(sub.t, [y + off["P"]] * len(sub), s=10, color=cols["P"], lw=0, zorder=3)
for x in (-1.96, 1.96):
    ax.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.axvline(0, color=INK, lw=0.5, zorder=1)
ax.set_yticks(range(len(cats), 0, -1))
ax.set_yticklabels([c[0] for c in cats])
ax.set_ylim(0.5, len(cats) + 0.5)
ax.set_xlim(-4.5, 4.5)
ax.set_xlabel(f"t statistic, {gene('ASCL1')} with age within cell class")
for k, lab, yy in [("J", "17 donors", 5.35), ("F", "87 donors", 4.98), ("P", "PsychAD, 60 y or older", 4.61)]:
    ax.scatter([1.0], [yy], s=12, color=cols[k], lw=0)
    ax.text(1.3, yy, lab, va="center", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-31)

# ---------------- E: bulk ASCL1 correlation with marker panels (GSE71620 adults) ----------------
porder = ["astro", "vascular", "opc", "oligo", "micro", "inh", "ex"]
pnames = {"astro": "Astrocyte", "vascular": "Vascular", "opc": "OPC", "oligo": "Oligodendrocyte", "micro": "Microglia",
          "inh": "Inhibitory neuron", "ex": "Excitatory neuron"}
ax = mm_axes(fig, 129, 12, 40, 40)
style_axes(ax)
for i, k in enumerate(porder):
    v = mc.loc[k, "r"]
    col = PAL["magenta"] if k == "opc" else (PAL["blue"] if k in ("ex", "inh") else PAL["mid"])
    ax.barh(len(porder) - i, v, height=0.7, color=col, lw=0)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(porder), 0, -1))
ax.set_yticklabels([pnames[k] + " panel" for k in porder])
ax.set_xlim(-0.6, 0.6)
ax.set_xticks([-0.5, 0, 0.5])
ax.set_xlabel(f"Correlation with bulk {gene('ASCL1')}")
panel_letter(fig, ax, "E", dx_mm=-30)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "ascl1-aging-cortex"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
