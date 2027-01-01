"""Figure 1: BTNL9 in intact human brain vessels, in cultured brain endothelial cells, and in mouse.

Reads results/*.tsv only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.

    python3 analysis/btnl9-cultured-brain-endothelium/05_fig1.py
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SLUG = HERE.name
SITE = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
HUMAN, MOUSE, CTRL = PAL["blue"], PAL["magenta"], PAL["mid"]
BBB_C, PAN_C = PAL["violet"], PAL["sage"]
rng = np.random.default_rng(11)


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def strip(ax, i, vals, color, dx=0.0, s=9):
    vals = np.asarray(vals, float)
    ax.scatter(i + dx + rng.uniform(-0.09, 0.09, len(vals)), vals, s=s, color=color, edgecolor="none", zorder=3)
    ax.plot([i + dx - 0.15, i + dx + 0.15], [np.median(vals)] * 2, color=PAL["ink2"], lw=0.8, zorder=2)


fig = new_figure(height_mm=106)

# ---------------------------------------------------------------- A: proteome, intact vessels versus cultures
smp = rd("proteome_samples.tsv")
groups = [("hBMV", "Human\nvessels"), ("hp", "Primary\nbrain EC"), ("hcib", "HBMEC/\nciβ"), ("hcm", "hCMEC/\nD3"),
          ("huv", "HUVEC")]
axA = mm_axes(fig, 14, 60, 62, 38)
style_axes(axA)
for i, (g, _) in enumerate(groups):
    b = smp[(smp.gene == "BTNL9") & (smp.group == g)].ppm.values
    c = smp[(smp.gene == "ITGA10") & (smp.group == g)].ppm.values
    strip(axA, i, b, HUMAN, dx=-0.18)
    strip(axA, i, c, CTRL, dx=0.18)
axA.axvline(0.5, color=PAL["light"], lw=0.6)
axA.set_xticks(range(len(groups)))
axA.set_xticklabels([g[1] for g in groups])
axA.set_xlim(-0.6, len(groups) - 0.4)
axA.set_ylim(-1, 24)
axA.set_ylabel("Protein (ppm)")
axA.scatter([2.35], [22.3], s=9, color=HUMAN, edgecolor="none")
axA.text(2.5, 22.3, "BTNL9", va="center", fontsize=6)
axA.scatter([3.35], [22.3], s=9, color=CTRL, edgecolor="none")
axA.text(3.5, 22.3, "ITGA10", va="center", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-12)

# ---------------------------------------------------------------- B: share of vessel proteins absent from all cultures
bg = rd("proteome_background.tsv").iloc[0]
pp = rd("proteome_panels.tsv")
rowsB = [("All vessel proteins", int(bg.n_lost_0of12), int(bg.n_bmv_3of3), PAL["mid2"])]
for name, lab, col in [("capillary", "Capillary markers", PAL["dusty"]), ("BBB", "Barrier markers", BBB_C),
                       ("pan_EC", "Pan-endothelial", PAN_C)]:
    d = pp[(pp.panel == name) & pp.in_table & (pp.bmv_detected >= 2)]
    rowsB.append((lab, int(d.lost.astype(bool).sum()), len(d), col))
axB = mm_axes(fig, 112, 60, 50, 38)
style_axes(axB)
n = len(rowsB)
for k, (lab, a, b, col) in enumerate(rowsB):
    y = n - 1 - k
    axB.barh(y, 100 * a / b, height=0.6, color=col, edgecolor="none")
    axB.text(100 * a / b + 1.2, y, f"{a:,} of {b:,}", va="center", fontsize=6)
axB.set_yticks(range(n))
axB.set_yticklabels([r[0] for r in rowsB][::-1])
axB.tick_params(axis="y", length=0)
axB.set_xlim(0, 40)
axB.set_ylim(-0.6, n - 0.4)
axB.set_xlabel("Absent from all 12 cultures (%)")
panel_letter(fig, axB, "B", dx_mm=-35)

# ---------------------------------------------------------------- C: fresh versus cultured RNA, genes expressed fresh
ex = rd("fresh_vs_cultured_expressed.tsv")
fp = rd("fresh_vs_cultured_panels.tsv")
bbb = set(fp[(fp.panel == "BBB") & (fp.expressed == True)].gene)  # noqa: E712
pan = set(fp[(fp.panel == "pan_EC") & (fp.expressed == True)].gene)  # noqa: E712
x = np.log2(ex.fresh + 1)
y = np.log2(ex.HBMEC + 1)
LOST = float(np.log2(rd("fresh_vs_cultured_summary.tsv").lost_fold.iloc[0]))  # log2 of the "lost" fold change
axC = mm_axes(fig, 14, 11, 36, 34)
style_axes(axC)
base = ~ex.gene.isin(bbb | pan | {"BTNL9"})
axC.scatter(x[base], y[base], s=2.5, color=PAL["mid2"], edgecolor="none", zorder=1)
axC.plot([3, 12], [3, 12], color=PAL["ink2"], lw=0.5, zorder=0)
axC.plot([3, 12], [3 - LOST, 12 - LOST], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
for gs, col in [(pan, PAN_C), (bbb, BBB_C)]:
    m = ex.gene.isin(gs)
    axC.scatter(x[m], y[m], s=8, color=col, edgecolor="none", zorder=3)
m = ex.gene == "BTNL9"
axC.scatter(x[m], y[m], s=14, color=HUMAN, edgecolor="none", zorder=4)
axC.text(float(x[m].iloc[0]) + 0.1, float(y[m].iloc[0]) - 0.75, gene("BTNL9"), va="center", fontsize=6)
axC.set_xlim(3, 11.5)
axC.set_ylim(-1.4, max(11.5, float(y.max()) + 0.3))   # top from the data: two cultured values exceed 11.5
axC.set_xticks([4, 6, 8, 10])
axC.set_yticks([0, 2, 4, 6, 8, 10])
axC.set_xlabel("Fresh, log2 (FPKM + 1)")
axC.set_ylabel("Cultured HBMEC, log2 (FPKM + 1)")
for k, (lab, col) in enumerate([("Barrier markers", BBB_C), ("Pan-endothelial", PAN_C)]):
    axC.scatter([7.4], [3.4 - 1.1 * k], s=8, color=col, edgecolor="none")
    axC.text(7.7, 3.4 - 1.1 * k, lab, fontsize=6, va="center")
panel_letter(fig, axC, "C", dx_mm=-12)

# ---------------------------------------------------------------- D: distribution of the change in culture
axD = mm_axes(fig, 62, 11, 34, 34)
style_axes(axD)
bins = np.arange(-9, 9.01, 0.5)
axD.hist(ex.lfc.clip(-8.99, 8.99), bins=bins, color=PAL["mid2"], edgecolor="none")
top = axD.get_ylim()[1] * 1.25
axD.set_ylim(0, top)
v = float(ex.loc[ex.gene == "BTNL9", "lfc"].iloc[0])
axD.axvline(v, color=HUMAN, lw=1.0)
axD.text(v - 0.4, top * 0.95, gene("BTNL9"), ha="right", va="top", fontsize=6)
axD.axvline(-LOST, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
axD.set_xlim(-9, 9)
axD.set_xticks([-8, -4, 0, 4, 8])
axD.set_xlabel("log2 ((cultured + 1) / (fresh + 1))")
axD.set_ylabel("Genes")
panel_letter(fig, axD, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: sorted endothelial cells, human and mouse
wd = rd("walchli_donor_cpm.tsv")
se = rd("sorted_ec_summary.tsv").set_index("gene")
axE = mm_axes(fig, 110, 11, 18, 34)
style_axes(axE)
FLOOR = 0.03
hv = wd[wd.gene == "BTNL9"].cpm.values
strip(axE, 0, hv, HUMAN)
mval = max(float(se.at["BTNL9", "mouse_cpm"]), FLOOR)
axE.plot([0.85, 1.15], [mval, mval], color=MOUSE, lw=1.2)
axE.set_yscale("log")
axE.set_ylim(FLOOR * 0.7, 2000)
axE.set_yticks([0.1, 1, 10, 100, 1000])
axE.set_yticklabels(["0.1", "1", "10", "100", "1,000"])
axE.minorticks_off()
axE.set_xticks([0, 1])
axE.set_xticklabels(["Human", "Mouse"])
axE.set_xlim(-0.6, 1.6)
axE.set_ylabel(f"Sorted EC {gene('BTNL9')} (CPM)")
panel_letter(fig, axE, "E", dx_mm=-13)

# ---------------------------------------------------------------- F: laser-captured microvessel RNA
lcm = rd("lcm_tpm.tsv")
axF = mm_axes(fig, 145, 11, 25, 34)
style_axes(axF)
FL = 0.1
cats = [("human", "microvessel", "Human\nvessel", HUMAN), ("human", "whole brain", "Human\nbrain", CTRL),
        ("mouse", "microvessel", "Mouse\nvessel", MOUSE)]
for i, (sp, ts, _, col) in enumerate(cats):
    vals = np.maximum(lcm[(lcm.species == sp) & (lcm.tissue == ts)].tpm.values, FL)
    strip(axF, i, vals, col, s=8)
axF.set_yscale("log")
axF.set_ylim(FL * 0.7, 200)
axF.set_yticks([FL, 1, 10, 100])
axF.set_yticklabels(["0", "1", "10", "100"])
axF.minorticks_off()
axF.set_xticks(range(3))
axF.set_xticklabels([c[2] for c in cats])
axF.set_xlim(-0.6, 2.6)
axF.set_ylabel(f"{gene('BTNL9')} RNA (TPM)")
panel_letter(fig, axF, "F", dx_mm=-12)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1.pdf, figures/fig1.png and the site copy")
