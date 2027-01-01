#!/usr/bin/env python3
"""Figure 1: the RAC1 neojunction is made by tumors and cancer cell lines, and rarely by normal tissue, even
where normal tissue includes the RAC1b exon. Reads only results/ tables. Writes figures/fig1.{pdf,png} and copies
the PNG to site/assets/figures/splice-junction-gates/fig1.png."""
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from sjg import HERE, REPO, RES  # noqa: E402

TUM, NOR = PAL["magenta"], PAL["blue"]
org = pd.read_csv(RES / "rac1_organ_matched.tsv", sep="\t")
org = org[org.tumour != "GBM"].reset_index(drop=True)
grp = pd.read_csv(RES / "rac1_by_group.tsv", sep="\t")
pw = pd.read_csv(RES / "power_summary.tsv", sep="\t")
cat = pd.read_csv(RES / "sra_categories.tsv", sep="\t")
cat = cat[cat.target == "RAC1_nj"].set_index("label")

fig = new_figure(118)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 6, 66, 62, 44)
ax.set_xlim(0, 100)
ax.set_ylim(-34, 30)
ax.axis("off")
EX = {"3": (2, 14), "3b": (25, 34), "4": (46, 55), "5": (68, 84), "6": (94, 100)}
for name, (a, b) in EX.items():
    fc = PAL["violet_light"] if name == "3b" else PAL["light"]
    ax.add_patch(mpatches.Rectangle((a, -4), b - a, 8, fc=fc, ec=PAL["ink"], lw=0.5))
    ax.text(31.2 if name == "3b" else (a + b) / 2, 0, name, ha="center", va="center", fontsize=6)
ax.plot([0, 100], [0, 0], color=PAL["ink"], lw=0.4, zorder=0)
d16, a136 = 27.5, 80.5          # internal donor in exon 3b, internal acceptor in exon 5 (schematic positions)


def arc(x0, x1, h, up, **kw):
    t = np.linspace(0, np.pi, 60)
    xs = x0 + (x1 - x0) * (1 - np.cos(t)) / 2
    ys = (4 if up else -4) + (1 if up else -1) * h * np.sin(t)
    ax.plot(xs, ys, **kw)


arc(14, 46, 13, True, color=PAL["mid"], lw=0.8)                       # Rac1: 3 -> 4
arc(14, 25, 7, True, color=PAL["violet"], lw=0.8)                     # RAC1b: 3 -> 3b
arc(34, 46, 7, True, color=PAL["violet"], lw=0.8)                     # RAC1b: 3b -> 4
arc(55, 68, 7, True, color=PAL["mid"], lw=0.8)                        # 4 -> 5
arc(84, 94, 6, True, color=PAL["mid"], lw=0.8)                        # 5 -> 6
arc(d16, 46, 9, False, color=PAL["ink2"], lw=0.7, ls=(0, (2, 1.5)))   # internal donor -> exon 4 (normal)
arc(d16, a136, 22, False, color=TUM, lw=1.4)                          # neojunction
for x in (d16, a136):
    ax.plot([x, x], [-4, 4], color=TUM, lw=1.0)
ax.text(37, 23, "canonical", ha="center", fontsize=6)
ax.text(29.5, 13.5, "RAC1b", ha="center", fontsize=6)
ax.text(25, -11, "normal\npartner", ha="right", va="top", fontsize=6)
ax.text(54, -27.5, "neojunction", ha="center", va="top", fontsize=6)
ax.text(0, 27, gene("RAC1") + " exons", ha="left", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=-3)

# ---------------------------------------------------------------- B, C: organ-matched dumbbells
order = org.sort_values("nj_tumour").reset_index(drop=True)
y = np.arange(len(order))
axb = mm_axes(fig, 86, 66, 34, 46)
axc = mm_axes(fig, 126, 66, 42, 46)
for axx in (axb, axc):
    style_axes(axx)
    axx.set_ylim(-0.7, len(order) - 0.3)
for i, r in order.iterrows():
    axb.plot([r.rac1b_normal, r.rac1b_tumour], [i, i], color=PAL["mid"], lw=0.6, zorder=1)
axb.scatter(order.rac1b_normal, y, s=11, color=NOR, zorder=2, lw=0, label="matched normal")
axb.scatter(order.rac1b_tumour, y, s=11, color=TUM, zorder=3, lw=0, label="tumor")
axb.set_yticks(y)
axb.set_yticklabels(order.tumour)
axb.set_xlim(0, 0.4)
axb.set_xticks([0, 0.2, 0.4])
axb.set_xticklabels(["0", "0.2", "0.4"])
axb.set_xlabel("Exon 3b inclusion")
axb.legend(loc="lower center", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0, bbox_to_anchor=(0.6, 0.985),
           ncol=2, columnspacing=0.8)
panel_letter(fig, axb, "B", dx_mm=-12)
FLOOR = 0.03
sc = 1e4
nn = np.where(order.nj_reads_normal > 0, order.nj_normal * sc, FLOOR)
for i, r in order.iterrows():
    axc.plot([nn[i], r.nj_tumour * sc], [i, i], color=PAL["mid"], lw=0.6, zorder=1)
zero = order.nj_reads_normal.values == 0
axc.scatter(nn[~zero], y[~zero], s=11, color=NOR, zorder=2, lw=0)
axc.scatter(nn[zero], y[zero], s=11, facecolor="white", edgecolor=NOR, zorder=2, lw=0.7)
axc.scatter(order.nj_tumour * sc, y, s=11, color=TUM, zorder=3, lw=0)
axc.set_xscale("log")
axc.set_xlim(FLOOR * 0.7, 40)
axc.set_xticks([FLOOR, 0.1, 1, 10])
axc.set_xticklabels(["0", "0.1", "1", "10"])
axc.set_yticks(y)
axc.set_yticklabels([])
axc.set_xlabel("Neojunction per 10$^4$ " + gene("RAC1") + " mRNAs")
panel_letter(fig, axc, "C", dx_mm=-4)

# ---------------------------------------------------------------- D: neojunction per RAC1b transcript vs inclusion
axd = mm_axes(fig, 13, 12, 38, 40)
style_axes(axd)
FL = 2e-5
for comp, col, mk in [("GTEx", NOR, "o"), ("TCGA", TUM, "o")]:
    gg = grp[(grp.comp == comp) & (grp.group != "all") & (grp.n >= 50)]
    yy = np.where(gg.nj_per_3b > 0, gg.nj_per_3b, FL)
    z = gg.nj_per_3b.values == 0
    axd.scatter(gg.rac1b_index[~z], yy[~z], s=8, color=col, lw=0, alpha=0.9,
                label="tumor types" if comp == "TCGA" else "normal tissues")
    axd.scatter(gg.rac1b_index[z], yy[z], s=8, facecolor="white", edgecolor=col, lw=0.6)
eso = grp[(grp.comp == "GTEx") & (grp.group == "Esophagus - Mucosa")].iloc[0]
axd.annotate("esophageal\nmucosa", (eso.rac1b_index, eso.nj_per_3b), xytext=(0.335, 6e-5),
             fontsize=5.5, ha="center", va="top", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
axd.set_yscale("log")
axd.set_ylim(FL * 0.6, 0.03)
axd.set_yticks([FL, 1e-4, 1e-3, 1e-2])
axd.set_yticklabels(["0", "10$^{-4}$", "10$^{-3}$", "10$^{-2}$"])
axd.set_xlim(-0.01, 0.4)
axd.set_xticks([0, 0.2, 0.4])
axd.set_xticklabels(["0", "0.2", "0.4"])
axd.set_xlabel("Exon 3b inclusion")
axd.set_ylabel("Neojunction per exon 3b mRNA")
axd.legend(loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, axd, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: matched-power observed / expected in GTEx
axe = mm_axes(fig, 76, 12, 30, 40)
style_axes(axe)
rows = [("EGFRvIII", "e1e2", "EGFRvIII"), ("RAC1_nj", "e5e6", "RAC1 neo."), ("d16HER2", "inc", "d16HER2")]
FLO = 1e-4
for i, (tg, h, lab_) in enumerate(rows):
    r = pw[(pw.target == tg) & (pw.host == h)].iloc[0]
    lo = max(r.gtex_oe_lo, FLO)
    pt = max(r.gtex_oe, FLO)
    axe.plot([lo, r.gtex_oe_hi], [i, i], color=PAL["ink2"], lw=0.7)
    col = TUM if tg == "RAC1_nj" else PAL["mid"]
    if r.gtex_oe > 0:
        axe.scatter([pt], [i], s=14, color=col, zorder=3, lw=0)
    else:
        axe.scatter([FLO], [i], s=14, facecolor="white", edgecolor=PAL["ink2"], zorder=3, lw=0.6)
axe.axvline(1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axe.set_xscale("log")
axe.set_xlim(FLO * 0.6, 3)
axe.set_xticks([FLO, 1e-3, 1e-2, 1e-1, 1])
axe.set_xticklabels(["0", "10$^{-3}$", "10$^{-2}$", "10$^{-1}$", "1"])
axe.set_yticks(range(len(rows)))
axe.set_yticklabels(["EGFRvIII", gene("RAC1") + " neo.", "d16HER2"])
axe.set_ylim(-0.6, len(rows) - 0.4)
axe.set_xlabel("GTEx observed / expected")
panel_letter(fig, axe, "E", dx_mm=-15)

# ---------------------------------------------------------------- F: other normal and cancer states
axf = mm_axes(fig, 132, 12, 36, 40)
style_axes(axf)
r_main = pw[(pw.target == "RAC1_nj") & (pw.host == "e5e6")].iloc[0]
F = [("TCGA tumors", r_main.tcga_tumour_pooled, r_main.tcga_tumour_pooled_lo, r_main.tcga_tumour_pooled_hi, TUM),
     ("CCLE lines", *cat.loc["ccle", ["pooled", "pooled_lo", "pooled_hi"]], TUM),
     ("Other non-cancer lines", *cat.loc["cell_line", ["pooled", "pooled_lo", "pooled_hi"]], PAL["violet_mid"]),
     ("Inflamed bowel", *cat.loc["inflamed_gut", ["pooled", "pooled_lo", "pooled_hi"]], NOR),
     ("Fetal tissue", *cat.loc["fetal", ["pooled", "pooled_lo", "pooled_hi"]], NOR),
     ("Primary cell culture", *cat.loc["primary_culture", ["pooled", "pooled_lo", "pooled_hi"]], NOR),
     ("Placenta", *cat.loc["placenta", ["pooled", "pooled_lo", "pooled_hi"]], NOR),
     ("Blood, immune cells", *cat.loc["immune", ["pooled", "pooled_lo", "pooled_hi"]], NOR),
     ("TCGA adjacent normal", r_main.tcga_normal_pooled, r_main.tcga_normal_pooled_lo, r_main.tcga_normal_pooled_hi,
      NOR),
     ("GTEx", r_main.gtex_pooled, r_main.gtex_pooled_lo, r_main.gtex_pooled_hi, NOR)]
for i, (lab_, v, lo, hi, col) in enumerate(F):
    yy = len(F) - 1 - i
    axf.plot([max(lo * sc, 0.03), hi * sc], [yy, yy], color=PAL["ink2"], lw=0.7)
    axf.scatter([v * sc], [yy], s=12, color=col, zorder=3, lw=0)
axf.set_xscale("log")
axf.set_xlim(0.1, 20)
axf.set_xticks([0.1, 1, 10])
axf.set_xticklabels(["0.1", "1", "10"])
axf.set_yticks(range(len(F)))
axf.set_yticklabels([f[0] for f in F][::-1])
axf.set_ylim(-0.6, len(F) - 0.4)
axf.set_xlabel("Neojunction per 10$^4$ " + gene("RAC1") + " mRNAs")
panel_letter(fig, axf, "F", dx_mm=-30)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "splice-junction-gates"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
