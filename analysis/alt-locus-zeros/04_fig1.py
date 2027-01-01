"""Figure 1: genes duplicated on alternate-locus scaffolds vanish from the deposited matrix (reads results/, numbers.json)."""
import json
import shutil
import sys

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
ex = pd.read_csv(RES / "altloci_genes_e76.tsv", sep="\t", index_col=0)
kg = pd.read_csv(RES / "key_genes.tsv", sep="\t").set_index("gene")
allg = pd.read_csv(RES / "genes.tsv", sep="\t", index_col=0)
ALT, OTH, CTL = PAL["magenta"], PAL["mid"], PAL["blue"]

fig = new_figure(height_mm=106)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 1, 58, 56, 44)
ax.set_xlim(0, 56)
ax.set_ylim(0, 44)
ax.axis("off")
ax.plot([3, 53], [30, 30], color=PAL["ink2"], lw=1.2, solid_capstyle="butt")
ax.text(3, 33, "chromosome 6 (primary)", ha="left", va="bottom", fontsize=6)
ax.plot([14, 42], [14, 14], color=PAL["ink2"], lw=1.2, solid_capstyle="butt")
ax.text(14, 10.5, "alternate MHC haplotype", ha="left", va="top", fontsize=6)
for y in (30, 14):
    ax.add_patch(mpatches.Rectangle((24, y - 1.6), 8, 3.2, facecolor=ALT, edgecolor="none"))
ax.text(28, 26.5, "HLA-DRA", ha="center", va="top", fontsize=6, style="italic")
ax.add_patch(mpatches.Rectangle((44, 21.2), 7, 1.6, facecolor=PAL["ink2"], edgecolor="none"))
ax.text(47.5, 24, "read", ha="center", va="bottom", fontsize=6)
for y in (31.8, 15.8):
    ax.annotate("", xy=(30, y), xytext=(44, 22), arrowprops=dict(arrowstyle="-|>", color=ALT, lw=0.6, mutation_scale=5))
ax.text(28, 3, "two equal hits: not unique, not counted", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-3)

# ---------------- B: per-gene totals ----------------
ax = mm_axes(fig, 72, 64, 38, 38)
style_axes(ax)
x, y = np.log10(ex.ncbi + 1), np.log10(ex.deposited + 1)
o = ~ex.alt_copy.astype(bool)
ax.scatter(x[o], y[o], s=1.2, c=OTH, lw=0, alpha=0.5, rasterized=True, label="no alternate copy")
ax.scatter(x[~o], y[~o], s=3, c=ALT, lw=0, alpha=0.9, label="alternate-locus copy")
ax.plot([2.5, 6.5], [2.5, 6.5], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
for g, dx, dy, ha in [("TNF", 0.0, 0.3, "center"), ("HLA-DRA", 0.12, -0.12, "left"), ("CD74", -0.1, 0.1, "right"),
                      ("HLA-A", 0.08, 0.35, "left")]:
    xx, yy = np.log10(allg.loc[g, "ncbi"] + 1), np.log10(allg.loc[g, "deposited"] + 1)
    ax.scatter([xx], [yy], s=10, facecolors="none", edgecolors=PAL["ink"], lw=0.5, zorder=4)
    ax.text(xx + dx, yy + dy, g, ha=ha, va="bottom", fontsize=6, style="italic")
ax.set_xlim(2.5, 6.5)
ax.set_ylim(-0.2, 6.5)
ax.set_xlabel("log10(NCBI counts + 1), 91 biopsies")
ax.set_ylabel("log10(deposited counts + 1)")
ax.legend(loc="upper left", fontsize=5.5, markerscale=2, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, ax, "B", dx_mm=-9, dy_mm=-3)

# ---------------- C: share lost ----------------
ax = mm_axes(fig, 126, 64, 42, 38)
style_axes(ax)
sets = [("genome-wide", N["e76"]["genome_wide"]), ("outside 6p21", N["e76"]["excluding_6p21"]),
        ("Ensembl 85\ndefinition", N["e85"]["genome_wide"])]
for i, (lab, d) in enumerate(sets):
    ax.bar(i - 0.19, d["pct_alt"], width=0.36, color=ALT, lw=0)
    ax.bar(i + 0.19, d["pct_other"], width=0.36, color=OTH, lw=0)
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s[0] for s in sets])
ax.set_ylim(0, 100)
ax.set_ylabel("Genes lost at least 10-fold (%)")
ax.legend(handles=[mpatches.Patch(color=ALT, label="alternate-locus copy"), mpatches.Patch(color=OTH, label="none")],
          loc="upper right", fontsize=5.5, borderaxespad=0.0)
panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=-3)

# ---------------- D: 6p21 sub-bands ----------------
ax = mm_axes(fig, 12, 13, 34, 36)
style_axes(ax)
sb = N["subbands"]
labs = ["6p21.33", "6p21.32", "6p21.1-6p21.31"]
for i, k in enumerate(labs):
    v = sb[k]
    ax.bar(i, 100 * v["lost"] / v["n"], width=0.6, color=ALT if i < 2 else OTH, lw=0)
ax.set_xticks(range(3))
ax.set_xticklabels(["6p21.33", "6p21.32", "6p21.1 to\n6p21.31"])
ax.set_ylim(0, 105)
ax.set_ylabel("Genes lost at least 10-fold (%)")
panel_letter(fig, ax, "D", dx_mm=-9)

# ---------------- E: named genes ----------------
ax = mm_axes(fig, 64, 13, 104, 36)
style_axes(ax)
names = ["TNF", "LTA", "LTB", "HLA-DRA", "HLA-DPA1", "HLA-A", "HLA-C", "HLA-B", "HLA-DRB1", "B2M", "CCL18", "CD74"]
for i, g in enumerate(names):
    d, nn = kg.loc[g, "deposited_total_92"], kg.loc[g, "ncbi_total_91"]
    ax.bar(i - 0.19, np.log10(nn + 1), width=0.36, color=CTL if g == "CD74" else ALT, lw=0)
    ax.bar(i + 0.19, np.log10(d + 1), width=0.36, color=PAL["ink2"], lw=0)
    if d == 0:
        ax.text(i + 0.19, 0.05, "0", ha="center", va="bottom", fontsize=5.5)
ax.set_xticks(range(len(names)))
ax.set_xticklabels(names, style="italic", rotation=30, ha="right", rotation_mode="anchor")
ax.set_ylabel("log10(total counts + 1)")
ax.set_ylim(0, 6)
ax.legend(handles=[mpatches.Patch(color=ALT, label="NCBI recount"), mpatches.Patch(color=PAL["ink2"], label="deposited matrix"),
                   mpatches.Patch(color=CTL, label="NCBI recount, gene without an alternate copy")],
          loc="upper left", fontsize=5.5, ncol=3, borderaxespad=0.0, bbox_to_anchor=(0.0, 1.08))
panel_letter(fig, ax, "E", dx_mm=-9)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
