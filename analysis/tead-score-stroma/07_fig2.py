"""Figure 2: where the score's RNA comes from in the breast atlas, and the bulk score against tumour purity in TCGA.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "tead-score-stroma"
N = json.load(open(HERE / "numbers.json"))
ct = pd.read_csv(RES / "wu_celltype_totals.tsv", sep="\t", index_col=0)
tum = pd.read_csv(RES / "wu_tumour_scores.tsv", sep="\t", index_col=0)
by = pd.read_csv(RES / "tcga_purity_by_type.tsv", sep="\t")
brca = pd.read_csv(RES / "tcga_brca_samples.tsv", sep="\t", index_col=0)
meso = pd.read_csv(RES / "tcga_meso_samples.tsv", sep="\t", index_col=0)

GROUPS = [("Cancer cells", ["Cancer Epithelial"], PAL["blue"]),
          ("Normal epithelium", ["Normal Epithelial"], PAL["sage"]),
          ("Fibroblasts", ["CAFs"], PAL["magenta"]),
          ("Vessel cells", ["Endothelial", "PVL"], PAL["violet_mid"]),
          ("Immune cells", ["B-cells", "Myeloid", "Plasmablasts", "T-cells"], PAL["mid"])]
missing = set(ct.index) - {t for _, ts, _ in GROUPS for t in ts}
if missing:
    raise ValueError(f"cell types not assigned to a group: {missing}")

fig = new_figure(112)

# ------------------------------------------------------------------ A: share of atlas counts by cell group
ax = mm_axes(fig, 25, 64, 58, 40)
style_axes(ax)
bars = [("All RNA", "total"), (gene("CCN1"), "CCN1"), (gene("CCN2"), "CCN2"), (gene("AMOTL2"), "AMOTL2"),
        (gene("ANKRD1"), "ANKRD1"), (gene("ITGA3"), "ITGA3")]
for i, (lab, col) in enumerate(bars):
    left = 0.0
    tot = ct[col].sum()
    for name, types, c in GROUPS:
        w = ct.loc[types, col].sum() / tot
        ax.barh(i, w, left=left, color=c, height=0.66, lw=0, label=name if i == 0 else None)
        left += w
ax.set_yticks(range(len(bars)))
ax.set_yticklabels([lab for lab, _ in bars])
ax.set_ylim(len(bars) - 0.5, -0.5)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
ax.set_xticklabels(["0", "25", "50", "75", "100"])
ax.set_xlabel("Share of counts (%)")
ax.tick_params(axis="y", length=0)
ax.legend(loc="upper left", bbox_to_anchor=(-0.42, -0.2), ncol=3, fontsize=6, columnspacing=0.9)
panel_letter(fig, ax, "A", dx_mm=-23.0)

# ------------------------------------------------------------------ B: per-tumour share from cancer cells
ax = mm_axes(fig, 100, 64, 30, 40)
style_axes(ax)
x = 100 * tum.share_total_umi_cancer_epithelial
y = 100 * tum.share_four_umi_cancer_epithelial
ax.plot([0, 100], [0, 100], color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.scatter(x, y, s=13, color=PAL["blue"], edgecolor="white", lw=0.4, zorder=3)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_yticks([0, 50, 100])
ax.set_xlabel("All RNA from\ncancer cells (%)")
ax.set_ylabel("Score-gene counts from\ncancer cells (%)")
panel_letter(fig, ax, "B", dx_mm=-12.0)

# ------------------------------------------------------------------ C: TCGA breast, score against purity
ax = mm_axes(fig, 144, 64, 26, 40)
style_axes(ax)
ax.scatter(brca.purity, brca.four, s=2.5, color=PAL["magenta"], alpha=0.55, lw=0, rasterized=False)
ax.set_xlim(0, 1.03)
ax.set_ylim(brca.four.min() - 0.3, brca.four.max() + 1.0)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("Tumor purity")
ax.set_ylabel("Bulk score, TCGA breast")
r = N["tcga"]["by_type"]["BRCA"]["rho_four"]
ax.text(0.97, 0.97, f"ρ = {r:.2f}".replace("-", "−"), transform=ax.transAxes, ha="right", va="top", fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-12.0)

# ------------------------------------------------------------------ D: per-type correlation with purity
ax = mm_axes(fig, 14, 13, 104, 28)
style_axes(ax)
b = by.sort_values("rho_four").reset_index(drop=True)
xs = np.arange(len(b))
ax.axhline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.scatter(xs, b.rho_COL1A1, s=9, marker="s", color=PAL["light"], edgecolor=PAL["ink2"], lw=0.4, zorder=2,
           label=gene("COL1A1") + " (fibroblast gene)")
cols = [PAL["magenta"] if t in ("BRCA",) else PAL["violet"] for t in b.cancer_type]
ax.scatter(xs, b.rho_four, s=12, color=cols, zorder=3, label="Four-gene score")
ax.set_xticks(xs)
ax.set_xticklabels(b.cancer_type, rotation=90)
ax.tick_params(axis="x", length=0, labelsize=5.5)
ax.set_xlim(-0.8, len(b) - 0.2)
ax.set_ylim(-0.75, 0.55)
ax.set_ylabel("Spearman ρ with purity")
ax.legend(loc="upper left", fontsize=6, ncol=2, handletextpad=0.2)
panel_letter(fig, ax, "D", dx_mm=-12.0)

# ------------------------------------------------------------------ E: TCGA mesothelioma, NF2/LATS status
ax = mm_axes(fig, 136, 13, 34, 28)
style_axes(ax)
k = meso.dropna(subset=["purity"])
for a, col, lab in [(0, PAL["mid"], "No alteration"), (1, PAL["blue"], gene("NF2") + ", " + gene("LATS1") + ", or " + gene("LATS2") + " altered")]:
    g = k[k.altered == a]
    ax.scatter(g.purity, g.four, s=9, color=col, edgecolor="white", lw=0.3, zorder=3 if a else 2, label=lab)
ax.set_xlim(0, 1.03)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("Tumor purity")
ax.set_ylabel("Bulk score, TCGA\nmesothelioma")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.22), fontsize=6, handletextpad=0.1, ncol=1)
panel_letter(fig, ax, "E", dx_mm=-12.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", SITE / "fig2.png")
print("fig2 written")
