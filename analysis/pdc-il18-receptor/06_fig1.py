"""Figure 1: IL-18 receptor genes in human and mouse plasmacytoid DCs. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, FIG, RES, SITE  # noqa: E402

N = json.loads((AN / "numbers.json").read_text())
B = pd.read_csv(RES / "bulk_long.tsv", sep="\t")
H = pd.read_csv(RES / "hao_celltype.tsv", sep="\t")
C = pd.read_csv(RES / "cellxgene_long.tsv", sep="\t")
HD = pd.read_csv(RES / "hao_donor.tsv", sep="\t")
ALL = pd.concat([B, H, C], ignore_index=True)
HUM, MOU, REF = PAL["blue"], PAL["magenta"], PAL["ink2"]

fig = new_figure(height_mm=96)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 3, 54, 44, 38)
ax.set_xlim(0, 44)
ax.set_ylim(0, 38)
ax.axis("off")
for x0, label, has_alpha in [(1, "Human pDC", True), (23, "Mouse pDC", False)]:
    ax.add_patch(mpatches.FancyBboxPatch((x0, 2), 20, 9, boxstyle="round,pad=0,rounding_size=3", fc=PAL["faint"], ec=PAL["mid"], lw=0.6))
    ax.plot([x0, x0 + 20], [11, 11], color=PAL["ink2"], lw=0.8)
    ax.text(x0 + 10, 5.5, label, ha="center", va="center", fontsize=6)
    # beta chain (IL18RAP): low RNA in pDCs of both species, drawn pale
    ax.add_patch(mpatches.FancyBboxPatch((x0 + 11.2, 11), 2.4, 11, boxstyle="round,pad=0,rounding_size=0.8", fc=PAL["light"],
                                         ec=PAL["mid"], lw=0.5))
    if has_alpha:
        ax.add_patch(mpatches.FancyBboxPatch((x0 + 7.4, 11), 2.4, 13, boxstyle="round,pad=0,rounding_size=0.8", fc=HUM, ec="none"))
        ax.add_patch(mpatches.Circle((x0 + 9.6, 27.5), 2.2, fc=PAL["sage"], ec="none"))
    else:
        ax.add_patch(mpatches.FancyBboxPatch((x0 + 7.4, 11), 2.4, 13, boxstyle="round,pad=0,rounding_size=0.8", fc="none",
                                             ec=MOU, lw=0.6, ls=(0, (2, 1.5))))
        ax.add_patch(mpatches.Circle((x0 + 9.6, 32), 2.2, fc=PAL["sage"], ec="none"))
ax.text(1 + 12.6, 27.5, "IL-18", ha="left", va="center", fontsize=6)
ax.text(1 + 7.0, 17.5, "\u03b1", ha="right", va="center", fontsize=6)
ax.text(1 + 14.0, 17.5, "\u03b2", ha="left", va="center", fontsize=6)
ax.text(23 + 7.0, 17.5, "\u03b1", ha="right", va="center", fontsize=6)
ax.text(23 + 14.0, 17.5, "\u03b2", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-2.5, dy_mm=-1.5)

# ---------------- B: Haemopedia, matched cell types ----------------
ax = mm_axes(fig, 76, 57, 38, 33)
style_axes(ax)
ORDER = ["NK", "pDC", "myDC", "Mono", "Neut", "Eo", "NveB", "CD4T", "CD8T"]
pairs = [(k, N["haemopedia_pairs"][k]) for k in ORDER]
labels = {"NK": "NK cell", "pDC": "pDC", "myDC": "cDC2", "Mono": "Classical monocyte", "Neut": "Neutrophil", "Eo": "Eosinophil",
          "NveB": "Naive B cell", "CD4T": "CD4 T cell", "CD8T": "CD8 T cell"}
for i, (k, v) in enumerate(pairs):
    y = len(pairs) - 1 - i
    ax.plot([v["human_rank"], v["mouse_rank"]], [y, y], color=PAL["mid"], lw=0.8, zorder=1)
    ax.scatter([v["human_rank"]], [y], s=14, color=HUM, zorder=3, lw=0)
    ax.scatter([v["mouse_rank"]], [y], s=14, color=MOU, zorder=3, lw=0)
    if k == "pDC":
        ax.axhspan(y - 0.45, y + 0.45, color=PAL["faint"], zorder=0, lw=0)
ax.set_yticks(range(len(pairs)))
ax.set_yticklabels([labels[k] for k, _ in pairs][::-1])
ax.set_xlim(0.2, 1.02)
ax.set_ylim(-0.6, len(pairs) - 0.4)
ax.set_xlabel(f"{gene('IL18R1')} percentile rank")
ax.tick_params(axis="y", length=0)
ax.scatter([], [], s=14, color=HUM, lw=0, label="Human")
ax.scatter([], [], s=14, color=MOU, lw=0, label="Mouse")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, handletextpad=0.1, columnspacing=0.8, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-24)

# ---------------- C: Hao, per donor ----------------
ax = mm_axes(fig, 130, 57, 38, 33)
style_axes(ax)
cols = [("IL18R1", "pDC"), ("IL18R1", "NK"), ("IL18RAP", "pDC"), ("IL18RAP", "NK")]
donors = sorted(HD.donor.unique())
for d in donors:
    ys = [HD[(HD.gene == g) & (HD.celltype == c) & (HD.donor == d)].cpm.iloc[0] for g, c in cols]
    ax.plot([0, 1], ys[:2], color=PAL["mid"], lw=0.5, zorder=1)
    ax.plot([2, 3], ys[2:], color=PAL["mid"], lw=0.5, zorder=1)
    ax.scatter(range(4), ys, s=7, color=[HUM, REF, HUM, REF], lw=0, zorder=3)
ax.set_xticks(range(4))
ax.set_xticklabels(["pDC", "NK", "pDC", "NK"])
ax.set_xlim(-0.5, 3.5)
ax.set_ylim(0, 112)
ax.set_ylabel("CPM per donor")
ax.text(0.5, 111, gene("IL18R1"), ha="center", va="top", fontsize=6)
ax.text(2.5, 111, gene("IL18RAP"), ha="center", va="top", fontsize=6)
ax.tick_params(axis="x", length=0)
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D, E: per-dataset ranks in pDCs ----------------
ROWS = [("human", "HPA blood atlas", "plasmacytoid DC", "NK-cell", "HPA blood atlas"),
        ("human", "Monaco sorted RNA-seq", "plasmacytoid DC", "NK-cell", "Monaco et al."),
        ("human", "Haemopedia human RNA-seq", "pDC", "NK", "Haemopedia (human)"),
        ("human", "Hao PBMC 3' scRNA-seq", "pDC", "NK", "Hao et al. (scRNA)"),
        ("human", "AIDA scRNA-seq", "pDC", None, "AIDA (scRNA)"),
        ("human", "OneK1K scRNA-seq", "pDC", None, "OneK1K (scRNA)"),
        ("mouse", "ImmGen ULI RNA-seq", ["DC.pDC.Sp"], "NK.27-11b+.Sp", "ImmGen ULI"),
        ("mouse", "ImmGen MNP RNA-seq", None, "DC.mig.11bp.LuLN", "ImmGen MNP"),
        ("mouse", "ImmGen microarray", None, "NK.Sp", "ImmGen microarray"),
        ("mouse", "Haemopedia mouse RNA-seq", ["pDC"], "NK", "Haemopedia (mouse)")]


def rank_panel(ax, hgene, mgene, letter, show_labels):
    style_axes(ax)
    n = len(ROWS)
    for i, (sp, ds, pdc, ref, lab) in enumerate(ROWS):
        y = n - 1 - i + (0.6 if sp == "human" else 0)
        g = hgene if sp == "human" else mgene
        if pdc is None:
            pdc = sorted(ALL[(ALL.dataset == ds) & ALL.celltype.str.startswith("DC.pDC")].celltype.unique())
        if isinstance(pdc, str):
            pdc = [pdc]
        vals = [ALL[(ALL.dataset == ds) & (ALL.celltype == p) & (ALL.gene == g)].pct_rank.iloc[0] for p in pdc]
        ax.scatter(vals, [y] * len(vals), s=13, color=HUM if sp == "human" else MOU, lw=0, zorder=3, alpha=0.9)
        if ref is not None:
            rv = ALL[(ALL.dataset == ds) & (ALL.celltype == ref) & (ALL.gene == g)].pct_rank.iloc[0]
            mk = "^" if ref.startswith("DC.mig") else "o"
            ax.scatter([rv], [y], s=13, facecolor="white", edgecolor=REF, lw=0.6, marker=mk, zorder=2)
        if show_labels:
            ax.text(-0.03, y, lab, ha="right", va="center", fontsize=6, transform=ax.get_yaxis_transform())
    ax.axvline(0.5, color=PAL["light"], lw=0.6, zorder=0)
    ax.set_xlim(0, 1.02)
    ax.set_ylim(-0.6, n - 0.4 + 0.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(f"{gene(hgene)} / {gene(mgene)} percentile rank")
    ax.axhline(3.8, color=PAL["mid"], lw=0.4, ls=(0, (2, 2)))
    panel_letter(fig, ax, letter, dx_mm=-30 if show_labels else -4)
    return ax


ax = mm_axes(fig, 36, 10, 60, 36)
rank_panel(ax, "IL18R1", "Il18r1", "D", True)
ax.scatter([], [], s=13, color=HUM, lw=0, label="Human pDC")
ax.scatter([], [], s=13, color=MOU, lw=0, label="Mouse pDC")
ax.scatter([], [], s=13, facecolor="white", edgecolor=REF, lw=0.6, label="NK cell, same dataset")
ax.scatter([], [], s=13, facecolor="white", edgecolor=REF, lw=0.6, marker="^", label="Migratory cDC2, same dataset")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=6, handletextpad=0.2, labelspacing=0.3)
ax2 = mm_axes(fig, 108, 10, 60, 36)
rank_panel(ax2, "IL18RAP", "Il18rap", "E", False)

audit_text(fig)
out = FIG / "fig1"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig1.png")
print("wrote", out)
