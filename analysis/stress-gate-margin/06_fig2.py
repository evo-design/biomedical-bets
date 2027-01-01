#!/usr/bin/env python3
"""Figure 2: the normal states that reach tumour-level ATF4-target scores are mostly cultured, stimulated or sorted
cells; per-gene changes within patients; protein-level comparison in CPTAC.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

from common import FIGS, HERE, ISR10, REPO, RESULTS, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(HERE / "numbers.json"))
ST = pd.read_csv(RESULTS / "states.tsv", sep="\t")
TM = pd.read_csv(RESULTS / "tumour_medians.tsv", sep="\t")
PG = pd.read_csv(RESULTS / "paired_pergene.tsv", sep="\t").pivot(index="project", columns="gene", values="median_log2fc")
BT = pd.read_csv(RESULTS / "paired_by_type.tsv", sep="\t")
CP = pd.read_csv(RESULTS / "cptac.tsv", sep="\t")
KCOL = {"GTEx tissue": PAL["dusty"], "GTEx cultured cells": PAL["violet_mid"], "SRA panel": PAL["sage"]}
C_T = PAL["magenta"]
NAME = {"BLCA": "Bladder", "BRCA": "Breast", "COAD": "Colon", "ESCA": "Esophagus", "HNSC": "Head and neck",
        "KICH": "Kidney, chromophobe", "KIRC": "Kidney, clear cell", "KIRP": "Kidney, papillary", "LIHC": "Liver",
        "LUAD": "Lung, adeno.", "LUSC": "Lung, squamous", "PRAD": "Prostate", "STAD": "Stomach", "THCA": "Thyroid",
        "UCEC": "Endometrium"}
rng = np.random.default_rng(1)
thr = NUM["states"]["half_threshold"]

fig = new_figure(106)

# ------------------------------------------------------------------ (A) all normal states against tumour medians
ax = mm_axes(fig, 30, 63, 48, 38)
style_axes(ax)
strata = [("Carcinoma types", None), ("GTEx tissues", "GTEx tissue"), ("GTEx cultured cells", "GTEx cultured cells"),
          ("Other normal states", "SRA panel")]
for yi, (lab, k) in enumerate(strata):
    if k is None:
        v = TM["tumour_median"].to_numpy()
        ax.scatter(v, yi + rng.uniform(-0.22, 0.22, len(v)), s=8, color=C_T, lw=0, zorder=3)
        continue
    d = ST[ST["kind"] == k]
    ax.scatter(d["median"], yi + rng.uniform(-0.22, 0.22, len(d)), s=8, color=KCOL[k], lw=0, zorder=3)
ax.axvline(thr, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_yticks(range(len(strata)))
ax.set_yticklabels([f"{lab} ({len(TM) if k is None else int((ST['kind'] == k).sum())})" for lab, k in strata])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(strata) - 0.5, -0.6)
ax.set_xlim(0.6, 5.1)
ax.set_xticks([1, 2, 3, 4, 5])
ax.set_xlabel("Median ATF4-target score, log2(TPM + 1)")
panel_letter(fig, ax, "A", dx_mm=-28)

# ------------------------------------------------------------------ (B) the highest-scoring normal states
top = ST.head(16).reset_index(drop=True)
ax = mm_axes(fig, 124, 63, 44, 38)
style_axes(ax)
ax.axvspan(TM["tumour_median"].min(), TM["tumour_median"].max(), color=PAL["magenta_light"], lw=0, zorder=0)
for yi, r in top.iterrows():
    ax.scatter([r["median"]], [yi], s=12, color=KCOL[r["kind"]], lw=0, zorder=3)
ax.axvline(thr, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_yticks(range(len(top)))
ax.set_yticklabels([lab + (" (GTEx)" if s.startswith("GTEx") else "") for lab, s in zip(top["label"], top["state"])])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(top) - 0.5, -0.6)
ax.set_xlim(2.9, 5.1)
ax.set_xticks([3, 3.5, 4, 4.5, 5])
ax.set_xlabel("Median ATF4-target score")
panel_letter(fig, ax, "B", dx_mm=-44)

# ------------------------------------------------------------------ (C) per-gene paired changes
order = BT[BT["score"] == "ISR10"].sort_values("fold", ascending=False)["project"].tolist()
genes = ["TRIB3", "ASNS", "SLC7A11", "CHAC1", "DDIT3", "VEGFA", "PSAT1", "SESN2", "PHGDH", "ATF3"]
assert sorted(genes) == sorted(ISR10)
M = PG.loc[order, genes].to_numpy()
cmap = LinearSegmentedColormap.from_list("div", [PAL["blue"], "#ffffff", PAL["magenta"]])
ax = mm_axes(fig, 30, 14, 40, 36)
im = ax.imshow(M, cmap=cmap, norm=TwoSlopeNorm(vmin=-3, vcenter=0, vmax=3), aspect="auto", interpolation="nearest")
ax.set_xticks(range(len(genes)))
ax.set_xticklabels([gene(g) for g in genes], rotation=90)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([NAME[p] for p in order])
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
cax = mm_axes(fig, 72, 24, 1.6, 16)
cb = fig.colorbar(im, cax=cax, ticks=[-3, 0, 3])
cb.outline.set_linewidth(0.4)
cb.ax.tick_params(length=1.5, width=0.4)
cb.set_label("Median log2 fold", labelpad=1)
panel_letter(fig, ax, "C", dx_mm=-28)

# ------------------------------------------------------------------ (D) protein versus transcript
tx = BT[BT["score"] == "ISR10"].set_index("project")["fold"]
TX = {"LUAD": "LUAD", "LSCC": "LUSC", "UCEC": "UCEC", "COAD": "COAD"}
cn = {"LUAD": "Lung, adeno.", "LSCC": "Lung, squamous", "UCEC": "Endometrium", "OV": "Ovary", "COAD": "Colon",
      "PDAC": "Pancreas"}
ax = mm_axes(fig, 117, 13, 46, 31)
style_axes(ax)
for yi, r in CP.iterrows():
    vals = [r["fold_isr"], 2 ** r["median_d_prolif"]]
    if r["cohort"] in TX:
        vals.append(tx[TX[r["cohort"]]])
    ax.plot([min(vals), max(vals)], [yi, yi], color=PAL["light"], lw=1.2, zorder=1, solid_capstyle="butt")
    ax.scatter([r["fold_isr"]], [yi], s=12, color=C_T, lw=0, zorder=3)
    ax.scatter([2 ** r["median_d_prolif"]], [yi], s=12, color=PAL["blue"], lw=0, zorder=3)
    if r["cohort"] in TX:
        ax.scatter([tx[TX[r["cohort"]]]], [yi], s=12, facecolor="white", edgecolor=C_T, lw=0.8, zorder=4)
    ax.text(26, yi, f"{int(r['n_pairs'])}", ha="left", va="center", fontsize=6)
ax.axvline(1, color=INK, lw=0.5, zorder=0)
ax.axvline(2, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.set_xscale("log", base=2)
ax.set_xlim(0.25, 24)
ax.set_xticks([0.25, 0.5, 1, 2, 4, 8, 16])
ax.set_xticklabels(["1/4", "1/2", "1", "2", "4", "8", "16"])
ax.xaxis.set_minor_locator(plt.NullLocator())
ax.set_yticks(range(len(CP)))
ax.set_yticklabels([cn[c] for c in CP["cohort"]])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(CP) - 0.5, -0.6)
ax.set_xlabel("Tumor / adjacent normal (median fold)")
ax.scatter([], [], s=12, color=C_T, lw=0, label="ATF4-target proteins")
ax.scatter([], [], s=12, color=PAL["blue"], lw=0, label="Proliferation proteins")
ax.scatter([], [], s=12, facecolor="white", edgecolor=C_T, lw=0.8, label="ATF4-target RNA (TCGA)")
ax.legend(loc="lower left", bbox_to_anchor=(-0.5, 1.0), ncol=3, columnspacing=0.8, handletextpad=0.1)
panel_letter(fig, ax, "D", dx_mm=-26, dy_mm=5.0)

audit_text(fig)
FIGS.mkdir(parents=True, exist_ok=True)
save(fig, str(FIGS / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIGS / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
