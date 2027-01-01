#!/usr/bin/env python3
"""Figure 1: ATF4-target expression in carcinomas is a median 1.3-fold above matched normal tissue.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIGS, GENESETS, HERE, REPO, RESULTS, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(HERE / "numbers.json"))
BT = pd.read_csv(RESULTS / "paired_by_type.tsv", sep="\t")
PP = pd.read_csv(RESULTS / "paired_pairs.tsv", sep="\t")
REF = pd.read_csv(RESULTS / "references.tsv", sep="\t")
NAME = {"BLCA": "Bladder", "BRCA": "Breast", "COAD": "Colon", "ESCA": "Esophagus", "HNSC": "Head and neck",
        "KICH": "Kidney, chromophobe", "KIRC": "Kidney, clear cell", "KIRP": "Kidney, papillary", "LIHC": "Liver",
        "LUAD": "Lung, adeno.", "LUSC": "Lung, squamous", "PRAD": "Prostate", "STAD": "Stomach", "THCA": "Thyroid",
        "UCEC": "Endometrium"}
C_PT, C_MED, C_CTRL = PAL["mid"], PAL["magenta"], PAL["blue"]
rng = np.random.default_rng(0)


def logx(ax, lo, hi, ticks):
    ax.set_xscale("log", base=2)
    ax.set_xlim(lo, hi)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.xaxis.set_minor_locator(plt.NullLocator())


fig = new_figure(104)

# ------------------------------------------------------------------ (A) schematic of a stress-gated payload
ax = mm_axes(fig, 3, 50, 34, 47)
ax.set_xlim(0, 10)
ax.set_ylim(0, 14)
ax.axis("off")
# cassette: ATF4-responsive element driving a payload
ax.add_patch(plt.Rectangle((0.3, 11.6), 3.4, 1.5, fc=PAL["magenta_light"], ec=INK, lw=0.5))
ax.add_patch(plt.Rectangle((4.6, 11.6), 4.6, 1.5, fc=PAL["blue_light"], ec=INK, lw=0.5))
ax.annotate("", xy=(4.5, 12.35), xytext=(3.75, 12.35), arrowprops=dict(arrowstyle="-|>", lw=0.5, color=INK,
                                                                     mutation_scale=5))
ax.text(2.0, 12.35, "ATF4 site", ha="center", va="center", fontsize=6)
ax.text(6.9, 12.35, "payload", ha="center", va="center", fontsize=6)
ax.text(0.3, 10.4, "ATF4 activity switches the payload on", ha="left", va="center", fontsize=6)
# response curves: graded and steep gates, with normal and tumour inputs 1.3-fold apart
ia = mm_axes(fig, 9, 55, 26, 25)
style_axes(ia)
x = np.linspace(0, 2.4, 200)
ia.plot(x, x / 2.4, color=PAL["ink2"], lw=0.8, label="graded")
steep = x ** 8 / (x ** 8 + 1.38 ** 8)
ia.plot(x, steep, color=PAL["blue"], lw=0.8, label="steep")
xn, xt = 1.2, 1.2 * NUM["paired"]["median_fold"]
for xv, c in ((xn, PAL["sage"]), (xt, PAL["magenta"])):
    ia.axvline(xv, color=c, lw=0.6, ls=(0, (2, 1.5)))
ia.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.04), handlelength=0.8, labelspacing=0.15)
ia.set_xlim(0, 2.4)
ia.set_ylim(0, 1.08)
ia.set_xticks([xn, xt])
ia.set_xticklabels(["N", "T"])
ia.set_yticks([])
ia.set_xlabel("ATF4 activity")
ia.set_ylabel("Payload")
panel_letter(fig, ia, "A", dx_mm=-8, dy_mm=21)

# ------------------------------------------------------------------ (B) paired tumour / adjacent normal fold per type
b = BT[BT["score"] == "ISR10"].sort_values("fold", ascending=False).reset_index(drop=True)
order = b["project"].tolist()
y = np.arange(len(order))
ax = mm_axes(fig, 65, 52, 52, 45)
style_axes(ax)
for yi, P in enumerate(order):
    d = 2 ** PP.loc[PP["project"] == P, "d_ISR10"].to_numpy()
    ax.scatter(d, yi + rng.uniform(-0.28, 0.28, len(d)), s=1.6, color=C_PT, lw=0, zorder=2, rasterized=False)
    m = b.loc[b["project"] == P, "fold"].iloc[0]
    ax.plot([m, m], [yi - 0.38, yi + 0.38], color=C_MED, lw=1.4, zorder=3, solid_capstyle="butt")
ax.axvline(1, color=INK, lw=0.5, zorder=1)
ax.axvline(2, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
logx(ax, 1 / 8, 16, [1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8, 16])
ax.set_xticklabels(["1/8", "1/4", "1/2", "1", "2", "4", "8", "16"])
ax.set_yticks(y)
ax.set_yticklabels([f"{NAME[P]} ({n})" for P, n in zip(order, b["n_pairs"])])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(order) - 0.5, -0.6)
ax.set_xlabel("Tumor / adjacent normal, ATF4-target score (fold)")
panel_letter(fig, ax, "B", dx_mm=-27)

# ------------------------------------------------------------------ (C) same pairs: proliferation control
pr = BT[BT["score"] == "PROLIF"].set_index("project")
ax = mm_axes(fig, 124, 52, 44, 45)
style_axes(ax)
for yi, P in enumerate(order):
    fa, fp = b.loc[b["project"] == P, "fold"].iloc[0], pr.at[P, "fold"]
    ax.plot([fa, fp], [yi, yi], color=PAL["light"], lw=1.2, zorder=1, solid_capstyle="butt")
    ax.scatter([fa], [yi], s=12, color=C_MED, lw=0, zorder=3)
    ax.scatter([fp], [yi], s=12, color=C_CTRL, lw=0, zorder=3)
ax.axvline(1, color=INK, lw=0.5, zorder=0)
ax.axvline(2, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=0)
logx(ax, 0.5, 16, [0.5, 1, 2, 4, 8, 16])
ax.set_yticks(y)
ax.set_yticklabels([])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(order) - 0.5, -0.6)
ax.set_xlabel("Median fold, same pairs")
ax.scatter([], [], s=12, color=C_MED, lw=0, label="ATF4 targets")
ax.scatter([], [], s=12, color=C_CTRL, lw=0, label="Proliferation")
ax.legend(loc="lower right", bbox_to_anchor=(1.02, -0.02), handletextpad=0.1)
panel_letter(fig, ax, "C", dx_mm=-5)

# ------------------------------------------------------------------ (D) other gene sets
rows = [("ISR10", "Ten ATF4 targets"), ("ISR10_noATF3", "Nine, without ATF3")]
rows += [(k, f"{GENESETS[k]} ({NUM['genesets'][k]['n_genes']})") for k in GENESETS]
ax = mm_axes(fig, 37, 11, 44, 29)
style_axes(ax)
for yi, (k, lab) in enumerate(rows):
    f = BT.loc[BT["score"] == k, "fold"].to_numpy()
    ax.scatter(f, yi + rng.uniform(-0.2, 0.2, len(f)), s=5, color=C_PT, lw=0, zorder=2)
    m = float(np.median(f))
    ax.plot([m, m], [yi - 0.36, yi + 0.36], color=C_MED, lw=1.4, zorder=3, solid_capstyle="butt")
ax.axvline(1, color=INK, lw=0.5, zorder=1)
ax.axvline(2, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
logx(ax, 0.5, 4, [0.5, 1, 2, 4])
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([lab for _, lab in rows])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(rows) - 0.5, -0.6)
ax.set_xlabel("Paired fold per tumor type")
panel_letter(fig, ax, "D", dx_mm=-34)

# ------------------------------------------------------------------ (E) other normal references
refs = [("paired", "Adjacent normal, paired"), ("TCGA adjacent (unpaired)", "Adjacent normal, unpaired"),
        ("Human Protein Atlas surgical", "Surgical tissue (HPA)"),
        ("GTEx lowest-ischaemia quartile", "GTEx, shortest ischemia"), ("GTEx all", "GTEx, all")]
ax = mm_axes(fig, 124, 11, 44, 29)
style_axes(ax)
for yi, (k, lab) in enumerate(refs):
    if k == "paired":
        f = b["fold"].to_numpy()
    else:
        f = REF.loc[(REF["score"] == "ISR10") & (REF["reference"] == k), "fold"].to_numpy()
    ax.scatter(f, yi + rng.uniform(-0.2, 0.2, len(f)), s=5, color=C_PT, lw=0, zorder=2)
    m = float(np.median(f))
    ax.plot([m, m], [yi - 0.36, yi + 0.36], color=C_MED, lw=1.4, zorder=3, solid_capstyle="butt")
    ax.text(4.3, yi, f"{len(f)}", ha="left", va="center", fontsize=6)
ax.axvline(1, color=INK, lw=0.5, zorder=1)
ax.axvline(2, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
logx(ax, 0.25, 4, [0.25, 0.5, 1, 2, 4])
ax.set_xticklabels(["1/4", "1/2", "1", "2", "4"])
ax.set_yticks(range(len(refs)))
ax.set_yticklabels([lab for _, lab in refs])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(refs) - 0.5, -0.6)
ax.set_xlabel("Tumor / normal, per tumor type (fold)")
panel_letter(fig, ax, "E", dx_mm=-34)

audit_text(fig)
FIGS.mkdir(parents=True, exist_ok=True)
save(fig, str(FIGS / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIGS / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
