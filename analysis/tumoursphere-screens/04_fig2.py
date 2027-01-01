#!/usr/bin/env python3
"""Figure 2: the noise sits in the deposited guide counts, not in the database copy or the scoring, and it caps how
well any two breast lines could agree. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
N = json.load(open(HERE / "numbers.json"))["01_compute"]
FID = pd.read_csv(R / "fidelity_genes.tsv", sep="\t")
QC = pd.read_csv(R / "counts_qc.tsv", sep="\t")
AUC = pd.read_csv(R / "auroc_orcs.tsv", sep="\t")
AC = pd.read_csv(R / "auroc_counts.tsv", sep="\t")
SH = pd.read_csv(R / "splithalf.tsv", sep="\t")
SG = pd.read_csv(R / "splithalf_genes.tsv", sep="\t")
PAIRS = pd.read_csv(R / "pairs_orcs.tsv", sep="\t")
PAIRS = PAIRS[PAIRS.dup == "mean"]
BL = pd.read_csv(R / "between_lines.tsv", sep="\t")
COL = {"MCF7": PAL["violet"], "HCC1395": PAL["magenta"]}
LAB = {"MCF7": "MCF-7", "HCC1395": "HCC1395"}

fig = new_figure(height_mm=104)
top, bot, h = 62, 12, 36

# ---------------------------------------------------------------- A: ORCS record against the authors' table
ax = mm_axes(fig, 12, top, 36, h)
style_axes(ax)
for line in ("MCF7", "HCC1395"):
    f = FID[FID.line == line]
    ax.scatter(f.supp, f.orcs, s=1.2, color=COL[line], lw=0, alpha=0.5, rasterized=True, zorder=2)
lim = [-3, 3]
ax.plot(lim, lim, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=3)
ax.set_xlim(lim)
ax.set_ylim(lim)
ax.set_xticks([-3, -2, -1, 0, 1, 2, 3])
ax.set_yticks([-3, -2, -1, 0, 1, 2, 3])
ax.set_xlabel("3D minus 2D score,\nauthors' table", fontsize=7)
ax.set_ylabel("3D minus 2D score,\nBioGRID-ORCS", fontsize=7)
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3, color=COL[k], mec="none", label=LAB[k])
                   for k in ("MCF7", "HCC1395")], loc="upper left", fontsize=6, borderaxespad=0.1)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------------------------------------------------------- B: Gini index of guide counts per sample
ax = mm_axes(fig, 70, top, 36, h)
style_axes(ax)
w = 0.36
for i, line in enumerate(("MCF7", "HCC1395")):
    q = QC[QC.line == line].set_index("sample")
    for j, s in enumerate(("T0", "2D", "3D")):
        ax.bar(j + (i - 0.5) * (w + 0.04), q.loc[s, "gini"], width=w, color=COL[line], lw=0, zorder=2)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["T0", "2D", "3D"])
ax.set_ylim(0, 1)
ax.set_yticks([0, 0.5, 1])
ax.set_yticklabels(["0", "0.5", "1"])
ax.set_ylabel("Gini index of guide counts", fontsize=7)
ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=COL[k], ec="none", label=LAB[k]) for k in ("MCF7", "HCC1395")],
          loc="upper left", fontsize=6, borderaxespad=0.1, handlelength=0.9, handleheight=0.7)
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------------------------------------------------------- C: essential-gene AUROC, deposited vs re-scored
ax = mm_axes(fig, 126, top, 40, h)
style_axes(ax)
han = AUC[(AUC.study == "Han") & (AUC.set == "hart")].auroc
ax.add_patch(Rectangle((-0.5, han.min()), 4.0, han.max() - han.min(), fc=PAL["blue_light"], ec="none", alpha=0.6,
                       zorder=0))
ax.text(3.45, han.min() + 0.006, "Lung arms", fontsize=6, ha="right", va="bottom")
arms = [("MCF7", "2D"), ("MCF7", "3D"), ("HCC1395", "2D"), ("HCC1395", "3D")]
for x, (line, cond) in enumerate(arms):
    dep = float(AUC[(AUC.line == line) & (AUC.condition == cond) & (AUC.set == "hart")].auroc.iloc[0])
    rs = float(AC[(AC.line == line) & (AC.arm == f"{cond}_vs_T0") & (AC.variant == "main")].auroc.iloc[0])
    ax.plot([x - 0.15, x + 0.15], [dep, rs], color=PAL["mid"], lw=0.6, zorder=1)
    ax.scatter([x - 0.15], [dep], s=14, color=COL[line], lw=0, zorder=3)
    ax.scatter([x + 0.15], [rs], s=14, facecolor="white", edgecolor=COL[line], lw=0.8, zorder=3)
ax.set_xlim(-0.5, 3.5)
ax.set_xticks(range(4))
ax.set_xticklabels([f"{LAB[l]}\n{c}" for l, c in arms], fontsize=6)
ax.set_ylim(0.5, 1.0)
ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
ax.set_yticklabels(["0.5", "0.6", "0.7", "0.8", "0.9", "1"])
ax.set_ylabel("AUROC, essential vs\nnon-essential genes", fontsize=7)
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.6, color=INK, mec="none", label="Deposited scores"),
                   Line2D([], [], ls="", marker="o", ms=3.6, mfc="white", mec=INK, mew=0.8,
                          label="Re-scored from counts")],
          loc="lower left", fontsize=6, borderaxespad=0.1, handletextpad=0.2)
panel_letter(fig, ax, "C", dx_mm=-12)

# ---------------------------------------------------------------- D: split-half scatter, MCF-7 3D-versus-2D score
ax = mm_axes(fig, 12, bot, 36, h)
style_axes(ax)
g = SG[(SG.line == "MCF7") & (SG.score == "3D_vs_2D")]
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
cmap = LinearSegmentedColormap.from_list("seq", ["#ffffff", PAL["violet_light"], PAL["violet_mid"], PAL["violet"]])  # MCF-7 colour
ax.hexbin(g.median_a, g.median_b, gridsize=30, extent=(-3, 3, -3, 3), cmap=cmap, bins="log", mincnt=1, lw=0,
          zorder=2, rasterized=True)
ax.set_xlim(-3, 3)
ax.set_ylim(-3, 3)
ax.set_xticks([-3, -2, -1, 0, 1, 2, 3])
ax.set_yticks([-3, -2, -1, 0, 1, 2, 3])
ax.set_xlabel("MCF-7 3D vs 2D,\nlibrary A guides (log2)", fontsize=7)
ax.set_ylabel("MCF-7 3D vs 2D,\nlibrary B guides (log2)", fontsize=7)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: split-half correlation per score and line
ax = mm_axes(fig, 70, bot, 36, h)
style_axes(ax)
scores = [("2D_vs_T0", "2D vs\nT0"), ("3D_vs_T0", "3D vs\nT0"), ("3D_vs_2D", "3D vs\n2D")]
for i, line in enumerate(("MCF7", "HCC1395")):
    for j, (k, _) in enumerate(scores):
        rr = SH[(SH.line == line) & (SH.score == k) & (SH.variant == "main")].iloc[0]
        x = j + (i - 0.5) * 0.32
        ax.plot([x, x], [rr.ci_lo, rr.ci_hi], color=COL[line], lw=0.8, zorder=2)
        ax.scatter([x], [rr.r_half], s=14, color=COL[line], lw=0, zorder=3)
ax.axhline(0, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xticks(range(3))
ax.set_xticklabels([s[1] for s in scores], fontsize=6)
ax.set_xlim(-0.5, 2.5)
ax.set_ylim(-0.01, 0.1)
ax.set_ylabel("Spearman correlation,\nlibrary A vs library B", fontsize=7)
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.6, color=COL[k], mec="none", label=LAB[k])
                   for k in ("MCF7", "HCC1395")], loc="upper right", fontsize=6, borderaxespad=0.1)
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------------------------------------------------------------- F: observed agreement against the reliability ceiling
ax = mm_axes(fig, 139, bot, 27, h)
style_axes(ax)
rows = [("Lung pairs", "lung"), ("Breast pair,\ndeposited", "orcs"), ("Breast pair,\nre-scored", "counts_main"),
        ("Breast pair,\nceiling", "ceiling")]
for y, (lab, key) in enumerate(rows[::-1]):
    if key == "lung":
        for _, rr in PAIRS[PAIRS.group == "lung"].iterrows():
            ax.plot([rr.ci_lo, rr.ci_hi], [y, y], color=PAL["blue"], lw=0.8, alpha=0.5, zorder=2)
            ax.scatter([rr.spearman], [y], s=14, color=PAL["blue"], lw=0, zorder=3)
    elif key == "ceiling":
        ax.barh([y], [N["ceiling_between_3D_vs_2D"]], height=0.45, color=PAL["magenta_light"], lw=0, zorder=2)
        ax.plot([N["ceiling_between_3D_vs_2D_ci_lo"], N["ceiling_between_3D_vs_2D_ci_hi"]], [y, y],
                color=PAL["magenta"], lw=0.8, zorder=3)
    else:
        rr = BL[BL.source == key].iloc[0]
        ax.plot([rr.ci_lo, rr.ci_hi], [y, y], color=PAL["magenta"], lw=0.8, zorder=2)
        ax.scatter([rr.spearman], [y], s=14, color=PAL["magenta"] if key == "orcs" else "white",
                   edgecolor=PAL["magenta"], lw=0.8, zorder=3)
ax.axvline(0, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=6)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.01, 0.07)
ax.set_xticks([0, 0.02, 0.04, 0.06])
ax.set_xticklabels(["0", "0.02", "0.04", "0.06"])
ax.set_xlabel("Spearman correlation of\n3D-versus-2D gene scores", fontsize=7)
panel_letter(fig, ax, "F", dx_mm=-25)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "tumoursphere-screens"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
