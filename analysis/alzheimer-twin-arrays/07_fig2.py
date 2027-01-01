#!/usr/bin/env python3
"""Figure 2: published gene lists mostly keep their accuracy without the twins, but tree ensembles score the copies
of their training arrays perfectly. Reads results/ only; writes figures/fig2.{pdf,png} and the site copy."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "alzheimer-twin-arrays" / "fig2.png"
C_TW, C_NO, C_GR = PAL["magenta"], PAL["blue"], PAL["mid"]
MODEL = {"lr": "LR", "rf": "RF", "gb": "GB", "svm_rbf": "SVM"}
LABEL = {"necroptosis": "Necroptosis", "m7G": "m7G", "crosstalk": "AD and atherosclerosis",
         "m6A/m5C/m1A": "m6A, m5C, m1A"}

ref = pd.read_csv(RES / "refits.tsv", sep="\t")
real = pd.read_csv(RES / "real_label_pipeline.tsv", sep="\t")
ref["name"] = [f"{LABEL[a]} {MODEL[m]}" for a, m in zip(ref.label, ref.model)]
ref = ref.iloc[::-1].reset_index(drop=True)
ys = np.arange(len(ref))

fig = new_figure(height_mm=66)

# ------------------------------------------------------------------ A: refits trained with and without the twins
axA = mm_axes(fig, 37, 10, 36, 40)
style_axes(axA)
for y, r in zip(ys, ref.itertuples()):
    axA.plot([r.auc_trained_without_twins, r.auc_trained_all], [y, y], color=C_GR, lw=0.6, zorder=1)
    axA.plot([r.auc_size_matched_median] * 2, [y - 0.28, y + 0.28], color=INK, lw=0.7, zorder=2)
axA.scatter(ref.auc_trained_all, ys, s=14, color=C_TW, edgecolor="none", zorder=3, label="all 467 arrays")
axA.scatter(ref.auc_trained_without_twins, ys, s=14, facecolor="white", edgecolor=C_NO, lw=0.8, zorder=3,
            label="240 arrays without a twin")
axA.set_yticks(ys)
axA.set_yticklabels(ref.name)
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.set_xlim(0.84, 1.01)
axA.set_ylim(-0.6, len(ref) - 0.4)
axA.set_xlabel("AUC on GSE44770")
axA.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), frameon=False, ncol=1)
panel_letter(fig, axA, "A", dx_mm=-35, dy_mm=9)

# ------------------------------------------------------------------ B: 70% splits, arrays whose twin was or was not in training
axB = mm_axes(fig, 84, 10, 36, 40)
style_axes(axB)
for y, r in zip(ys, ref.itertuples()):
    axB.plot([r.split70_auc_twin_held_out_median, r.split70_auc_twin_in_training_median], [y, y], color=C_GR, lw=0.6)
axB.scatter(ref.split70_auc_twin_in_training_median, ys, s=14, color=C_TW, edgecolor="none", zorder=3,
            label="twin in training")
axB.scatter(ref.split70_auc_twin_held_out_median, ys, s=14, facecolor="white", edgecolor=C_NO, lw=0.8, zorder=3,
            label="twin held out or none")
axB.set_yticks(ys)
axB.set_yticklabels([])
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_xlim(0.84, 1.01)
axB.set_ylim(-0.6, len(ref) - 0.4)
axB.set_xlabel("AUC on GSE44770 arrays")
axB.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), frameon=False, ncol=1)
panel_letter(fig, axB, "B", dx_mm=-3, dy_mm=9)

# ------------------------------------------------------------------ C: real-label pipeline by signature size
axC = mm_axes(fig, 135, 10, 33, 40)
style_axes(axC)
xs = np.arange(len(real))
axC.scatter(xs - 0.1, real.auc_with_twins, s=14, color=C_TW, edgecolor="none", zorder=3, label="twins in training")
axC.scatter(xs + 0.1, real.auc_without_twins, s=14, facecolor="white", edgecolor=C_NO, lw=0.8, zorder=3,
            label="twins removed")
axC.set_xticks(xs)
axC.set_xticklabels([str(k) for k in real.k])
axC.set_xlim(-0.5, len(real) - 0.5)
axC.set_ylim(0.9, 1.0)
axC.set_xlabel("Genes chosen by t statistic")
axC.set_ylabel("AUC on GSE44770, real labels")
axC.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), frameon=False, ncol=1)
panel_letter(fig, axC, "C", dx_mm=-12, dy_mm=9)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(f"{OUT}.png", SITE)
print("wrote", OUT)
