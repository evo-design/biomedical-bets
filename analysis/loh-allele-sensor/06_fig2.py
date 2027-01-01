#!/usr/bin/env python3
"""Figure 2: replication, sensitivity to assumptions, method controls, and which chromosome arms the quiet genes cover.

Reads results/ tables and numbers.json only. Writes figures/fig2.{pdf,png} and site/assets/figures/loh-allele-sensor/fig2.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

R = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "loh-allele-sensor" / "fig2.png"
N = json.load(open(HERE / "numbers.json"))["decide (03_decide.py)"]
rep = pd.read_csv(R / "replication.tsv", sep="\t")
sens = pd.read_csv(R / "sensitivity.tsv", sep="\t", keep_default_na=False)
sim = pd.read_csv(R / "simulation_D1.tsv", sep="\t", index_col=0)
ctrl = pd.read_csv(R / "controls_imprinted.tsv", sep="\t")
arms = pd.read_csv(R / "arms.tsv", sep="\t")

fig = new_figure(height_mm=94)

# ------------------------------------------------------------------ A: replication of the 6 h quiet genes
axA = mm_axes(fig, 12, 47, 34, 42)
style_axes(axA)
lab = {"D2": "Older,\nfibroblasts", "D3": "Older,\nstem cells", "D4": "Same,\nfibroblasts"}
for i, r in rep.reset_index(drop=True).iterrows():
    frac = r.also_qualify / r.evaluable
    base = r.candidates_qualify / r.candidates
    axA.bar(i, frac, width=0.6, color=PAL["blue_light"] if r.dataset != "D4" else PAL["blue"], lw=0)
    axA.plot([i - 0.36, i + 0.36], [base, base], color=INK, lw=0.8)
    axA.text(i, frac + 0.03, f"{r.also_qualify}/{r.evaluable}", ha="center", va="bottom", fontsize=6)
axA.set_xticks(range(len(rep)))
axA.set_xticklabels([lab[d] for d in rep.dataset], fontsize=5.5)
axA.set_ylim(0, 1.0)
axA.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
axA.set_yticklabels(["0", "25", "50", "75", "100"])
axA.set_xlim(-0.55, len(rep) - 0.45)
axA.set_ylabel("Quiet genes quiet again (%)")
axA.set_xlabel("Protocol, cells")
panel_letter(fig, axA, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: sensitivity of the 6 h and 24 h counts
axB = mm_axes(fig, 84, 47, 32, 42)
style_axes(axB)
rows = [("mRNA per cell", "1e+05", r"1 $\times$ 10$^5$ mRNAs"), ("mRNA per cell", "2e+05", r"2 $\times$ 10$^5$ (central)"),
        ("mRNA per cell", "5e+05", r"5 $\times$ 10$^5$ mRNAs"), ("no burst kinetics", "", "No burst kinetics"),
        ("fixed half-life (h)", "9", "Half-life 9 h"), ("fixed half-life (h)", "13", "Half-life 13 h")]
for j, (a, s, l) in enumerate(rows):
    r = sens[(sens.analysis == a) & (sens.setting.astype(str) == s)].iloc[0]
    y = len(rows) - 1 - j
    axB.plot([r.I6, r.I24], [y, y], color=PAL["mid"], lw=0.6, zorder=1)
    axB.scatter([r.I6], [y], s=14, color=PAL["blue"], lw=0, zorder=3, label="6 h" if j == 0 else None)
    axB.scatter([r.I24], [y], s=14, color=PAL["violet_mid"], lw=0, zorder=3, label="24 h" if j == 0 else None)
axB.set_yticks(range(len(rows)))
axB.set_yticklabels([l for _, _, l in rows][::-1], fontsize=5.5)
axB.set_xlim(0, 110)
axB.set_ylim(-0.6, len(rows) - 0.4)
axB.set_xlabel(f"Quiet genes (of {N['D1_candidates']})")
axB.legend(loc="lower right", fontsize=6, borderaxespad=0.1, handletextpad=0.1)
panel_letter(fig, axB, "B", dx_mm=-27)

# ------------------------------------------------------------------ C: controls
axC = mm_axes(fig, 137, 47, 34, 42)
style_axes(axC)
rng = np.random.default_rng(5)
imp = ctrl[ctrl.dataset == "D1"]
groups = [(0, sim.null_F, PAL["mid"]), (1, sim["planted_0.005_F"], PAL["blue_light"]),
          (2, sim["planted_0.02_F"], PAL["blue"]), (3, imp.F_unc, PAL["sage"])]
for xi, v, col in groups:
    v = np.clip(np.asarray(v, float), 1e-5, None)
    axC.scatter(xi + rng.uniform(-0.2, 0.2, len(v)), v, s=4 if len(v) > 50 else 9, color=col, lw=0, alpha=0.8, zorder=3)
axC.plot([0.7, 1.3], [0.005] * 2, color=INK, lw=0.6, ls=(0, (2, 1)), zorder=4)
axC.plot([1.7, 2.3], [0.02] * 2, color=INK, lw=0.6, ls=(0, (2, 1)), zorder=4)
axC.axhline(0.01, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axC.set_yscale("log")
axC.set_ylim(8e-6, 1.6)
axC.set_yticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1])
axC.set_yticklabels(["\u2264 0.001", "0.01", "0.1", "1", "10", "100"])
axC.set_xticks(range(4))
axC.set_xticklabels(["Binomial\nonly", "0.5%\nplanted", "2%\nplanted", "Imprinted\ngenes"], fontsize=5.5)
axC.set_xlim(-0.55, 3.55)
axC.set_ylabel("Cells beyond 2:1, fitted (%)")
panel_letter(fig, axC, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: chromosome arms
axD = mm_axes(fig, 12, 6, 159, 25)
style_axes(axD)
a = arms[arms.tcga_called > 0].reset_index(drop=True)
col = np.where(a.I6 > 0, PAL["blue"], np.where(a.I24 > 0, PAL["blue_light"], PAL["light"]))
x = np.arange(len(a))
axD.bar(x, a.tcga_loss_frac, width=0.75, color=col, lw=0)
axD.set_xticks(x)
axD.set_xticklabels(a.arm, fontsize=5.5)
axD.tick_params(axis="x", length=0, pad=2)
axD.set_xlim(-0.7, len(a) - 0.3)
axD.set_ylim(0, 0.4)
axD.set_yticks([0, 0.2, 0.4])
axD.set_yticklabels(["0", "20", "40"])
axD.set_ylabel("Tumors with\narm loss (%)")
from matplotlib.patches import Patch  # noqa: E402
axD.legend(handles=[Patch(color=PAL["blue"], label="quiet gene at 6 h"), Patch(color=PAL["blue_light"], label="quiet gene at 24 h only"),
                    Patch(color=PAL["light"], label="no quiet gene")], loc="upper left", fontsize=6, borderaxespad=0.0,
           handlelength=0.8, ncol=3, bbox_to_anchor=(0.0, 1.12))
panel_letter(fig, axD, "D", dx_mm=-12, dy_mm=3.5)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
