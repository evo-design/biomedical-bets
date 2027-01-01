"""Figure 2: with correct pairing, a small placebo-controlled signature remains, closer to the IL-13 response."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

le4 = pd.read_csv(RES / "limma_e4.tsv", sep="\t")
ng = pd.read_csv(RES / "limma_named28.tsv", sep="\t")
perm = pd.read_csv(RES / "limma_perm_null.tsv", sep="\t")
ex = pd.read_csv(RES / "external_e4_genes.tsv", sep="\t")
n = json.load(open(HERE / "numbers.json"))
MAG, GRAY, BLUE = PAL["magenta"], PAL["mid"], PAL["blue"]

fig = new_figure(height_mm=104)

# ---------------- A: printed vs corrected dFC ----------------
ax = mm_axes(fig, 13, 60, 40, 38)
style_axes(ax)
sig = le4.corrected_fdr < 0.05
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0); ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.plot([-13, 13], [-13, 13], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.scatter(le4.printed_dfc[~sig], le4.corrected_dfc[~sig], s=4, color=GRAY, lw=0, zorder=2, label="FDR ≥ 0.05")
ax.scatter(le4.printed_dfc[sig], le4.corrected_dfc[sig], s=6, color=MAG, lw=0, zorder=3, label="FDR < 0.05")
ax.set_xlim(-13.5, 13.5); ax.set_ylim(-13.5, 13.5)
ax.set_xticks([-10, -5, 0, 5, 10]); ax.set_yticks([-10, -5, 0, 5, 10])
ax.set_xlabel("Printed difference (log2)")
ax.set_ylabel("Paired difference (log2)")
ax.legend(loc="upper left", fontsize=6, handletextpad=0.1, borderaxespad=0.0, markerscale=1.5)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------- B: permutation null ----------------
ax = mm_axes(fig, 69, 60, 40, 38)
style_axes(ax)
v = perm.genomewide_fdr05.values
obs = int(n["V1_genomewide"])
assert obs > 6, obs
bins = [0, 1, 2, 5, obs, 1e9]
labs = ["0", "1", "2–4", f"5–{obs - 1}", f"≥{obs}"]
cnt = [int(((v >= lo) & (v < hi)).sum()) for lo, hi in zip(bins[:-1], bins[1:])]
x = np.arange(len(labs))
ax.bar(x, cnt, width=0.7, color=[GRAY] * 4 + [PAL["ink2"]], lw=0)
ax.set_yscale("log")
ax.set_ylim(0.7, 2000)
ax.set_xticks(x); ax.set_xticklabels(labs, fontsize=5.5)
ax.set_xlabel("Probes at FDR < 0.05 in a permutation")
ax.set_ylabel("Permutations (of 1,000)")
ax.annotate("", xy=(4, 12), xytext=(4, 120), arrowprops=dict(arrowstyle="-|>", color=MAG, lw=0.8, mutation_scale=6))
ax.text(4, 140, f"observed {obs}", ha="center", va="bottom", fontsize=6)
for xi, c in zip(x, cnt):
    if c:
        ax.text(xi, c * 1.25, str(c), ha="center", va="bottom", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------- C: the 28 named genes ----------------
ax = mm_axes(fig, 133, 10, 36, 88)
style_axes(ax)
d = ng.sort_values("corrected_dfc").reset_index(drop=True)
y = np.arange(len(d))[::-1]
for yi, (_, r) in zip(y, d.iterrows()):
    ax.plot([r.printed_dfc, r.corrected_dfc], [yi, yi], color=PAL["light"], lw=1.0, zorder=1)
    ax.scatter(r.printed_dfc, yi, s=9, facecolor="white", edgecolor=PAL["ink2"], lw=0.5, zorder=2)
    c = MAG if r.any_probe_fdr05 else (BLUE if r.mast_cell else GRAY)
    ax.scatter(r.corrected_dfc, yi, s=10, color=c, lw=0, zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_yticks(y)
ax.set_yticklabels([gene(g) for g in d.gene], fontsize=5.5)
ax.tick_params(axis="y", length=0, pad=1)
ax.set_ylim(-0.8, len(d) - 0.2)
ax.set_xlim(-13.5, 8)
ax.set_xticks([-10, -5, 0, 5])
ax.set_xlabel("Difference (log2)")
panel_letter(fig, ax, "C", dx_mm=-13)

# ---------------- D: external IL-13 response ----------------
ax = mm_axes(fig, 13, 10, 40, 36)
style_axes(ax)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0); ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.scatter(ex.IL13, ex.corrected_dfc, s=5, color=BLUE, lw=0, zorder=2)
for g in ["CST1", "POSTN", "CDH26"]:
    r = ex[ex.gene == g].iloc[0]
    ax.text(r.IL13 + 0.15, r.corrected_dfc, gene(g), fontsize=5.5, va="center", ha="left")
ax.set_xlabel("IL-13 response of nasal epithelial cells (log2)")
ax.set_ylabel("Paired difference (log2)")
ax.set_xlim(-2.5, 5); ax.set_xticks([-2, 0, 2, 4])
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------- E: correlations ----------------
ax = mm_axes(fig, 88, 10, 22, 36)
style_axes(ax)
bars = [("Paired, IL-13", n["ext_rho_corrected_il13"], MAG), ("Paired, IL-4", n["ext_rho_corrected_il4"], MAG),
        ("Paired, IFN-γ", n["ext_rho_corrected_ifng"], GRAY), ("Printed, IL-13", n["ext_rho_printed_il13"], PAL["ink2"]),
        ("Paired, IL-13 genes", n["ext_setB_rho"], BLUE)]
yy = np.arange(len(bars))[::-1]
ax.barh(yy, [b[1] for b in bars], height=0.62, color=[b[2] for b in bars], lw=0)
ax.axvline(0, color=PAL["ink"], lw=0.5)
ax.set_yticks(yy); ax.set_yticklabels([b[0] for b in bars], fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.8, 0.05); ax.set_xticks([-0.8, -0.4, 0])
ax.set_xlabel("Spearman correlation")
ax.set_ylim(-0.6, len(bars) - 0.4)
panel_letter(fig, ax, "E", dx_mm=-25)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "sinus52-placebo-reference"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", site / "fig2.png")
print("fig2 written")
