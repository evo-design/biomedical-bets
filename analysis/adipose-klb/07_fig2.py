#!/usr/bin/env python3
"""Figure 2: years after surgery, bulk KLB rises are inconsistent and, where decomposed, mostly follow the adipocyte
share of the sample. Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and copies the PNG to
site/assets/figures/adipose-klb/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import A, RES, REPO  # noqa: E402

NUM = json.load(open(A / "numbers.json"))
B = NUM["bulk"]
KLB = gene("KLB")
FGFR1 = gene("FGFR1")
EM = pd.read_csv(RES / "emont_ratios.tsv", sep="\t").set_index("gene")
LG = pd.read_csv(RES / "loft_genes.tsv", sep="\t").set_index("gene")
LD = pd.read_csv(RES / "loft_donors.tsv", sep="\t").set_index("donor")
SH = pd.read_csv(RES / "loft_adipocyte_share.tsv", sep="\t").set_index("donor")

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: adipocyte enrichment (Emont atlas)
ax = mm_axes(fig, 16, 63, 30, 34)
style_axes(ax)
genes = ["KLB", "PLIN1", "PLIN4", "ADIPOQ", "LEP", "FGFR1"]
for i, g in enumerate(genes):
    v = np.log2(EM.loc[g, "ratio"])
    col = PAL["magenta"] if g == "KLB" else (PAL["ink2"] if g == "FGFR1" else PAL["blue"])
    ax.plot([0, v], [i, i], color=col, lw=0.8, alpha=0.6)
    ax.plot(v, i, "o", color=col, ms=3.4)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks(range(len(genes)), [gene(g) for g in genes])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(genes) - 0.4, -0.6)
ax.set_xlim(-1.5, 5)
ax.set_xlabel("Adipocyte / other nuclei\n(log2 CPM ratio)")
panel_letter(fig, ax, "A", dx_mm=-14)

# ------------------------------------------------------------------ B: late bulk cohorts
rows = [("GSE72158", "1 year", "1 year (42 pairs)"),
        ("GSE66921", "2 years", "2 years (8 pairs)"),
        ("GSE199063", "2 years", "2 years (49 pairs)"),
        ("GSE199063", "5 years", "5 years (38 pairs)")]
ax = mm_axes(fig, 77, 63, 38, 34)
style_axes(ax)
marks = [("KLB-FGFR1", "o", PAL["magenta"], -0.22), ("KLB-STRUCT", "s", PAL["blue"], 0.0),
         ("KLB-LIPO", "D", PAL["peach"], 0.22)]
for i, (c, ph, lab) in enumerate(rows):
    for key, mk, col, dy in marks:
        v = B[c][ph][key]
        ax.plot(v["ci"], [i + dy] * 2, color=col, lw=0.8, alpha=0.6, solid_capstyle="butt")
        ax.plot(v["median"], i + dy, mk, color=col, ms=3.2 if mk != "D" else 2.8, zorder=3)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks(range(len(rows)), [r[2] for r in rows])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_xlim(-1.0, 1.5)
ax.set_xlabel("Paired median change (log2)")
for key, mk, col, dy in marks:
    lab = {"KLB-FGFR1": f"{KLB} − {FGFR1}", "KLB-STRUCT": f"{KLB} − structural",
           "KLB-LIPO": f"{KLB} − lipogenic"}[key]
    ax.plot([], [], mk, color=col, ms=3, label=lab)
ax.legend(loc="lower left", bbox_to_anchor=(-0.72, 1.0), ncol=1, fontsize=6, handletextpad=0.3)
panel_letter(fig, ax, "B", dx_mm=-31, dy_mm=9)

# ------------------------------------------------------------------ C: adipocyte share of captured RNA (Loft)
ax = mm_axes(fig, 132, 63, 36, 34)
style_axes(ax)
V = ["visit1", "visit2", "visit3"]
for d, r in SH.iterrows():
    ax.plot([0, 1, 2], 100 * r[V].values, color=PAL["mid2"], lw=0.5, marker="o", ms=1.6, mfc=PAL["mid"], mec="none")
ax.plot([0, 1, 2], 100 * SH[V].median().values, color=PAL["blue"], lw=1.4, marker="o", ms=3)
ax.set_xticks([0, 1, 2], ["before", "after\nlifestyle", "after\nsurgery"])
ax.set_xlim(-0.3, 2.3)
ax.set_ylim(10, 80)
ax.set_ylabel("Adipocyte share of\ncaptured RNA (%)")
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: decomposition of each gene minus FGFR1
order = ["KLB", "PLIN1", "PLIN4", "ADIPOQ", "LIPE", "PNPLA2", "CIDEA", "CIDEC", "SLC2A4", "LEP"]
ax = mm_axes(fig, 16, 11, 92, 35)
style_axes(ax)
for i, g in enumerate(order):
    r = LG.loc[g]
    ax.plot([i - 0.15] * 2, [r.prop_lo, r.prop_hi], color=PAL["blue"], lw=0.8, alpha=0.6)
    ax.plot(i - 0.15, r.prop_mean, "s", color=PAL["blue"], ms=3.2, zorder=3)
    col = PAL["magenta"] if g == "KLB" else PAL["ink2"]
    ax.plot([i + 0.15] * 2, [r.within_lo, r.within_hi], color=col, lw=0.8, alpha=0.6)
    ax.plot(i + 0.15, r.within_mean, "o", color=col, ms=3.2, zorder=3)
ax.axhline(0, color=INK, lw=0.4)
ax.axvline(0.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.axvline(7.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(range(len(order)), [gene(g) for g in order])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel(f"Contribution to change in\ngene − {FGFR1} (log2)")
ax.plot([], [], "s", color=PAL["blue"], ms=3, label="cell-group proportions")
ax.plot([], [], "o", color=PAL["ink2"], ms=3, label="change within cell groups")
ax.legend(loc="lower left", fontsize=6, ncol=2, bbox_to_anchor=(0.0, 0.0))
panel_letter(fig, ax, "D", dx_mm=-14)

# ------------------------------------------------------------------ E: per donor, mixed vs adipocyte-only change
ax = mm_axes(fig, 132, 11, 36, 35)
style_axes(ax)
LDs = LD.sort_values("total")
for j, (d, r) in enumerate(LDs.iterrows()):
    ax.plot([0, 1], [r.total, r.adipocyte_only], color=PAL["mid2"], lw=0.5)
ax.plot(np.zeros(len(LD)), LD.total, "o", color=PAL["magenta"], ms=2.6, alpha=0.9)
ax.plot(np.ones(len(LD)), LD.adipocyte_only, "o", color=PAL["violet_mid"], ms=2.6, alpha=0.9)
for x, v in [(0, LD.total.median()), (1, LD.adipocyte_only.median())]:
    ax.plot([x - 0.18, x + 0.18], [v, v], color=INK, lw=1.0)
ax.axhline(0, color=INK, lw=0.4)
ax.set_xticks([0, 1], ["all nuclei", "adipocytes"])
ax.set_xlim(-0.4, 1.4)
ax.set_ylabel(f"{KLB} − {FGFR1} change\nafter surgery (log2)")
panel_letter(fig, ax, "E", dx_mm=-12)

audit_text(fig)
out = A / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "adipose-klb"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("fig2 written")
