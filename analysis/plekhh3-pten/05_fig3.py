#!/usr/bin/env python3
"""Figure 3: the PLEKHH3 knockout benefit is lost in PTEN-deficient lines after adjustment for lineage, and the shift
groups PLEKHH3 with PTEN-pathway genes rather than with TSC1 and TSC2.

Reads results/ and numbers.json only. Writes figures/fig3.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "plekhh3-pten"
MAG, BLUE, GREY, DARK = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["ink2"]
N = json.loads((HERE / "numbers.json").read_text())
ctx = pd.read_csv(RES / "pten_context.tsv", sep="\t")
gw = pd.read_csv(RES / "pten_context_genomewide.tsv", sep="\t")

fig = new_figure(height_mm=56)


def ci_row(ax, y, est, lo, hi, col, s=16):
    ax.plot([lo, hi], [y, y], color=col, lw=1.0, solid_capstyle="butt", zorder=2)
    ax.scatter([est], [y], s=s, color=col, lw=0, zorder=3)


# ---------------------------------------------------------------- (A) PLEKHH3: lineage-adjusted shift, by definition
ax = mm_axes(fig, 33, 12, 30, 40)
style_axes(ax)
rows = [("PTEN deficient", "main", "deficient"), ("Deletion only", "main", "deletion"),
        ("Damaging mutation only", "main", "damaging"), ("Low PTEN RNA", "main", "lowRNA"),
        ("Complete data first", "complete_first", "deficient")]
for i, (lab, var, cmp_) in enumerate(rows):
    r = ctx[(ctx.variant == var) & (ctx.comparison == cmp_) & (ctx.gene == "PLEKHH3")].iloc[0]
    ci_row(ax, len(rows) - 1 - i, r.adjusted, r.lo, r.hi, MAG if i == 0 else PAL["mauve"])
ax.axvline(0, color=DARK, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.17, 0.04)
ax.set_xticks([-0.15, -0.1, -0.05, 0])
ax.set_xticklabels(["−0.15", "−0.1", "−0.05", "0"])
ax.set_xlabel("Shift in " + gene("PLEKHH3") + "\nknockout effect")
panel_letter(fig, ax, "A", dx_mm=-31.0, dy_mm=1.0)

# ---------------------------------------------------------------- (B) named genes: shift and genome-wide rank
ax = mm_axes(fig, 82, 12, 30, 40)
style_axes(ax)
named = [("PTEN", DARK), ("MLST8", BLUE), ("PIK3CB", BLUE), ("PLEKHH3", MAG), ("RICTOR", BLUE),
         ("PLEKHA1", MAG), ("TSC1", GREY), ("TSC2", GREY)]
for i, (g, col) in enumerate(named):
    y = len(named) - 1 - i
    ci_row(ax, y, N[f"ctx_gw_{g}_adjusted"], N[f"ctx_gw_{g}_lo"], N[f"ctx_gw_{g}_hi"], col)
    ax.text(0.40, y, f"{N[f'ctx_gw_{g}_rank']:,}", ha="right", va="center", fontsize=6, clip_on=False)
ax.axvline(0, color=DARK, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
ax.set_yticks(range(len(named)))
ax.set_yticklabels([gene(g) for g, _ in named][::-1])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(named) - 0.4)
ax.set_xlim(-0.3, 0.25)
ax.set_xticks([-0.2, 0, 0.2])
ax.set_xticklabels(["−0.2", "0", "0.2"])
ax.set_xlabel("Shift in knockout effect")
panel_letter(fig, ax, "B", dx_mm=-13.0, dy_mm=1.0)

# ---------------------------------------------------------------- (C) genome-wide distribution of the shift (t)
ax = mm_axes(fig, 133, 12, 37, 40)
style_axes(ax)
bins = np.arange(-7.0, 7.01, 0.25)
ax.hist(gw.t.values, bins=bins, color=PAL["mid2"], lw=0, zorder=1)
ax.set_yscale("log")
ax.set_ylim(0.6, 30000)
ax.plot([N["ctx_gw_t_q001"]] * 2, [0.6, 600], color=DARK, lw=0.5, ls=(0, (2, 1.5)), zorder=2)
# (gene, color, top of the line, label x offset, label alignment, label y, vertical alignment)
marks = [("PLEKHH3", MAG, 8000, 0.0, "center", 9000, "bottom"), ("PLEKHA1", MAG, 2000, 0.2, "left", 2000, "center"),
         ("TSC1", DARK, 4500, 0.15, "right", 5600, "bottom"), ("TSC2", DARK, 4500, -0.15, "left", 5600, "bottom")]
for g, col, ytop, dx, ha, ylab, va in marks:
    t = N[f"ctx_gw_{g}_t"]
    ax.plot([t, t], [0.6, ytop], color=col, lw=0.8, zorder=3)
    ax.text(t + dx, ylab, gene(g), ha=ha, va=va, fontsize=6)
ax.set_xlim(-7.0, 7.0)
ax.set_xticks([-6, -3, 0, 3, 6])
ax.set_xticklabels(["−6", "−3", "0", "3", "6"])
ax.set_yticks([1, 10, 100, 1000])
ax.set_yticklabels(["1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_xlabel("Shift, t statistic")
ax.set_ylabel("Genes", labelpad=1)
panel_letter(fig, ax, "C", dx_mm=-11.0, dy_mm=1.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig3"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig3.png", SITE / "fig3.png")
print("fig3 written")
