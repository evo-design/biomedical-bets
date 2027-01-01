#!/usr/bin/env python3
"""Figure 1 of compara-mouse-gaps (reads results/ and numbers.json only)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import HERE, RES, FIG, RELEASES, NAMED
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
ID = pd.read_csv(RES / "identity.tsv", sep="\t")
SITE = HERE.parents[1] / "site/assets/figures/compara-mouse-gaps"
FIG.mkdir(exist_ok=True); SITE.mkdir(parents=True, exist_ok=True)
DATES = {113: "Oct 2024", 114: "May 2025", 115: "Sep 2025", 116: "Jun 2026"}

fig = new_figure(118)

# ------------------------------------------------------------------ A. gap genes per release
ax = mm_axes(fig, 14, 70, 56, 40)
x = np.arange(len(RELEASES))
tot = [N["gap_by_release"][str(r)] for r in RELEASES]
ax.bar(x, [N["gap_all_four"]] * len(RELEASES), width=0.62, color=PAL["blue"], zorder=2)
ax.bar(x, [t - N["gap_all_four"] for t in tot], bottom=N["gap_all_four"], width=0.62, color=PAL["blue_light"], zorder=2)
for xi, t in zip(x, tot):
    ax.text(xi, t + 5, f"{t}", ha="center", va="bottom", fontsize=6)
ax.text(x[0], N["gap_all_four"] / 2, f"{N['gap_all_four']} in\nall four", ha="center", va="center", fontsize=6)
ax.set_xticks(x); ax.set_xticklabels([f"{r}\n{DATES[r]}" for r in RELEASES])
ax.set_xlabel("Ensembl release")
ax.set_ylabel("Strict one-to-one genes\nwithout a mouse ortholog")
ax.set_ylim(0, 300)
style_axes(ax, grid=True)
panel_letter(fig, ax, "A", dx_mm=-12)

# ------------------------------------------------------------------ B. named genes across releases and the new platform
ax = mm_axes(fig, 100, 70, 68, 40)
cols = [str(r) for r in RELEASES] + ["New"]
col_labels = [str(r) for r in RELEASES] + ["New\nplatform"]
for i, s in enumerate(NAMED):
    y = len(NAMED) - 1 - i
    pres = N["named_present_releases"][s].split(",") if N["named_present_releases"][s] else []
    for j, c in enumerate(cols):
        has = (c in pres) if c != "New" else N["named_newplat_mgi"][s]
        ax.scatter([j], [y], s=34, marker="s", facecolor=PAL["blue"] if has else "white",
                   edgecolor=PAL["blue"] if has else PAL["mid"], lw=0.8, zorder=3)
    ax.text(-0.7, y, gene(s), ha="right", va="center", fontsize=6.5)
    ax.text(len(cols) - 0.3, y, f"{N['id_named'][s]:.1f}%", ha="left", va="center", fontsize=6)
ax.text(len(cols) - 0.3, len(NAMED) - 0.2, "Identity", ha="left", va="bottom", fontsize=6)
ax.set_xticks(range(len(cols))); ax.set_xticklabels(col_labels)
ax.set_xlim(-0.6, len(cols) + 0.9); ax.set_ylim(-0.6, len(NAMED) - 0.1)
ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)
ax.tick_params(axis="x", length=0)
ax.set_xlabel("Release with a mouse ortholog (filled)")
panel_letter(fig, ax, "B", dx_mm=-18)

# ------------------------------------------------------------------ C. identity of gap pairs vs controls
ax = mm_axes(fig, 14, 12, 70, 40)
bins = np.arange(0, 102, 4)
G = ID[ID.group == "gap"].id_human; C = ID[ID.group == "control"].id_human
ax.hist(C, bins=bins, density=True, color=PAL["mid"], alpha=0.8, label=f"Controls ({len(C):,})", zorder=2)
ax.hist(G, bins=bins, density=True, histtype="step", color=PAL["blue"], lw=1.2, label=f"Gap genes ({len(G)})", zorder=3)
ax.axvline(N["id_control_p5"], color=INK, lw=0.6, ls=(0, (3, 2)))
ax.text(N["id_control_p5"] - 1.5, ax.get_ylim()[1] * 0.95, "control\n5th percentile", ha="right", va="top", fontsize=6)
pc = ID[ID.group == "poscontrol"]
ymax = ax.get_ylim()[1]
ax.scatter(pc.id_human, [ymax * 0.04] * len(pc), marker="v", s=14, color=INK, zorder=4, label="Known distant pairs")
ax.set_xlabel("Human protein identity to the MGI mouse partner (%)")
ax.set_ylabel("Density")
ax.set_xlim(0, 101)
ax.legend(loc="upper left", fontsize=6)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D. what the gap genes are, and why (40-gene sample)
# axes in millimetres so the stacked bars and their keys never collide
W, H = 68, 46
ax = mm_axes(fig, 100, 6, W, H)
segs = [("reciprocal best hits at normal identity", N["decomp_rbh_normal"], PAL["blue"]),
        ("normal identity, not reciprocal best hits", N["decomp_normal_not_rbh"], PAL["blue_light"]),
        ("normal identity on another isoform", N["decomp_isoform"], PAL["violet_light"]),
        ("low identity on every isoform", N["decomp_divergent"], PAL["mid"])]
mc = N["mech_classes"]
segs2 = [("human and mouse genes in separate trees", mc["split_trees"], PAL["blue"]),
         ("same tree, split at a duplication node", mc["same_tree_duplication_or_paralogue"], PAL["blue_light"]),
         ("mouse gene in no tree", mc["mouse_not_in_any_tree"], PAL["mid"])]
blocks = [(f"All {N['gap']} gap genes", segs, N["gap"], H),
          (f"Sample of {N['mech_n']}, traced in Compara 116 gene trees", segs2, N["mech_n"], 21)]
for title, ss, tot, top in blocks:
    ax.text(0, top, title, ha="left", va="top", fontsize=6.5)
    y0 = top - 9.5
    left = 0.0
    for lab, n, col in ss:
        ax.add_patch(Rectangle((left / tot * W, y0), n / tot * W, 5, fc=col, ec="white", lw=0.5))
        left += n
    for k, (lab, n, col) in enumerate(ss):
        yk = y0 - 3.2 - 3.0 * k
        ax.add_patch(Rectangle((0, yk - 1.0), 2.0, 2.0, fc=col, ec="none"))
        ax.text(3.0, yk, f"{n} {lab}", ha="left", va="center", fontsize=6)
ax.set_xlim(0, W); ax.set_ylim(0, H)
ax.axis("off")
panel_letter(fig, ax, "D", dx_mm=-6)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
