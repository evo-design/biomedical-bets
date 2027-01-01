#!/usr/bin/env python3
"""Figure 1: the knockdown filter of the PIE release keeps perturbations of genes HEK293T cells barely express, and
these make up most HEK293T perturbations with many differentially expressed genes.

Reads results/ (steps 01-02) and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to
site/assets/figures/orion-expression-floor/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "orion-expression-floor"
GHOST = PAL["magenta"]
EXPR = PAL["blue"]
GREY = PAL["mid"]
HEK, HCT = PAL["magenta"], PAL["violet_mid"]
num = json.loads((HERE / "numbers.json").read_text())
pp = pd.read_csv(RES / "per_pert.tsv", sep="\t")
grid = pd.read_csv(RES / "grid.tsv", sep="\t")
ss = pd.read_csv(RES / "selection_summary.tsv", sep="\t")
sv = pd.read_csv(RES / "sv1_hek293t.tsv", sep="\t")

fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- (A) the filter rule, schematic
ax = mm_axes(fig, 4, 58, 44, 40)
ax.set_xlim(0, 44)
ax.set_ylim(0, 40)
ax.axis("off")
for x0, ctrl, pert, title, ok in ((2, 24, 12, "Expressed target", False), (25, 1.2, 0.0, "Barely expressed", True)):
    ax.add_patch(Rectangle((x0, 8), 6, ctrl, fc=PAL["light"], ec=PAL["ink2"], lw=0.5))
    ax.add_patch(Rectangle((x0 + 10, 8), 6, max(pert, 0.15), fc=GHOST if ok else EXPR, ec="none"))
    ax.plot([x0 - 1, x0 + 17], [8, 8], color=INK, lw=0.5)
    ax.plot([x0 + 9, x0 + 17], [8 + 0.3 * ctrl] * 2, color=INK, lw=0.6, ls=(0, (2, 1.5)))
    ax.text(x0 + 3, 6, "Control", ha="center", va="top", fontsize=6)
    ax.text(x0 + 13, 6, "Perturbed", ha="center", va="top", fontsize=6)
    ax.text(x0 + 8, 38, title, ha="center", va="center", fontsize=6.5)
    ratio = "50%" if not ok else "0%"
    ax.text(x0 + 8, 34.5, f"Residual {ratio}", ha="center", va="center", fontsize=6)
    ax.text(x0 + 8, 0.5, "Dropped" if not ok else "Kept", ha="center", va="bottom", fontsize=6)
ax.text(19.3, 8 + 0.3 * 24, "30%", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-3, dy_mm=-3)

# ---------------------------------------------------------------- (B) which targets the release keeps
ax = mm_axes(fig, 62, 64, 40, 32)
style_axes(ax)
classes = [("absent", "Not in\ngene list"), ("below_floor", "Mean\n< 0.01"), ("expressed", "Mean\n≥ 0.01")]
w = 0.36
for j, (ctx, col) in enumerate((("hek293t", HEK), ("hct116", HCT))):
    for i, (cl, _) in enumerate(classes):
        r = ss[(ss.context == ctx) & (ss["class"] == cl)].iloc[0]
        ax.bar(i + (j - 0.5) * w, r.kept_pct, width=w * 0.92, color=col, lw=0)
ax.set_xticks(range(3))
ax.set_xticklabels([c[1] for c in classes])
ax.set_ylabel("Targeted genes kept (%)")
ax.set_ylim(0, 100)
ax.set_xlim(-0.6, 2.6)
ax.legend(handles=[Patch(color=HEK, lw=0, label="HEK293T"), Patch(color=HCT, lw=0, label="HCT116")],
          loc="upper right", bbox_to_anchor=(1.05, 1.08))
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- (C) control expression of the target against DEGs
ax = mm_axes(fig, 122, 64, 44, 32)
style_axes(ax)
h = pp[pp.context == "hek293t"].copy()
rng = np.random.default_rng(0)
x = np.where(h.target_absent, 10 ** rng.uniform(-6.4, -5.6, len(h)), h.target_ctrl_mean.clip(lower=1e-5))
y = h["ndeg_lfc0.25"] + 1
col = np.where(h.hit & h.barely_expressed, GHOST, np.where(h.hit, EXPR, GREY))
order = np.argsort(h.hit.to_numpy(), kind="stable")
ax.scatter(x[order], y.to_numpy()[order], s=1.6, c=col[order], lw=0, rasterized=True)
ax.set_xscale("log")
ax.set_yscale("log")
ax.axhline(51, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.axvline(0.01, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.axvspan(10 ** -6.6, 10 ** -5.4, color=PAL["faint"], lw=0, zorder=0)
ax.set_xlim(10 ** -6.6, 10)
ax.set_xticks([1e-6, 1e-4, 1e-2, 1])
ax.set_xticklabels(["Absent", "10$^{-4}$", "10$^{-2}$", "1"])
ax.set_xlabel("Target mean in control cells")
ax.set_ylabel("DEGs + 1")
panel_letter(fig, ax, "C", dx_mm=-12)

# ---------------------------------------------------------------- (D) share across settings
ax = mm_axes(fig, 26, 10, 34, 36)
style_axes(ax)
labs = {"headline": "Headline", "lfc0": "|log$_2$FC| > 0", "lfc0.5": "|log$_2$FC| > 0.5", "lfc1": "|log$_2$FC| > 1",
        "k20": "≥ 20 DEGs", "k100": "≥ 100 DEGs", "floor0.001": "Floor 0.001", "floor0.05": "Floor 0.05"}
keys = list(labs)
for ctx, colr, mk in (("hek293t", HEK, "o"), ("hct116", HCT, "o")):
    g = grid[grid.context == ctx].set_index("setting").loc[keys]
    ax.scatter(100 * g["share"], np.arange(len(keys))[::-1], s=9, color=colr, lw=0, marker=mk, zorder=3)
for k in range(len(keys)):
    ax.axhline(k, color=PAL["faint"], lw=0.5, zorder=0)
ax.set_yticks(np.arange(len(keys))[::-1])
ax.set_yticklabels([labs[k] for k in keys])
ax.set_xlim(0, 100)
ax.set_ylim(-0.6, len(keys) - 0.4)
ax.set_xlabel("Hits with barely expressed target (%)")
panel_letter(fig, ax, "D", dx_mm=-25)

# ---------------------------------------------------------------- (E) bulk expression in HEK293 (Human Protein Atlas)
ax = mm_axes(fig, 79, 10, 30, 36)
style_axes(ax)
hh = h[h.hit]
e_top = -np.inf
for i, (sub, colr) in enumerate(((hh[hh.barely_expressed], GHOST), (hh[~hh.barely_expressed], EXPR))):
    v = np.log10(sub.hpa_hek293_ntpm.dropna() + 0.1)
    e_top = max(e_top, v.max())
    xj = i + rng.uniform(-0.25, 0.25, len(v))
    ax.scatter(xj, v, s=3, color=colr, lw=0)
    ax.plot([i - 0.32, i + 0.32], [np.median(v)] * 2, color=INK, lw=0.8)
ax.axhline(np.log10(1.1), color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([0, 1])
ax.set_xticklabels(["Barely\nexpressed", "Expressed"])
ax.set_xlim(-0.6, 1.6)
ax.set_yticks([-1, 0, 1, 2, 3])
ax.set_yticklabels(["0.1", "1", "10", "100", "1,000"])
ax.set_ylim(-1.2, max(3.3, e_top + 0.15))   # every target drawn (highest about 2,900 nTPM)
ax.set_ylabel("HEK293 bulk RNA, nTPM + 0.1")
panel_letter(fig, ax, "E", dx_mm=-12)

# ---------------------------------------------------------------- (F) shared axis and mitochondrial transcripts
ax = mm_axes(fig, 127, 10, 40, 36)
style_axes(ax)
for grp, colr in (("expressed_target", EXPR), ("barely_expressed_target", GHOST)):
    d = sv[sv.group == grp]
    ax.scatter(d.mt_mean_lfc, d.cos_sv1_nomt, s=5, color=colr, lw=0)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xlabel("Mitochondrial genes, mean log$_2$FC")
ax.set_ylabel("Cosine with shared axis")
ax.set_ylim(-1, 1)
ax.legend(handles=[Patch(color=GHOST, lw=0, label="Barely expressed target"), Patch(color=EXPR, lw=0, label="Expressed target")],
          loc="lower right", bbox_to_anchor=(1.04, -0.02))
panel_letter(fig, ax, "F", dx_mm=-12)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote", HERE / "figures" / "fig1.png")
