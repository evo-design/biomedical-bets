#!/usr/bin/env python3
"""Figure 1 of afg3l2-species-gap (reads results/ and numbers.json only)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import HERE, RES, FIG, THRESH
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
P = pd.read_csv(RES / "per_screen.tsv", sep="\t")
GM = pd.read_csv(RES / "gene_medians.tsv", sep="\t")
TH = pd.read_csv(RES / "tblastn_hsps.tsv", sep="\t")
FC = pd.read_csv(RES / "frame_changes.tsv", sep="\t")
SITE = HERE.parents[1] / "site/assets/figures/afg3l2-species-gap"
FIG.mkdir(exist_ok=True); SITE.mkdir(parents=True, exist_ok=True)
HUM, MON, MOU = PAL["blue"], PAL["violet"], PAL["mauve"]


def ordinal(n):
    n = int(n)
    suf = "th" if 10 <= n % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n}{suf}"


def line_values(panel, g="AFG3L2"):
    sub = P[(P.panel == panel) & (P.gene == g)]
    return sub.groupby("line", sort=False).scaled.mean().dropna()


fig = new_figure(122)

# ------------------------------------------------------------------ A. AFG3L2 knockout effect per cell line
ROWS = [  # label, values, color, filled
    ("DepMap, human cancer lines", line_values("DepMap"), HUM, True),
    ("Project Score, human cancer lines", line_values("Sanger"), HUM, True),
    ("TKO screens, human lines", line_values("human_TKO"), HUM, True),
    ("TKOv3 screen, monkey Vero E6", line_values("Vero_TKOv3"), MON, True),
    ("mTKO screens, mouse cancer lines", line_values("Lawson_mTKO"), MOU, True),
    (f"same screens, mouse {gene('Afg3l1')}", line_values("Lawson_mTKO", "Afg3l1"), MOU, False),
    ("other libraries, 6 mouse lines", pd.concat([line_values(p) for p in
        ["Uijttewaal2024", "Wang2017", "Tzelepis2016", "Breslow2018", "Ruan2023", "Loo2020"]]), MOU, True),
    ("druggable-genome library, 4T1, CT26", line_values("Martin2021"), MOU, True),
]
ax = mm_axes(fig, 52, 66, 96, 50)
rng = np.random.default_rng(0)
nrow = len(ROWS)
for i, (lab, v, col, filled) in enumerate(ROWS):
    y = nrow - 1 - i
    many = len(v) > 50
    jit = rng.uniform(-0.28, 0.28, len(v)) if many else np.zeros(len(v))
    if many:
        ax.scatter(v.values, y + jit, s=1.2, color=col, alpha=0.35, lw=0, zorder=2)
    else:
        ax.scatter(v.values, y + jit, s=12, facecolor=col if filled else "white", edgecolor=col, lw=0.7, zorder=3)
    med = np.median(v.values)
    ax.plot([med, med], [y - 0.36, y + 0.36], color=INK, lw=1.0, zorder=4)
    ax.text(-0.62, y, lab, ha="right", va="center", fontsize=6)
    ax.text(2.02, y, f"{int((v >= THRESH).sum()):,} of {len(v):,}", ha="left", va="center", fontsize=6)
ax.axvline(THRESH, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0); ax.axvline(1, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_xlim(-0.55, 1.95); ax.set_ylim(-0.6, nrow - 0.4)
ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_xlabel(f"{gene('AFG3L2')} knockout effect (0, nonessential genes; 1, core-essential genes)")
ax.text(2.02, nrow - 0.2, "Lines at\nor above 0.5", ha="left", va="bottom", fontsize=6)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-50)

# ------------------------------------------------------------------ B. same platform: human TKO vs mouse mTKO
ax = mm_axes(fig, 14, 11, 52, 40)
x, y = GM.mouse_median.values, GM.human_median.values
ax.scatter(x, y, s=2, color=PAL["mid"], lw=0, zorder=2)
lim = (-0.4, 2.2)
ax.plot(lim, lim, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
a = GM[GM.symbol == "AFG3L2"].iloc[0]
ax.scatter([a.mouse_median], [a.human_median], s=18, color=MOU, edgecolor=INK, lw=0.4, zorder=4)
ax.annotate(gene("AFG3L2"), (a.mouse_median, a.human_median), xytext=(a.mouse_median - 0.32, a.human_median + 0.5),
            fontsize=6, ha="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xticks([0, 1, 2]); ax.set_yticks([0, 1, 2])
ax.set_xlabel(f"Mouse mTKO median ({N['mtko_lines']} lines)"); ax.set_ylabel(f"Human TKO median ({N['tko_lines']} lines)")
ax.text(2.15, -0.3, f"{N['bg_tko_universe']:,} common-essential genes\n{gene('AFG3L2')} gap ranks {ordinal(N['bg_tko_rank'])}",
        ha="right", va="bottom", fontsize=6)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-12)

# ------------------------------------------------------------------ C. tblastn hits on AFG3L1P and on AFG3L2
ax = mm_axes(fig, 98, 11, 70, 40)
QLEN = pd.read_csv(RES / "tblastn_summary.tsv", sep="\t").groupby("query").qlen.first()
TR = [("mm_Afg3l1", "AFG3L1P", f"Mouse Afg3l1 protein on\nhuman {gene('AFG3L1P')} (chr16)", 1.0, int(QLEN["mm_Afg3l1"])),
      ("hs_AFG3L2", "AFG3L2", "Human AFG3L2 protein on\nits own gene (chr18)", 0.0, int(QLEN["hs_AFG3L2"]))]
for q, loc, lab, y0, L in TR:
    h = TH[(TH["query"] == q) & (TH.locus == loc)].sort_values("bitscore", ascending=False)
    ax.add_patch(Rectangle((1, y0 - 0.02), L, 0.04, fc=PAL["light"], ec="none"))
    kept = []
    for r in h.itertuples():   # a hit is secondary if 40% or more of it overlaps a stronger hit on the protein
        ov = max([min(r.qend, b) - max(r.qstart, a) + 1 for a, b in kept] + [0])
        secondary = ov >= 0.4 * (r.qend - r.qstart + 1)
        if not secondary:
            kept.append((r.qstart, r.qend))
        ax.add_patch(Rectangle((r.qstart, y0 - 0.13), r.qend - r.qstart + 1, 0.26,
                               fc=PAL["blue_light"] if secondary else PAL["blue"], ec="white", lw=0.3,
                               zorder=1.5 if secondary else 2))
        if loc == "AFG3L1P" and isinstance(r.stop_qpos, str) and r.stop_qpos:
            for st in map(int, r.stop_qpos.split(";")):
                ax.plot([st, st], [y0 - 0.2, y0 + 0.2], color=INK, lw=1.0, zorder=4)
                ax.text(st, y0 + 0.24, "stop", ha="center", va="bottom", fontsize=6)
    for r in FC[(FC["query"] == q) & (FC.locus == loc)].itertuples():
        xm = (r.q_from + r.q_to) / 2
        ax.plot([xm], [y0 - 0.22], marker="^", ms=3.5, color=INK, zorder=4)
        ax.text(xm, y0 - 0.3, "frame change", ha="center", va="top", fontsize=6)
    ax.text(-20, y0, lab, ha="right", va="center", fontsize=6)
ax.text(800, 1.0 - 0.36, f"{N['afg3l1p_coverage_pct']:.0f}% of protein", ha="right", va="top", fontsize=6)
ax.text(800, -0.36, f"{N['control_afg3l2_coverage_pct']:.0f}% of protein", ha="right", va="top", fontsize=6)
ax.set_xlim(1, 800); ax.set_ylim(-0.55, 1.45)
ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_xticks([1, 200, 400, 600, 800])
ax.set_xlabel("Protein residue")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-30)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
