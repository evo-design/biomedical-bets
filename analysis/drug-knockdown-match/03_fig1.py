#!/usr/bin/env python3
"""Figure 1: drug signatures against knockdown of their annotated targets, with the knockdown ceiling.

Reads results/ (pairs.tsv, ceiling_pairs.tsv, ceiling_directional.tsv, pair_context.tsv, subsets.tsv,
proteasome_vs_rpe1.tsv) and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to
site/assets/figures/drug-knockdown-match/.
"""
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import DATA  # noqa: E402

TEST = os.environ.get("BB_TEST", "0") == "1"
RES = (DATA / "drug-knockdown-match" / "test") if TEST else (HERE / "results")
NUM = json.load(open((RES / "numbers.json") if TEST else (HERE / "numbers.json")))
FIG = (DATA / "drug-knockdown-match" / "test_fig") if TEST else (HERE / "figures")
SITE = REPO / "site" / "assets" / "figures" / "drug-knockdown-match"

pairs = pd.read_csv(RES / "pairs.tsv", sep="\t")
gs = pd.read_csv(RES / "ceiling_pairs.tsv", sep="\t")
gd = pd.read_csv(RES / "ceiling_directional.tsv", sep="\t")
pc = pd.read_csv(RES / "pair_context.tsv", sep="\t")
sub = pd.read_csv(RES / "subsets.tsv", sep="\t").set_index("subset")
prot = pd.read_csv(RES / "proteasome_vs_rpe1.tsv", sep="\t")

C_DRUG = PAL["magenta"]
C_KD = PAL["blue"]
C_NULL = PAL["mid"]
rng = np.random.default_rng(0)

fig = new_figure(height_mm=112)


# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 6, 64, 44, 42)
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")


def box(x, y, w, h, text, fc):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05,rounding_size=0.4", fc=fc, ec="none", clip_on=False))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6, color=INK, linespacing=1.15)


box(0.0, 6.9, 4.4, 2.7, "Drug, 24 h\n(50 cancer lines)", PAL["magenta_light"])
box(5.6, 6.9, 4.4, 2.7, "CRISPRi of its\nannotated target\n(several days)", PAL["blue_light"])
box(5.6, 0.6, 4.4, 2.7, "CRISPRi of the\nsame target,\nother line", PAL["blue_light"])
ax.annotate("", xy=(5.45, 8.25), xytext=(4.55, 8.25),
            arrowprops=dict(arrowstyle="<->", color=C_DRUG, lw=0.9, shrinkA=0, shrinkB=0))
ax.annotate("", xy=(7.8, 3.45), xytext=(7.8, 6.75),
            arrowprops=dict(arrowstyle="<->", color=C_KD, lw=0.9, shrinkA=0, shrinkB=0))
ax.text(4.6, 6.55, "Drug against\nknockdown", ha="center", va="top", fontsize=6, color=INK)
ax.text(8.1, 5.1, "Ceiling", ha="left", va="center", fontsize=6, color=INK)
ax.text(2.4, 1.95, "Score: enrichment of a\nknockdown's top 50 up\nand 50 down genes in\nthe ranked partner profile",
        ha="center", va="center", fontsize=5.5, color=INK, linespacing=1.15)
panel_letter(fig, ax, "A", dx_mm=-5)


# ---------------------------------------------------------------- B: connectivity distributions
ax = mm_axes(fig, 64, 66, 44, 40)
style_axes(ax)
groups = [
    ("Drug\nagainst\ntarget", pairs.score.dropna().to_numpy(), C_DRUG),
    ("Single-\ntarget\ndrugs", pairs[pairs.n_targets == 1].score.dropna().to_numpy(), PAL["magenta_light"]),
    ("Knock-\ndown\nceiling", gs.score.dropna().to_numpy(), C_KD),
    ("Ceiling\nacross\nlabs", gs[gs.cross_lab].score.dropna().to_numpy(), PAL["blue_light"]),
]
for i, (lab, v, col) in enumerate(groups):
    x = i + rng.uniform(-0.28, 0.28, v.size)
    ax.scatter(x, v, s=3.5, color=col, lw=0, alpha=0.85, zorder=2)
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    ax.plot([i - 0.36, i + 0.36], [med, med], color=INK, lw=1.0, zorder=3)
    ax.plot([i, i], [q1, q3], color=INK, lw=0.6, zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[0] for g in groups], fontsize=5.5, linespacing=1.1)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylabel("Connectivity score")
panel_letter(fig, ax, "B")


# ---------------------------------------------------------------- C: retrieval
ax = mm_axes(fig, 124, 66, 44, 40)
style_axes(ax)
x = np.linspace(0, 1, 401)
for v, col, lab in [(gd.frac_rank.dropna().to_numpy(), C_KD, "Knockdown ceiling"),
                    (pairs.frac_rank.dropna().to_numpy(), C_DRUG, "Drug against target"),
                    (pairs.rand_frac_rank.dropna().to_numpy(), C_NULL, "Drug against random target")]:
    y = [(v <= t).mean() for t in x]
    ax.plot(x, y, color=col, lw=1.0, label=lab)
ax.plot([0, 1], [0, 1], color=PAL["mid"], lw=0.5, ls="--")
ax.axvline(0.05, color=PAL["light"], lw=0.5)
ax.set_xlim(0, 1); ax.set_ylim(0, 1.0)
ax.set_xlabel("Rank of the target among all knockdowns\n(fraction, 0 = best)")
ax.set_ylabel("Cumulative fraction of pairs")
ax.legend(loc="lower right", fontsize=5.5)
panel_letter(fig, ax, "C")


# ---------------------------------------------------------------- D: bortezomib against all RPE1 knockdowns
ax = mm_axes(fig, 14, 13, 44, 38)
style_axes(ax)
b = prot[(prot.drug == "Bortezomib") & (prot.dose == "0.05uM")].sort_values("rank")
other = b[~b.knockdown.str.startswith("PSM")]
psm = b[b.knockdown.str.startswith("PSM") & (b.knockdown != "PSMB5")]
p5 = b[b.knockdown == "PSMB5"]
ax.scatter(other["rank"], other.score, s=2.5, color=C_NULL, lw=0, zorder=2)
ax.scatter(psm["rank"], psm.score, s=7, color=C_KD, lw=0, zorder=3, label="Other proteasome genes")
ax.scatter(p5["rank"], p5.score, s=16, color=C_DRUG, lw=0, zorder=4, label=gene("PSMB5"))
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=1)
ax.set_xscale("log")
ax.set_xlabel("Rank among RPE1 knockdowns")
ax.set_ylabel("Connectivity with\nbortezomib 0.05 µM")
ax.legend(loc="lower left", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-11)


# ---------------------------------------------------------------- E: target-level paired comparison
ax = mm_axes(fig, 72, 13, 38, 38)
style_axes(ax)
td = pairs.groupby("target").score.median()
tg = gs.groupby("target").score.median()
both = td.index.intersection(tg.index)
ax.scatter(tg[both], td[both], s=6, color=C_DRUG, lw=0, alpha=0.9, zorder=3)
lo, hi = -0.35, 0.8
ax.plot([lo, hi], [lo, hi], color=PAL["mid"], lw=0.5, ls="--", zorder=1)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
for t in td[both].sort_values(ascending=False).index[:2]:   # the two targets with the highest drug scores
    if t in both:
        ax.annotate(gene(t), (tg[t], td[t]), xytext=(4, 0), textcoords="offset points", fontsize=5.5, va="center")
ax.set_xlabel("Knockdown ceiling (median per target)")
ax.set_ylabel("Drug against target\n(median per target)")
panel_letter(fig, ax, "E", dx_mm=-11)


# ---------------------------------------------------------------- F: subsets
ax = mm_axes(fig, 140, 13, 28, 38)
style_axes(ax)
rows = [("All pairs", "all pairs"), ("Single-target drugs", "single-target drugs"),
        ("Strong knockdowns", "strong knockdowns"), ("Reproducible responses", "reproducible drug responses"),
        ("Same line (HepG2)", "same line (HepG2)"), ("Ceiling across labs", "cross-laboratory ceiling")]
for i, (lab, key) in enumerate(rows):
    r = sub.loc[key]
    y = len(rows) - 1 - i
    if key != "cross-laboratory ceiling":
        ax.scatter([r.drug_median], [y], s=14, color=C_DRUG, lw=0, zorder=3)
    if np.isfinite(r.ceiling_median):
        ax.scatter([r.ceiling_median], [y], s=14, color=C_KD, lw=0, zorder=3)
    ax.axhline(y, color=PAL["faint"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--")
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.5)
ax.set_xlim(-0.1, 0.7)
ax.set_xlabel("Median connectivity")
panel_letter(fig, ax, "F", dx_mm=-27)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
if not TEST:
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
