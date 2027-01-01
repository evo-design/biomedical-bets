#!/usr/bin/env python3
"""Figure 1: the proposed allele-comparing sensor, and how few genes keep their allele ratio tight enough for it.

Reads results/ tables and numbers.json only. Writes figures/fig1.{pdf,png} and site/assets/figures/loh-allele-sensor/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

R = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "loh-allele-sensor" / "fig1.png"
N = json.load(open(HERE / "numbers.json"))["decide (03_decide.py)"]
cand = pd.read_csv(R / "candidates_D1.tsv", sep="\t", index_col=0)
raw = pd.read_csv(R / "rawcheck_D1.tsv", sep="\t")
RP, OTHER = PAL["magenta"], PAL["blue"]
ALA, ALB = PAL["blue"], PAL["peach"]

fig = new_figure(height_mm=64)

# ------------------------------------------------------------------ A: schematic of the proposal
axA = mm_axes(fig, 0, 2, 50, 58)
axA.set_xlim(0, 50)
axA.set_ylim(0, 58)
axA.set_aspect("equal")
axA.axis("off")
DASH = (0, (2, 1.2))


def rna(ax, x, y, col):
    xs = np.linspace(0, 4.0, 30)
    ax.plot(x + xs, y + 0.42 * np.sin(xs * 3.1), color=col, lw=1.0, solid_capstyle="round")


def arm(ax, x, y, sign):
    ax.add_patch(FancyBboxPatch((x, y), 4.4, 3.0, boxstyle="round,pad=0,rounding_size=0.7", fc="white", ec=INK,
                                lw=0.5, ls=DASH))
    ax.text(x + 2.2, y + 1.5, sign, ha="center", va="center", fontsize=6)


def cell(ax, cx, cy, both, label):
    ax.add_patch(FancyBboxPatch((cx - 11, cy - 8.5), 22, 17, boxstyle="round,pad=0,rounding_size=3.5",
                                fc=PAL["faint"], ec=INK, lw=0.6))
    rna(ax, cx - 10, cy + 2.4, ALA)
    rna(ax, cx - 10, cy + 4.4, ALA)
    if both:
        rna(ax, cx - 10, cy - 3.6, ALB)
        rna(ax, cx - 10, cy - 5.6, ALB)
    arm(ax, cx - 4.4, cy + 1.9, "+")
    arm(ax, cx - 4.4, cy - 4.9, "\u2212")
    ax.add_patch(FancyArrowPatch((cx + 0.2, cy + 3.4), (cx + 4.4, cy + 0.9), arrowstyle="-|>", mutation_scale=4,
                                 lw=0.5, color=INK, ls=DASH))
    ax.add_patch(FancyArrowPatch((cx + 0.2, cy - 3.4), (cx + 4.4, cy - 0.9), arrowstyle="-[", mutation_scale=2,
                                 lw=0.5, color=INK, ls=DASH))
    ax.add_patch(Circle((cx + 7.2, cy), 1.9, fc=PAL["violet"] if not both else "white", ec=INK, lw=0.5,
                        ls="-" if not both else DASH))
    ax.text(cx, cy - 10.0, label, ha="center", va="top", fontsize=6, linespacing=1.15)


cell(axA, 12, 31, True, "Normal cell:\nA \u2212 B \u2248 0, off")
cell(axA, 37.5, 31, False, "Cell with LOH:\nA \u2212 B > 0, on")
rna(axA, 1.0, 52.0, ALA)
axA.text(6.2, 52.0, "allele A RNA", fontsize=6, va="center")
rna(axA, 26.0, 52.0, ALB)
axA.text(31.2, 52.0, "allele B RNA", fontsize=6, va="center")
arm(axA, 0.8, 45.0, "")
axA.text(6.2, 46.5, "sensor arm", fontsize=6, va="center")
axA.add_patch(Circle((28.0, 46.5), 1.6, fc=PAL["violet"], ec=INK, lw=0.5))
axA.text(31.2, 46.5, "payload", fontsize=6, va="center")
panel_letter(fig, axA, "A", dx_mm=0.5, dy_mm=-2.0)

# ------------------------------------------------------------------ B: 6 h tail against human expression
axB = mm_axes(fig, 62, 13, 33, 46)
style_axes(axB)
F = cand.F_I6.clip(lower=1e-6)
rp = cand.rp_gene.astype(bool)
axB.scatter(cand.tpm_10th[~rp], F[~rp], s=5, color=OTHER, lw=0, alpha=0.8, label="other genes", zorder=3)
axB.scatter(cand.tpm_10th[rp], F[rp], s=7, color=RP, lw=0, label="ribosomal protein", zorder=4)
axB.set_xscale("log")
axB.set_yscale("log")
axB.axhline(0.01, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axB.axvline(400, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axB.set_xlim(40, 6000)
axB.set_ylim(5e-7, 1.0)
axB.set_yticks([1e-6, 1e-4, 1e-2, 1])
axB.set_yticklabels(["\u2264 0.0001", "0.01", "1", "100"])
axB.set_xlabel("Human expression (TPM)")
axB.set_ylabel("Cells beyond 2:1, 6 h average (%)")
axB.legend(loc="lower left", fontsize=6, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, axB, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: counts under each estimate
axC = mm_axes(fig, 106, 13, 26, 46)
style_axes(axC)
labs = [("S_rate", "Snap-\nshot"), ("S_mol", "With\nmole-\ncules"), ("I6", "6 h"), ("I24", "24 h")]
x = np.arange(len(labs))
rpn = np.array([N[f"D1_count_{k}_rp"] for k, _ in labs])
oth = np.array([N[f"D1_count_{k}_nonrp"] for k, _ in labs])
axC.bar(x, rpn, width=0.65, color=RP, lw=0, label="ribosomal\nprotein")
axC.bar(x, oth, bottom=rpn, width=0.65, color=OTHER, lw=0, label="other")
for xi, t in zip(x, rpn + oth):
    axC.text(xi, t + 1.0, f"{t}", ha="center", va="bottom", fontsize=6)
axC.set_xticks(x)
axC.set_xticklabels([l for _, l in labs], fontsize=5.5)
axC.set_xlim(-0.6, len(labs) - 0.4)
axC.set_ylim(0, 65)
axC.set_ylabel(f"Quiet genes (of {N['D1_candidates']})")
axC.legend(loc="upper left", fontsize=6, borderaxespad=0.1, handlelength=0.8)
panel_letter(fig, axC, "C", dx_mm=-9)

# ------------------------------------------------------------------ D: model-free check in deeply sampled cells
axD = mm_axes(fig, 147, 13, 24.5, 46)
style_axes(axD)
d = raw[raw.nmin == 100]
q = d[d.qualifier_I6]
o = d[~d.qualifier_I6]
rng = np.random.default_rng(3)
# colors as in B: ribosomal-protein genes magenta, other genes blue
groups = [(0, q, "F_Srate"), (1, q, "raw_frac_beyond"), (2, o, "raw_frac_beyond")]
for xi, sub, col_name in groups:
    v = np.clip(sub[col_name].values, 1e-5, None)
    cols = np.where(sub.rp.astype(bool).values, RP, OTHER)
    axD.scatter(xi + rng.uniform(-0.18, 0.18, len(v)), v, s=6, c=cols, lw=0, zorder=3)
    axD.plot([xi - 0.28, xi + 0.28], [np.median(v)] * 2, color=INK, lw=0.8, zorder=4)
axD.set_yscale("log")
axD.axhline(0.01, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axD.set_ylim(8e-6, 1.0)
axD.set_yticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1])
axD.set_yticklabels(["\u2264 0.001", "0.01", "0.1", "1", "10", "100"])
axD.set_xticks([0, 1, 2])
axD.set_xticklabels(["Quiet,\nfit", "Quiet,\nraw", "Other,\nraw"], fontsize=5.5)
axD.set_xlim(-0.5, 2.5)
axD.set_ylabel("Cells beyond 2:1, snapshot (%)")
panel_letter(fig, axD, "D", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
