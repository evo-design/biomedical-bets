#!/usr/bin/env python3
"""Figure 1: no gene loss tracks longer mass-adjusted lifespan; the scan finds the opposite direction, recovers a known
trait-linked loss, and is powered only for large effects; the genes nearest the threshold rest on false loss calls."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
SITE = A.parents[1] / "site" / "assets" / "figures" / A.name
N = json.load(open(A / "numbers.json"))
S = json.load(open(R / "scan_summary.json"))
qq = pd.read_csv(R / "qq_primary.tsv.gz", sep="\t")
spk = pd.read_csv(R / "power_spikein.tsv", sep="\t")
mde = pd.read_csv(R / "power_mde80.tsv.gz", sep="\t")
mar = pd.read_csv(R / "marine_scan.tsv.gz", sep="\t")
ref = pd.read_csv(R / "refseq_loss_check.tsv", sep="\t")
C_POS, C_NEG = PAL["magenta"], PAL["blue"]

fig = new_figure(height_mm=100)
H1, H2, Y1, Y2 = 34, 34, 58, 9

# ---------------------------------------------------------------- A: Q-Q plot
ax = mm_axes(fig, 12, Y1, 40, H1)
style_axes(ax)
for d, c, lab in [("neg", C_NEG, "Loss with shorter lifespan"), ("pos", C_POS, "Loss with longer lifespan")]:
    s = qq[qq.direction == d]
    ax.plot(-np.log10(s.p_null), -np.log10(s.p_obs), ".", ms=1.6, color=c, label=lab, rasterized=True)
lim = 9
ax.plot([0, lim], [0, lim], color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
ax.axhline(-np.log10(S["power"]["pstar"]), color=PAL["mid"], lw=0.5, zorder=0)
ax.text(0.2, -np.log10(S["power"]["pstar"]) + 0.25, "Detection threshold", fontsize=5.5, va="bottom")
ax.set_xlim(0, 4.6)
ax.set_ylim(0, lim)
ax.set_xlabel("Expected −log$_{10}$ P (simulated traits)")
ax.set_ylabel("Observed −log$_{10}$ P")
ax.legend(loc="upper left", fontsize=5.5, markerscale=3, handletextpad=0.2)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- B: genes at q <= 0.25 by direction and model
ax = mm_axes(fig, 84, Y1, 30, H1)
style_axes(ax)
models = [("primary", "Primary model"), ("u1", "Ancestral genes"), ("nofracl", "No loss-burden term"), ("massonly", "Mass only")]
yy = np.arange(len(models))[::-1]
for i, (k, lab) in enumerate(models):
    pos, neg = S[k]["pos_q25"], S[k]["neg_q25"]
    ax.barh(yy[i] + 0.18, neg, height=0.34, color=C_NEG)
    ax.barh(yy[i] - 0.18, max(pos, 0.0), height=0.34, color=C_POS)
    ax.text(neg + 4, yy[i] + 0.18, str(neg), va="center", fontsize=5.5)
    ax.text(pos + 4, yy[i] - 0.18, str(pos), va="center", fontsize=5.5)
ax.set_yticks(yy)
ax.set_yticklabels([m[1] for m in models])
ax.set_xlim(0, 300)
ax.set_xlabel("Genes at q ≤ 0.25")
ax.tick_params(axis="y", length=0)
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(color=C_NEG, label="Shorter"), Patch(color=C_POS, label="Longer")], loc="upper right",
          fontsize=5.5, handlelength=0.8, title="Loss with", title_fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-25)

# ---------------------------------------------------------------- C: power from planted effects
ax = mm_axes(fig, 127, Y1, 40, H1)
style_axes(ax)
ax.plot(spk.fold, 100 * spk.power, "-o", color=PAL["violet"], ms=2.5, lw=0.8)
ax.axhline(80, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.set_xscale("log")
ax.set_xticks([1.1, 1.25, 1.5, 2, 3])
ax.set_xticklabels(["1.1", "1.25", "1.5", "2", "3"])
ax.minorticks_off()
ax.set_ylim(0, 100)
ax.set_xlabel("Planted effect (fold longer lifespan)")
ax.set_ylabel("Detected (%)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: per-gene minimum detectable effect
ax = mm_axes(fig, 12, Y2, 40, H2)
style_axes(ax)
v = np.log10(mde.mde80_fold.values)
bins = np.linspace(np.log10(1.1), np.log10(5), 41)
ax.hist(np.clip(v, bins[0], bins[-1]), bins=bins, color=PAL["violet_mid"], lw=0)
ax.axvline(np.log10(N["mde_median"]), color=INK, lw=0.6)
ax.text(np.log10(N["mde_median"]) + 0.015, ax.get_ylim()[1] * 0.92, f"Median {N['mde_median']:.2f}", fontsize=5.5, va="top")
tk = [1.25, 1.5, 2, 3, 5]
ax.set_xticks(np.log10(tk))
ax.set_xticklabels(["1.25", "1.5", "2", "3", "≥5"])
ax.set_xlabel("Effect detectable with 80% power (fold)")
ax.set_ylabel("Genes")
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------------------------------------------------------- E: marine-trait control
ax = mm_axes(fig, 72, Y2, 40, H2)
style_axes(ax)
m = mar.dropna(subset=["t"])
ax.plot(m["rank"], m.t, color=PAL["mid"], lw=0.8)
pr = m[m.symbol == "PON1"].iloc[0]
ax.plot([pr["rank"]], [pr.t], "o", color=PAL["sage"], ms=3.5, zorder=3)
ax.annotate(gene("PON1"), (pr["rank"], pr.t), xytext=(pr["rank"] * 12, pr.t + 2.5), fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
ax.set_xscale("log")
ax.set_xlabel("Gene rank (marine scan)")
ax.set_ylabel("t (loss in marine species)")
ax.axhline(0, color=PAL["ink2"], lw=0.4)
panel_letter(fig, ax, "E", dx_mm=-10)

# ---------------------------------------------------------------- F: RefSeq check of the leading genes
ax = mm_axes(fig, 127, Y2, 40, H2)
style_axes(ax)
order = N["primary_pos_top3"] + [g for g in N["ul_pos_q10_genes"] if g not in N["primary_pos_top3"]]
order = [g for g in order if g in N["refseq_check"]]
yy = np.arange(len(order))[::-1]
for i, g in enumerate(order):
    c = N["refseq_check"][g]
    full, ann = c["full_length"], c["refseq_gene"]
    ax.barh(yy[i], c["called_lost"], color=PAL["light"], height=0.6)
    ax.barh(yy[i], ann, color=PAL["dusty"], height=0.6)
    ax.barh(yy[i], full, color=PAL["red"], height=0.6)
ax.set_yticks(yy)
ax.set_yticklabels([gene(g) for g in order])
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Species called lost")
ax.legend(handles=[Patch(color=PAL["red"], label="Full-length RefSeq protein"),
                   Patch(color=PAL["dusty"], label="RefSeq gene, partial or flagged"),
                   Patch(color=PAL["light"], label="No RefSeq gene")],
          loc="upper right", fontsize=5.2, handlelength=0.8, bbox_to_anchor=(1.02, 1.04))
panel_letter(fig, ax, "F", dx_mm=-14)

audit_text(fig)
save(fig, str(A / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(A / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
