#!/usr/bin/env python3
"""Figure 2: lineage consistency, partner dose and dependency, and how much partner mRNA one-copy loss removes."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
SITE = A.parents[1] / "site" / "assets" / "figures" / "arm-loss-paralogs"
lin = pd.read_csv(R / "lineage_effects.tsv", sep="\t")
per = pd.read_csv(R / "title_pairs_per_line.tsv", sep="\t")
foc = pd.read_csv(R / "focus_pairs.tsv", sep="\t").set_index(["A", "B"])
dos = pd.read_csv(R / "dosage_genes.tsv", sep="\t")
TITLE = [("CRKL", "CRK", "22q"), ("RBBP4", "RBBP7", "1p"), ("RBM26", "RBM27", "13q"), ("CUL4A", "CUL4B", "13q")]

fig = new_figure(height_mm=62)

# ---------------------------------------------------------------- A: change within each lineage
ax = mm_axes(fig, 27, 12, 30, 44)
style_axes(ax)
rng = np.random.default_rng(2)
for k, (a, b, arm) in enumerate(TITLE):
    d = lin[(lin["A"] == a) & (lin["B"] == b)]["d"].values
    yy = (len(TITLE) - 1 - k) + rng.uniform(-0.18, 0.18, len(d))
    ax.scatter(d, yy, s=6, c=np.where(d < 0, PAL["magenta"], PAL["mid"]), lw=0, zorder=3)
    ax.plot([np.median(d)] * 2, [len(TITLE) - 1 - k - 0.3, len(TITLE) - 1 - k + 0.3], color=INK, lw=1.0, zorder=4)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(range(len(TITLE)))
ax.set_yticklabels([f"{gene(a)} → {gene(b)}" for a, b, _ in TITLE][::-1], fontsize=5.8)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, len(TITLE) - 0.4)
ax.set_xlabel("Change within a lineage")
panel_letter(fig, ax, "A", dx_mm=-24)

# ---------------------------------------------------------------- B: partner mRNA against dependency on the paralog
x0 = 69
for k, (a, b, arm) in enumerate(TITLE):
    ax = mm_axes(fig, x0 + k * 18.5, 12, 14.5, 44)
    style_axes(ax)
    d = per[(per["A"] == a) & (per["B"] == b)].dropna(subset=["resid_expr_A", "resid_chronos_B"])
    for state, c, s in (("other", PAL["light"], 1.0), ("diploid", PAL["blue_light"], 1.2), ("loss", PAL["magenta"], 1.2)):
        v = d[d["state"] == state]
        ax.scatter(v["resid_expr_A"].clip(-2.9, 2.9), v["resid_chronos_B"], s=s, c=c, lw=0, zorder=2 if state == "other" else 3)
    sl, ic = np.polyfit(d["resid_expr_A"], d["resid_chronos_B"], 1)
    xs = np.array([d["resid_expr_A"].quantile(0.005), d["resid_expr_A"].quantile(0.995)])
    ax.plot(xs, ic + sl * xs, color=INK, lw=0.7, zorder=4)
    ax.set_xlim(-3, 3)
    ax.set_ylim(-1.7, 0.75)
    ax.set_title(f"{gene(a)} → {gene(b)}", fontsize=6.0, pad=2)
    if k == 0:
        ax.set_ylabel("Dependency score of the paralog\n(adjusted Chronos)")
        panel_letter(fig, ax, "B", dx_mm=-12)
    else:
        ax.set_yticklabels([])
    if k == 1:
        ax.set_xlabel("Partner mRNA (adjusted log2 TPM)", x=1.1)

# ---------------------------------------------------------------- C: mRNA left after one-copy loss, genome-wide and partners
ax = mm_axes(fig, 152, 12, 18, 44)
style_axes(ax)
v = dos["pct_remaining_linearTPM"].clip(upper=130)
ax.hist(v, bins=np.arange(10, 132, 5), color=PAL["mid2"], lw=0, zorder=2)
ax.axvline(dos["pct_expected_from_relcn"].median(), color=INK, lw=0.6, ls=(0, (3, 2)), zorder=3)
top = np.histogram(v, bins=np.arange(10, 132, 5))[0].max()
for k, (a, b, arm) in enumerate(TITLE):
    f = foc.loc[(a, b)]
    ax.scatter(f["pct_mrna_remaining_linearTPM"], top * (1.08 + 0.07 * k), s=9, c=PAL["magenta"], edgecolors=INK, lw=0.3, zorder=4)
ax.set_xlim(10, 132)
ax.set_ylim(0, top * 1.4)
ax.set_xlabel("mRNA left after\none-copy loss (%)")
ax.set_ylabel("Genes")
panel_letter(fig, ax, "C", dx_mm=-10)

audit_text(fig)
save(fig, str(A / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig2.png", SITE / "fig2.png")
print("wrote fig2; dosage axis range", float(dos["pct_expected_from_relcn"].min()), float(dos["pct_expected_from_relcn"].max()),
      float(dos["pct_remaining_linearTPM"].min()), float(dos["pct_remaining_linearTPM"].max()))
