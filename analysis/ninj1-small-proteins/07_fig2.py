#!/usr/bin/env python3
"""Figure 2: the NINJ1-locus associations do not replicate on the affinity platforms measured in the same donors.
(A) Effect of each trans pQTL on mass spectrometry against its effect on Olink or SomaLogic (aligned to the mass
spectrometry direction); (B) share of look-ups that replicate, for all look-ups and for those whose assays agree
across donors (Spearman correlation above 0.3); (C) that correlation for the NINJ1-locus and other look-ups.
Reads results/affinity_rows.tsv and numbers.json; writes figures/fig2.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SITE, REPO

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
MINUS = "\u2212"
HIT_C, REP_C, NON_C = PAL["magenta"], PAL["blue"], PAL["mid"]
A = pd.read_csv(RES / "affinity_rows.tsv", sep="\t")
A["abs_ms"] = A["BETA.mass.spec"].abs()
fig = new_figure(height_mm=56)

# ------------------------------------------------------------------ A: effect sizes on the two kinds of platform
axA = mm_axes(fig, 13, 11, 52, 40)
o = A[~A.ninj1]
axA.plot([0, 1.6], [0, 1.6], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axA.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
axA.scatter(o[~o.replicates].abs_ms, o[~o.replicates].aligned_beta_aff, s=6, color=NON_C, lw=0, zorder=2,
            label=f"Other trans, not replicated ({int((~o.replicates).sum())})")
axA.scatter(o[o.replicates].abs_ms, o[o.replicates].aligned_beta_aff, s=6, color=REP_C, lw=0, zorder=3,
            label=f"Other trans, replicated ({int(o.replicates.sum())})")
h = A[A.ninj1]
axA.scatter(h.abs_ms, h.aligned_beta_aff, s=8, color=HIT_C, lw=0, zorder=4,
            label=f"{gene('NINJ1')} locus ({len(h)}; none replicated)")
clip = (o.abs_ms > 1.95) | (o.aligned_beta_aff > 1.6) | (o.aligned_beta_aff < -0.5)
if clip.any():
    raise ValueError(f"{int(clip.sum())} look-ups fall outside the plotted range")
axA.set_xlim(0.15, 1.95)
axA.set_ylim(-0.5, 2.25)
axA.spines["left"].set_bounds(-0.5, 1.6)
axA.set_xticks([0.5, 1.0, 1.5])
axA.set_yticks([-0.4, 0, 0.4, 0.8, 1.2, 1.6])
axA.set_yticklabels([MINUS + "0.4", "0", "0.4", "0.8", "1.2", "1.6"])
axA.set_xlabel("Mass spectrometry effect (SD per allele)")
axA.set_ylabel("Affinity effect, same direction (SD)")
axA.legend(loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.1, markerscale=1.3)
style_axes(axA)
panel_letter(fig, axA, "A", dx_mm=-12, dy_mm=2)

# ------------------------------------------------------------------ B: replication rates
axB = mm_axes(fig, 85, 11, 34, 40)
cats = [("All\nlook-ups", N["ninj1_replicate"], N["ninj1_lookups"], N["other_replicate"], N["other_lookups"]),
        ("Assays agree\n(\u03c1 > 0.3)", N["ninj1_rho_gt03_replicate"], N["ninj1_rho_gt03"],
         N["other_rho_gt03_replicate"], N["other_rho_gt03"])]
w = 0.36
for i, (lab, k1, n1, k2, n2) in enumerate(cats):
    for dx, k, n, c in ((-w / 2 - 0.02, k1, n1, HIT_C), (w / 2 + 0.02, k2, n2, PAL["ink2"])):
        v = 100 * k / n
        axB.bar(i + dx, v, width=w, color=c, lw=0, zorder=2)
        axB.text(i + dx, v + 2, f"{k}/{n}", fontsize=5.5, ha="center", va="bottom")
axB.set_xticks([0, 1])
axB.set_xticklabels([c[0] for c in cats], fontsize=6)
axB.tick_params(axis="x", length=0)
axB.set_xlim(-0.6, 1.6)
axB.set_ylim(0, 80)
axB.set_yticks([0, 20, 40, 60, 80])
axB.set_ylabel("Look-ups that replicate (%)")
axB.scatter([], [], marker="s", s=12, color=HIT_C, label=f"{gene('NINJ1')} locus")
axB.scatter([], [], marker="s", s=12, color=PAL["ink2"], label="Other trans")
axB.legend(loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.1)
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-12, dy_mm=2)

# ------------------------------------------------------------------ C: do the two kinds of assay see the same protein?
axC = mm_axes(fig, 138, 11, 30, 40)
rng = np.random.default_rng(1)
for i, (d, c) in enumerate(((A[A.ninj1], HIT_C), (A[~A.ninj1], PAL["ink2"]))):
    x = i + rng.uniform(-0.22, 0.22, len(d))
    axC.scatter(x, d["Spearman corr."], s=4, color=c, lw=0, alpha=0.8, zorder=2)
    m = d["Spearman corr."].median()
    axC.plot([i - 0.32, i + 0.32], [m, m], color=INK, lw=1.0, zorder=3)
    axC.text(i + 0.36, m, f"{m:.2f}", fontsize=5.5, ha="left", va="center")
axC.axhline(0.3, color=PAL["light"], lw=0.5, zorder=0)
axC.set_xticks([0, 1])
axC.set_xticklabels([f"{gene('NINJ1')}\nlocus", "Other\ntrans"], fontsize=6)
axC.tick_params(axis="x", length=0)
axC.set_xlim(-0.5, 1.7)
axC.set_ylim(-0.4, 1.0)
axC.set_yticks([-0.4, 0, 0.4, 0.8])
axC.set_yticklabels([MINUS + "0.4", "0", "0.4", "0.8"])
axC.set_ylabel("MS vs affinity correlation (\u03c1)")
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-12, dy_mm=2)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print(f"wrote {FIG / 'fig2'} and {SITE / 'fig2.png'}")
