#!/usr/bin/env python3
"""Figure 1: the NINJ1-locus targets are small proteins.
(A) Cumulative distribution of UniProt canonical length for the NINJ1-locus trans targets, the other trans targets
and all other measured protein groups; (B) medians of 10,000 control sets matched on technical features, against the
targets' median; (C) median target length of every trans cluster with at least 7 targets in the same study, and of
the proteins tied to the same locus by Olink in UKB-PPP.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SITE, REPO

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
HIT_C = PAL["magenta"]
fig = new_figure(height_mm=56)

# ------------------------------------------------------------------ A: cumulative length distributions
U = pd.read_csv(RES / "universe.tsv", sep="\t")
axA = mm_axes(fig, 12, 11, 54, 40)
groups = [(U[~U.hit], PAL["mid"], 1.0, f"Other proteins ({int((~U.hit).sum()):,})"),
          (U[U.other_trans], PAL["blue"], 1.0, f"Other trans targets ({int(U.other_trans.sum())})"),
          (U[U.hit], HIT_C, 1.4, f"{gene('NINJ1')}-locus targets ({int(U.hit.sum())})")]
for d, c, lw, lab in groups:
    x = np.sort(d.aa.values)
    y = np.arange(1, len(x) + 1) / len(x)
    axA.step(np.r_[x[0], x], np.r_[0, y], where="post", color=c, lw=lw, label=lab, zorder=3)
axA.set_xscale("log")
xmax = max(5000, U.aa.max() * 1.2)  # upper limit from the data, so the longest proteins (titin, 34,350 aa) are drawn
assert U.aa.min() > 30, "a protein is shorter than the lower x limit"
axA.set_xlim(30, xmax)
ticks = [t for t in (30, 100, 300, 1000, 3000, 10000, 30000) if t <= xmax]
axA.set_xticks(ticks)
axA.set_xticklabels([f"{t:,}" for t in ticks])
axA.minorticks_off()
axA.set_ylim(0, 1.02)
axA.spines["left"].set_bounds(0, 1)
axA.set_yticks([0, 0.25, 0.5, 0.75, 1])
axA.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
axA.axhline(0.5, color=PAL["light"], lw=0.5, zorder=1)
axA.set_xlabel("Canonical length (amino acids)")
axA.set_ylabel("Cumulative fraction")
axA.legend(loc="lower right", bbox_to_anchor=(1.03, 0.0), fontsize=5.5, handlelength=1.2)
style_axes(axA)
panel_letter(fig, axA, "A", dx_mm=-11, dy_mm=2)

# ------------------------------------------------------------------ B: technically matched control sets
S = pd.read_csv(RES / "strat_medians.tsv", sep="\t")
axB = mm_axes(fig, 80, 11, 38, 40)
bins = np.arange(150, 452, 6)
axB.hist(S.median_aa, bins=bins, color=PAL["blue_light"], edgecolor="white", lw=0.2, zorder=2)
ymax = axB.get_ylim()[1]
obs = N["hits_median_aa"]
axB.plot([obs, obs], [0, ymax * 0.82], color=HIT_C, lw=1.4, zorder=3)
axB.text(obs + 5, ymax * 0.80, f"{gene('NINJ1')}-locus\ntargets, {obs:.0f}", fontsize=5.5, ha="left", va="top")
axB.text(N["strat_median_of_medians"], ymax * 1.02, f"Matched controls,\nmedian {N['strat_median_of_medians']:.0f}",
         fontsize=5.5, ha="center", va="bottom")
axB.set_xlim(150, 450)
axB.set_ylim(0, ymax * 1.25)
axB.spines["left"].set_bounds(0, ymax)
axB.set_yticks([t for t in axB.get_yticks() if 0 <= t <= ymax])
axB.set_xticks([150, 200, 250, 300, 350, 400, 450])
axB.set_xticklabels(["150", "", "250", "", "350", "", "450"])
axB.set_xlabel("Median length per control set (aa)")
axB.set_ylabel(f"Control sets (of {N['strat_draws']:,})")
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-11, dy_mm=2)

# ------------------------------------------------------------------ C: other trans clusters and the Olink view
C = pd.read_csv(RES / "clusters.tsv", sep="\t")
C = C.sort_values("median_aa").reset_index(drop=True)
axC = mm_axes(fig, 140, 11, 30, 40)
rows = [(f"{gene(r.lead_gene)} ({r.groups})", r.median_aa, HIT_C if r.ninj1 else PAL["blue"]) for r in C.itertuples()]
n = len(rows)
ys = np.arange(n)[::-1] + 1.4
for (lab, m, c), y in zip(rows, ys):
    axC.plot([0, m], [y, y], color=PAL["light"], lw=0.6, zorder=1)
    axC.scatter([m], [y], s=16, color=c, lw=0, zorder=3)
yU = 0
axC.plot([0, N["ukbppp_targets_median_aa"]], [yU, yU], color=PAL["light"], lw=0.6, zorder=1)
axC.scatter([N["ukbppp_rest_median_aa"]], [yU], s=14, facecolor="white", edgecolor=PAL["ink2"], lw=0.6, zorder=2)
axC.scatter([N["ukbppp_targets_median_aa"]], [yU], s=16, color=PAL["violet"], lw=0, zorder=3)
axC.axvline(N["others_median_aa"], ymin=0.22, ymax=1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axC.set_yticks(list(ys) + [yU])
axC.set_yticklabels([r[0] for r in rows] + [f"{gene('NINJ1')}, Olink ({N['ukbppp_targets']})"], fontsize=5.5)
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_xlim(0, 950)
axC.set_ylim(-0.7, n + 1.0)
axC.set_xticks([0, 300, 600, 900])
axC.set_xlabel("Median target length (aa)")
axC.text(N["others_median_aa"], n + 0.75, "Other MS\nproteins", fontsize=5, ha="center", va="bottom")
style_axes(axC)
axC.spines["left"].set_visible(False)
panel_letter(fig, axC, "C", dx_mm=-23, dy_mm=2)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print(f"wrote {FIG / 'fig1'} and {SITE / 'fig1.png'}")
