"""Figure 1 for organ-clock-coupling.

A  Design: per-tissue transcriptomic clocks, out-of-fold age gaps, and their correlation across donors for organ pairs.
B  Distribution of the 632 cross-organ pair correlations (model T) against each pair's decade-binning floor.
C  Pair correlations before (T) and after (TC) adding seven compartment scores.
D  Mean pair correlation by clock model, with floors and median clock accuracy.
E  Mean pair correlation (T and TC) in subsets of donors by death circumstance and processing batch, with the all-donor
   T mean over the same pairs as a reference tick.
Writes figures/fig1.{pdf,png} and the site PNG. Reads only results/ and numbers.json.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = str(HERE / "figures" / "fig1")
SITE = REPO / "site" / "assets" / "figures" / "organ-clock-coupling" / "fig1.png"
N = json.load(open(HERE / "numbers.json"))
P = pd.read_csv(RES / "pairs.tsv", sep="\t")
CT, CC, CF = PAL["blue"], PAL["violet"], PAL["mid"]

fig = new_figure(height_mm=100)

# ---------------- A: design
axA = mm_axes(fig, 2, 54, 62, 42)
axA.set_xlim(0, 62)
axA.set_ylim(0, 42)
axA.axis("off")
organs = [("Organ 1", 34, PAL["blue_light"]), ("Organ 2", 21, PAL["violet_light"]), ("Organ 3", 8, PAL["sage_light"])]
for lab, y, col in organs:
    axA.add_patch(FancyBboxPatch((1, y - 3.2), 10, 6.4, boxstyle="round,pad=0.3,rounding_size=1.5", fc=col,
                                 ec=PAL["ink2"], lw=0.5))
    axA.text(6, y, lab, ha="center", va="center", fontsize=5.5)
    axA.add_patch(FancyArrowPatch((11.8, y), (16.5, y), arrowstyle="-|>", mutation_scale=5, lw=0.5, color=PAL["ink2"]))
    axA.text(17.2, y, "clock", ha="left", va="center", fontsize=5.5)
    axA.add_patch(FancyArrowPatch((24.2, y), (28.5, y), arrowstyle="-|>", mutation_scale=5, lw=0.5, color=PAL["ink2"]))
    axA.text(29.2, y, "age gap", ha="left", va="center", fontsize=5.5)
axA.text(4.5, 41.5, "Same donors", ha="left", va="top", fontsize=6)
axA.text(29.2, 41.5, "Adjusted", ha="left", va="top", fontsize=6)
# schematic scatter of two age gaps across donors (simulated, not data)
sx = mm_axes(fig, 46, 62, 15, 15)
rng = np.random.default_rng(4)
z = rng.normal(size=(60, 2))
x, y = z[:, 0], 0.35 * z[:, 0] + np.sqrt(1 - 0.35 ** 2) * z[:, 1]
sx.scatter(x, y, s=1.2, color=PAL["ink2"], lw=0)
sx.set_xticks([])
sx.set_yticks([])
sx.set_xlabel("Gap, organ 1", fontsize=5, labelpad=1)
sx.set_ylabel("Gap, organ 2", fontsize=5, labelpad=1)
for s in ("top", "right"):
    sx.spines[s].set_visible(False)
axA.text(53, 41.5, "Pearson r", ha="center", va="top", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-1.5, dy_mm=-2.5)

# ---------------- B: pair correlations against floors
axB = mm_axes(fig, 78, 58, 44, 36)
style_axes(axB)
bins = np.linspace(-0.3, 0.52, 42)  # 0.02 wide; spans every pair (min r about -0.26)
axB.hist(P.floor_T, bins=bins, color=CF, edgecolor="none", label="Binning floor")
axB.hist(P.r_T, bins=bins, color=CT, edgecolor="none", alpha=0.85, label="Observed")
axB.axvline(N["T"]["mean_r"], color=PAL["blue_dark"], lw=0.7, ls="--")
axB.axvline(0, color=PAL["ink2"], lw=0.4)
ymax = axB.get_ylim()[1]
axB.text(N["T"]["mean_r"] + 0.015, ymax * 0.97, f"mean +{N['T']['mean_r']:.3f}", fontsize=5.5, va="top")
axB.set_xlabel("Cross-organ r of age gaps (T)")
axB.set_ylabel("Organ pairs")
axB.legend(loc="center right", fontsize=5.5, frameon=False, bbox_to_anchor=(1.02, 0.55))
panel_letter(fig, axB, "B", dx_mm=-10)

# ---------------- C: T vs TC
axC = mm_axes(fig, 134, 58, 34, 36)
style_axes(axC)
axC.scatter(P.r_T, P.r_TC, s=1.5, color=CC, lw=0, alpha=0.7)
lim = (-0.3, 0.52)  # spans every pair in both models
axC.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls="--")
axC.axhline(0, color=PAL["light"], lw=0.4, zorder=0)
axC.axvline(0, color=PAL["light"], lw=0.4, zorder=0)
axC.set_xlim(lim)
axC.set_ylim(lim)
axC.set_xlabel("r, technical covariates (T)")
axC.set_ylabel("r, plus compartments (TC)")
axC.text(-0.27, 0.48, f"{N['TC_retained_pct']}% of mean kept", fontsize=5.5, va="top")
panel_letter(fig, axC, "C", dx_mm=-10)

# ---------------- D: clock models
axD = mm_axes(fig, 14, 10, 62, 34)
style_axes(axD, grid=True)
mods = [("T", "T"), ("TC", "TC"), ("Par250", "Organ-enriched\n250 genes"), ("Rand250", "Random\n250 genes")]
xs = np.arange(len(mods))
w = 0.36
for i, (k, lab) in enumerate(mods):
    axD.bar(i - w / 2, N[k]["mean_r"], w, color=CT if k in ("T", "Rand250", "Par250") else CC, edgecolor="none",
            )
    axD.bar(i + w / 2, N[k]["mean_floor"], w, color=CF, edgecolor="none", label="Binning floor" if i == 0 else None)
    axD.text(i - w / 2, N[k]["mean_r"] + 0.003, f"{N[k]['mean_r']:.3f}", ha="center", va="bottom", fontsize=5)
axD.set_xticks(xs)
axD.set_xticklabels([f"{m[1]}\n{'' if chr(10) in m[1] else chr(10)}clock r {N[m[0]]['median_clock_r']:.2f}"
                     for m in mods], fontsize=5.5)
axD.tick_params(axis="x", length=0)
axD.set_ylim(0, 0.14)
axD.set_ylabel("Mean cross-organ r")
axD.legend(loc="upper right", fontsize=5.5, frameon=False)
panel_letter(fig, axD, "D", dx_mm=-12)

# ---------------- E: subsets
axE = mm_axes(fig, 96, 10, 72, 34)
style_axes(axE, grid=True)
subs = [("all", "All donors", N["n_pairs"]), ("fast", "Fast death\n(Hardy 1-2)", N["fast"]["n_pairs"]),
        ("slow", "Slow death\n(Hardy 3-4)", N["slow"]["n_pairs"]),
        ("vent", "Ventilator\n(Hardy 0)", N["vent"]["n_pairs"]),
        ("diffbatch", "Different\nbatches", N["diffbatch"]["n_pairs"])]
for i, (k, lab, npairs) in enumerate(subs):
    t = N["T"]["mean_r"] if k == "all" else N[k]["T_mean_r"]
    c = N["TC"]["mean_r"] if k == "all" else N[k]["TC_mean_r"]
    axE.bar(i - w / 2, t, w, color=CT, edgecolor="none", label="T" if i == 0 else None)
    axE.bar(i + w / 2, c, w, color=CC, edgecolor="none", label="TC" if i == 0 else None)
    if k != "all":   # the subsets cover different pairs, so mark the all-donor T mean over the same pairs
        axE.plot([i - w, i], [N[k]["T_all_same_pairs"]] * 2, color=PAL["ink"], lw=1, solid_capstyle="butt",
                 label="T, all donors, same pairs" if k == "fast" else None)
axE.set_xticks(range(len(subs)))
axE.set_xticklabels([f"{s[1]}\n{s[2]} pairs" if "\n" in s[1] else f"{s[1]}\n\n{s[2]} pairs" for s in subs],
                    fontsize=5.5)
axE.tick_params(axis="x", length=0)
axE.set_ylim(0, 0.16)
axE.set_ylabel("Mean cross-organ r")
axE.legend(loc="upper center", fontsize=5.5, frameon=False, ncol=3, handlelength=1.5, borderaxespad=0.2)
panel_letter(fig, axE, "E", dx_mm=-12)

audit_text(fig)
save(fig, OUT)
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(OUT + ".png", SITE)
print("wrote", OUT)
