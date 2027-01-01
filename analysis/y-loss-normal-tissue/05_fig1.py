#!/usr/bin/env python3
"""Figure 1: Y-null cells in normal oesophageal epithelium of two men, and how dropout was controlled.

Reads results/ tables only. Writes figures/fig1.{pdf,png} and site/assets/figures/y-loss-normal-tissue/fig1.png.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Polygon, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

R = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "y-loss-normal-tissue" / "fig1.png"
DON = {"362C": PAL["blue"], "367C": PAL["magenta"]}
NULLC = PAL["ink2"]

dep = pd.read_csv(R / "oes_depth.tsv", sep="\t")
hist = pd.read_csv(R / "oes_deep_ycounts.tsv", sep="\t")
ps = pd.read_csv(R / "oes_per_sample.tsv", sep="\t")
pdn = pd.read_csv(R / "oes_per_donor.tsv", sep="\t")
est = pd.read_csv(R / "oes_estimates.tsv", sep="\t")
spk = pd.read_csv(R / "oes_spikein.tsv", sep="\t")

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: the gate and the liability (schematic)
axA = mm_axes(fig, 2, 54, 58, 44)
axA.set_xlim(0, 58)
axA.set_ylim(0, 44)
axA.set_aspect("equal")
axA.axis("off")


def cell(ax, x, y, keeps_y):
    ax.add_patch(Circle((x, y), 6.2, facecolor=PAL["faint"], edgecolor=INK, lw=0.5, zorder=1))
    ax.add_patch(Circle((x, y - 0.6), 2.7, facecolor="white", edgecolor=INK, lw=0.4,
                        ls="-" if keeps_y else (0, (2, 1.4)), zorder=2))
    if keeps_y:
        ax.text(x, y - 0.6, "Y", ha="center", va="center", fontsize=6, zorder=3)
    # activator antigen (triangle) on every cell; Y peptide on HLA (square) only if Y is kept
    ax.add_patch(Polygon([[x - 4.9, y + 4.0], [x - 3.1, y + 4.0], [x - 4.0, y + 6.6]], closed=True,
                         facecolor=PAL["blue"], edgecolor="none", zorder=3))
    if keeps_y:
        ax.add_patch(Rectangle((x + 2.9, y + 4.0), 1.9, 1.9, facecolor=PAL["magenta"], edgecolor="none", zorder=3))


xs = [9, 29, 49]
yc = 15
for x, keep in zip(xs, (False, True, False)):
    cell(axA, x, yc, keep)
labels = [("tumor cell", "Y lost"), ("normal cell", "Y kept"), ("normal cell", "Y lost")]
outcome = ["killed", "spared", "killed"]
for x, (a, b), o in zip(xs, labels, outcome):
    axA.text(x, yc - 7.6, f"{a}\n{b}", ha="center", va="top", fontsize=6, linespacing=1.1)
    axA.text(x, yc + 8.2, o, ha="center", va="bottom", fontsize=6)
# T cell with an activating receptor and a Y-peptide blocker
tx, ty = 29, 37.5
axA.add_patch(Circle((tx, ty), 4.4, facecolor=PAL["violet_light"], edgecolor=INK, lw=0.5))
axA.text(tx, ty, "T", ha="center", va="center", fontsize=6.5)
for x in xs:
    axA.annotate("", xy=(x + (tx - x) * 0.30, yc + 11.6), xytext=(tx + (x - tx) * 0.12, ty - 4.6),
                 arrowprops=dict(arrowstyle="-|>", lw=0.5, color=INK, mutation_scale=5,
                                 linestyle="-" if x != 29 else (0, (2, 1.5))))
# legend for the glyphs
axA.add_patch(Polygon([[38.5, 40.2], [40.1, 40.2], [39.3, 42.5]], closed=True, facecolor=PAL["blue"], edgecolor="none"))
axA.text(41.2, 41.2, "activator antigen", va="center", fontsize=6)
axA.add_patch(Rectangle((38.5, 35.2), 1.6, 1.6, facecolor=PAL["magenta"], edgecolor="none"))
axA.text(41.2, 36.0, "Y peptide on HLA", va="center", fontsize=6)

# ------------------------------------------------------------------ B: zero-Y share against the dropout null, by depth
axB = mm_axes(fig, 74, 60, 40, 36)
style_axes(axB)
bins = ["1-2", "2-3", "3-5", "5-7", "7-10", "10+"]
xb = np.arange(len(bins))
for j, (d, col) in enumerate(DON.items()):
    g = dep[(dep.scheme == "donor_state") & (dep.donor == d)].set_index("bin").reindex(bins)
    off = -0.13 if j == 0 else 0.13
    axB.plot(xb + off, 100 * g.z_null, ls=(0, (2, 1.5)), color=col, lw=0.8, zorder=2)
    axB.vlines(xb + off, 100 * g.zY_lo, 100 * g.zY_hi, color=col, lw=0.7, zorder=3)
    axB.plot(xb + off, 100 * g.zY, "o", ms=3.2, color=col, mec="white", mew=0.4, zorder=4)
    axB.text(len(bins) - 0.55, 100 * g.zY.iloc[-1] * (1.25 if j else 0.8), d, fontsize=6, va="center", ha="left")
axB.set_yscale("log")
axB.set_ylim(1e-3, 100)
axB.set_yticks([1e-3, 1e-2, 1e-1, 1, 10, 100])
axB.set_yticklabels(["0.001", "0.01", "0.1", "1", "10", "100"])
axB.set_xticks(xb)
axB.set_xticklabels(bins)
axB.set_xlim(-0.5, len(bins) + 0.2)
axB.set_xlabel("Y UMIs expected per cell")
axB.set_ylabel("Cells with no Y UMIs (%)")
axB.plot([0.1, 0.9], [3e-3, 3e-3], ls=(0, (2, 1.5)), color=NULLC, lw=0.8)
axB.text(1.05, 3e-3, "dropout expected", va="center", fontsize=6)
axB.plot([0.5], [1.1e-2], "o", ms=3.2, color=NULLC, mec="white", mew=0.4)
axB.text(1.05, 1.1e-2, "observed", va="center", fontsize=6)
panel_letter(fig, axB, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: Y UMI counts in deeply sequenced cells
axC = mm_axes(fig, 128, 60, 40, 36)
style_axes(axC)
h = hist[hist.y <= 30]
cols = [PAL["magenta"] if v == 0 else PAL["mid"] for v in h.y]
axC.bar(h.y, h.observed.clip(lower=1e-9), width=0.8, color=cols, lw=0, zorder=2)
axC.plot(h.y, h.expected_null, color=INK, lw=0.8, zorder=3)
axC.set_yscale("log")
axC.set_ylim(0.05, 2000)
axC.set_yticks([0.1, 1, 10, 100])
axC.set_yticklabels(["0.1", "1", "10", "100"])
axC.set_xlim(-1, 31)
axC.set_xlabel("Y UMIs in the cell")
axC.set_ylabel("Cells")
z = hist.iloc[0]
axC.annotate(f"{int(z.observed)} cells with none\n({z.expected_null:.2f} expected)", xy=(0, 1.15 * z.observed),
             xytext=(1.2, 700), fontsize=6, va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
axC.plot([19, 23], [900, 900], color=INK, lw=0.8)
axC.text(24, 900, "dropout", va="center", fontsize=6)
panel_letter(fig, axC, "C", dx_mm=-9)

# ------------------------------------------------------------------ D: estimates per sample, per donor and pooled
axD = mm_axes(fig, 40, 9, 72, 38)
style_axes(axD)
rows = []
for d in DON:
    for r in ps[ps.donor == d].itertuples():
        rows.append((f"{d}, {r.time.replace('h', ' h')}", r.f, r.lo, r.hi, DON[d], True))
    p = pdn[(pdn.scheme == "donor_state") & (pdn.donor == d) & (pdn["null"] == "exact")].iloc[0]
    rows.append((f"{d}, all samples", p.f, p.lo, p.hi, DON[d], False))
e = est[(est.scheme == "donor_state") & (est.subset == "all") & (est["null"] == "exact")].iloc[0]
rows.append(("Both, cell-state null", e.f, e.lo, e.hi, INK, False))
e = est[(est.scheme == "donor") & (est.subset == "all") & (est["null"] == "exact")].iloc[0]
rows.append(("Both, donor-level null", e.f, e.lo, e.hi, PAL["ink2"], False))
n = len(rows)
for i, (lab, f, lo, hi, col, open_) in enumerate(rows):
    yy = n - 1 - i
    axD.plot([100 * lo, 100 * hi], [yy, yy], color=col, lw=0.8, zorder=2)
    axD.plot(100 * f, yy, "o", ms=3.2, mfc="white" if open_ else col, mec=col, mew=0.8, zorder=3)
axD.set_yticks(range(n))
axD.set_yticklabels([r[0] for r in rows][::-1])
axD.tick_params(axis="y", length=0)
axD.spines["left"].set_visible(False)
axD.axvline(1, color=PAL["mid"], lw=0.6, ls=(0, (2, 1.5)), zorder=1)
axD.set_xlim(-0.1, 4.6)
axD.set_ylim(-0.7, n - 0.3)
axD.set_xlabel("Y-null cells (%)")
panel_letter(fig, axD, "D", dx_mm=-38)

# ------------------------------------------------------------------ E: positive control, planted female cells
axE = mm_axes(fig, 128, 13, 40, 32)
style_axes(axE)
SC = {"donor": (PAL["ink2"], "donor-level null"), "donor_state": (PAL["violet"], "cell-state null")}
axE.plot([0, 2.2], [0, 2.2], color=PAL["mid"], lw=0.6, ls=(0, (2, 1.5)), zorder=1)
for j, (s, (col, lab)) in enumerate(SC.items()):
    g = spk[spk.scheme == s]
    axE.plot(100 * g.planted_frac, 100 * g.recovered, "-o", color=col, ms=3.2, mec="white", mew=0.4, lw=0.8,
             zorder=2 + j, label=lab)
axE.set_xlim(-0.1, 2.2)
axE.set_ylim(-0.1, 2.2)
axE.set_xticks([0, 0.5, 1, 1.5, 2])
axE.set_yticks([0, 0.5, 1, 1.5, 2])
axE.set_xlabel("Female cells planted (%)")
axE.set_ylabel("Rise in estimate (%)")
axE.legend(loc="upper left", frameon=False)
panel_letter(fig, axE, "E", dx_mm=-9)

fig.text(2 / 171.9, 98 / 104, "A", fontsize=9, fontweight="bold", color=INK, ha="left", va="bottom")
audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
