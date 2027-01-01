"""Figure 1: LDLR Leu164Pro keeps near-normal standard uptake but loses uptake with VLDL, and two independent
genome-editing screens rank it among the most damaging substitutions."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())
sc = pd.read_csv(RES / "ldlr_scores.tsv", sep="\t")
win = pd.read_csv(RES / "window_164.tsv", sep="\t")
ed = pd.read_csv(RES / "editing_scores.tsv", sep="\t")
G, LOW = 0.75, 0.25
HI, OTHER = PAL["magenta"], PAL["blue"]
rng = np.random.default_rng(5)
# ligand-binding (LA) repeats of LDLR, UniProt P01130 residue ranges (precursor numbering)
LA = [(25, 65), (66, 106), (107, 145), (146, 186), (195, 233), (234, 272), (274, 313)]

fig = new_figure(height_mm=100)

# A: schematic of the seven ligand-binding repeats with Leu164 in repeat 4
ax = mm_axes(fig, 4, 60, 84, 34)
ax.set_xlim(0, 84)
ax.set_ylim(0, 34)
ax.axis("off")


def X(res):
    return 4 + 76 * (res - 20) / (320 - 20)


ax.plot([X(20), X(320)], [16, 16], color=PAL["ink2"], lw=0.8, solid_capstyle="butt")
for i, (a, b) in enumerate(LA):
    fc = PAL["violet_light"] if i + 1 in (2, 6) else PAL["blue_light"]
    ax.add_patch(mpatches.FancyBboxPatch((X(a) + 0.3, 13), X(b) - X(a) - 0.6, 6, boxstyle="round,pad=0,rounding_size=1",
                                         fc=fc, ec=PAL["ink2"], lw=0.4))
    ax.text((X(a) + X(b)) / 2, 16, f"LA{i + 1}", ha="center", va="center", fontsize=6)
ax.plot([X(164), X(164)], [19, 24], color=PAL["ink"], lw=0.6)
ax.plot(X(164), 25.2, "o", ms=3.6, color=HI, mec="none")
ax.text(X(164), 27.2, "Leu164Pro", ha="center", va="bottom", fontsize=7)
ax.text(X(20), 9.5, "Ligand-binding repeats of the LDL receptor (residues 25 to 313)", ha="left", va="top", fontsize=6)
ax.add_patch(mpatches.Rectangle((X(20), 2.2), 2.2, 2.2, fc=PAL["violet_light"], ec=PAL["ink2"], lw=0.4))
ax.text(X(20) + 3.2, 3.3, "Repeats with VLDL-dependent defects in the source study", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-3)

# B: Leu164Pro scores in the three map readouts with 95% intervals, next to the synonymous Leu164 change
ax = mm_axes(fig, 105, 61, 64, 32)
style_axes(ax)
rp = sc[sc["hgvs_pro"] == "p.Leu164Pro"].iloc[0]
rs = sc[sc["hgvs_pro"] == "p.Leu164="].iloc[0]
for i, (k, gate) in enumerate([("uptake", G), ("surface", G), ("vldl", LOW)]):
    ax.plot([i - 0.35, i + 0.35], [gate, gate], color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.errorbar(i - 0.12, rs[k], yerr=1.96 * rs[k + "_se"], fmt="o", ms=3, color=PAL["mid"], mec="none",
                elinewidth=0.6, capsize=0, zorder=2)
    ax.errorbar(i + 0.12, rp[k], yerr=1.96 * rp[k + "_se"], fmt="o", ms=3, color=HI, mec="none",
                elinewidth=0.6, capsize=0, zorder=3)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["LDL uptake", "Surface", "Uptake with VLDL"])
ax.set_xlim(-0.55, 2.55)
ax.set_ylim(-0.4, 1.6)
ax.set_ylabel("Score")
ax.scatter([0.04], [1.08], s=6, color=HI, lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.08, 1.08, "Leu164Pro", transform=ax.transAxes, fontsize=6, va="center")
ax.scatter([0.38], [1.08], s=6, color=PAL["mid"], lw=0, transform=ax.transAxes, clip_on=False)
ax.text(0.42, 1.08, "Leu164=", transform=ax.transAxes, fontsize=6, va="center")
panel_letter(fig, ax, "B", dx_mm=-10, dy_mm=4)

# C: uptake-with-VLDL scores at residues 159-169; retained substitutions filled
ax = mm_axes(fig, 13, 10, 60, 36)
style_axes(ax)
labels = []
for i, pos in enumerate(range(159, 170)):
    s = win[win["pos"] == pos]
    labels.append(f"{s['ref'].iloc[0]}{pos}")
    x = i + rng.uniform(-0.28, 0.28, len(s))
    ret = s["retained"].values
    col = HI if pos == 164 else OTHER
    ax.scatter(x[~ret], s["vldl"].values[~ret], s=4, facecolors="none", edgecolors=PAL["mid"], lw=0.4, zorder=2)
    ax.scatter(x[ret], s["vldl"].values[ret], s=6, color=col, lw=0, zorder=3)
    if pos == 164:
        k = np.where(s["hgvs_pro"].values == "p.Leu164Pro")[0][0]
        ax.annotate("Pro", (x[k], s["vldl"].values[k]), xytext=(x[k] + 1.1, -0.55), fontsize=6, va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ax.axhline(LOW, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xticks(range(11))
ax.set_xticklabels(labels, rotation=90, fontsize=5)
ax.set_xlim(-0.6, 10.6)
ax.set_ylim(-0.75, 1.75)
ax.set_ylabel("LDL uptake with VLDL")
panel_letter(fig, ax, "C", dx_mm=-11)

# D, E: distribution of editing-screen scores among missense substitutions with Leu164Pro marked
for letter, col, x0, name, xl in [("D", "be_hepg2", 90, "HepG2 base editing score", (-7.5, 3)),
                                  ("E", "pe_hct116", 133, "HCT116 prime editing score", (-6, 6.5))]:
    ax = mm_axes(fig, x0, 10, 36, 36)
    style_axes(ax)
    v = ed[col].dropna()
    lo, hi = np.floor(v.min()), np.ceil(v.max())
    bins = np.arange(lo, hi + 0.25, 0.25)
    ax.hist(v, bins=bins, color=PAL["mid2"], lw=0, zorder=2)
    pl = float(ed.loc[ed["vid1"] == "L164P", col].iloc[0])
    pm = ed.loc[ed["cs_simple"] == "p", col].median()
    ymax = ax.get_ylim()[1] * 1.3
    ax.set_ylim(0, ymax)
    ax.axvline(pm, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=3)
    ax.plot([pl, pl], [0, ymax * 0.62], color=HI, lw=1.0, zorder=4)
    ax.text(pl - 0.2, ymax * 0.66, "Leu164Pro", ha="right", va="bottom", fontsize=6)
    ax.text(pm + 0.2, ymax * 0.98, "P/LP median", ha="left", va="top", fontsize=5)
    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.set_xlabel(name)
    ax.set_ylabel("Missense substitutions" if letter == "D" else "")
    ax.set_xlim(*xl)
    panel_letter(fig, ax, letter, dx_mm=-9 if letter == "D" else -7)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
