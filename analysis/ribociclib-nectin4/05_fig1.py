#!/usr/bin/env python3
"""Figure 1 for ribociclib-nectin4: the FELINE day-14 NECTIN4 contrast.

Reads results/ tables and results/numbers_feline.json; writes analysis/ribociclib-nectin4/figures/fig1.{pdf,png} and
copies the PNG to site/assets/figures/ribociclib-nectin4/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Polygon

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "ribociclib-nectin4" / "fig1.png"
SITE.parent.mkdir(parents=True, exist_ok=True)
N = json.load(open(RES / "numbers_feline.json"))
C_LET, C_COMBO, C_OTHER = PAL["blue"], PAL["magenta"], PAL["mid"]
YLAB = f"Day 14 minus day 0, {gene('NECTIN4')}\nlog$_2$(CPM + 1)"

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: trial schematic
ax = mm_axes(fig, 4, 56, 60, 40)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")
x0, x1 = 30, 96
days = {0: 34, 14: 50, 180: 92}
for y, col, lab in ((78, C_LET, "Letrozole\n+ placebo"), (56, C_COMBO, "Ribociclib\n+ letrozole")):
    ax.plot([x0, x1], [y, y], color=col, lw=2.2, solid_capstyle="round", zorder=2)
    ax.text(x0 - 3, y, lab, ha="right", va="center", fontsize=6)
    for d, xd in days.items():
        ax.add_patch(Polygon([[xd - 1.6, y + 9], [xd + 1.6, y + 9], [xd, y + 3]], closed=True, facecolor=PAL["ink2"],
                             edgecolor="none", zorder=3))
for d, xd in days.items():
    ax.text(xd, 92, f"day {d}", ha="center", va="bottom", fontsize=6)
# pseudobulk step
ax.add_patch(FancyBboxPatch((6, 6), 92, 34, boxstyle="round,pad=0,rounding_size=3", facecolor=PAL["faint"],
                            edgecolor="none"))
rng = np.random.default_rng(7)
for k in range(26):
    cx, cy = 12 + rng.uniform(0, 22), 14 + rng.uniform(0, 18)
    mal = k % 3 != 0
    ax.add_patch(FancyBboxPatch((cx - 1.3, cy - 1.3), 2.6, 2.6, boxstyle="circle,pad=0",
                                facecolor=PAL["violet_mid"] if mal else PAL["light"], edgecolor="none"))
ax.annotate("", xy=(47, 23), xytext=(38, 23), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6,
                                                               shrinkA=0, shrinkB=0, mutation_scale=6))
ax.text(50, 23, f"Sum malignant nuclei per\npatient and visit, then\n{gene('NECTIN4')} day 14 minus day 0", ha="left",
        va="center", fontsize=6, linespacing=1.3)
panel_letter(fig, ax, "A", dx_mm=-3)

# ------------------------------------------------------------------ B: per-patient change by arm
pt = pd.read_csv(RES / "nectin4_day14_patients.tsv", sep="\t")
ax = mm_axes(fig, 82, 58, 30, 38)
style_axes(ax)
rng = np.random.default_rng(14)
for xi, (armv, col) in enumerate(((0.0, C_LET), (1.0, C_COMBO))):
    d = pt[pt.combo == armv]
    for s, mk in (("S1", "o"), ("S2", "^")):
        ds = d[d.series == s]
        jit = rng.uniform(-0.17, 0.17, len(ds))
        ax.scatter(xi + jit, ds["delta"], s=9, marker=mk, facecolor="white", edgecolor=col, linewidth=0.7, zorder=3)
    key = "within_combo" if armv == 1 else "within_letrozole"
    e = N[key]
    ax.plot([xi - 0.3, xi + 0.3], [e["est"]] * 2, color=INK, lw=1.0, zorder=4)
    ax.plot([xi, xi], [e["lo"], e["hi"]], color=INK, lw=0.7, zorder=4)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
ax.set_xticks([0, 1])
ax.set_xticklabels([f"Letrozole\n+ placebo\n({N['n_letrozole']})", f"Ribociclib\n+ letrozole\n({N['n_combo']})"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylabel(YLAB)
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec=PAL["ink2"], ms=3.5, label="Series 1"),
                   Line2D([], [], marker="^", ls="", mfc="white", mec=PAL["ink2"], ms=3.5, label="Series 2")],
          loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, ax, "B", dx_mm=-12)

# ------------------------------------------------------------------ C: ADC target panel
pan = pd.read_csv(RES / "adc_panel.tsv", sep="\t")
pan = pan[pan.measured]
ax = mm_axes(fig, 129, 58, 39, 38)
style_axes(ax)
other = pan[pan.gene != "NECTIN4"]
ax.scatter(other["est"], -np.log10(other["p"]), s=7, color=C_OTHER, edgecolor="none", zorder=2)
nec = pan[pan.gene == "NECTIN4"].iloc[0]
ax.scatter([nec["est"]], [-np.log10(nec["p"])], s=14, color=C_COMBO, edgecolor="none", zorder=3)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=1)
for g_, dx, dy, ha in (("NECTIN4", -0.08, 0.05, "right"), ("TACSTD2", 0.0, 0.12, "center"),
                       ("ERBB3", -0.06, 0.15, "right"), ("SLITRK6", 0.06, 0.1, "left")):
    r = pan[pan.gene == g_].iloc[0]
    ax.text(r["est"] + dx, -np.log10(r["p"]) + dy, gene(g_), ha=ha, va="bottom", fontsize=5.5)
ax.set_xlabel("Difference in day-14 change")
ax.set_ylabel("$-$log$_{10}$ P")
ax.set_xlim(-1.6, 1.25)
ax.set_ylim(0, 3.7)
panel_letter(fig, ax, "C", dx_mm=-9)

# ------------------------------------------------------------------ D: estimates under alternative analyses
rows = [
    ("Pooled, two series", N["pooled_d14"], f"{N['n_combo']} v {N['n_letrozole']}"),
    ("Series 1 only", N["S1_d14_welch"], f"{N['S1_n_combo']} v {N['S1_n_letrozole']}"),
    ("Series 2 only", N["S2_d14_welch"], f"{N['S2_n_combo']} v {N['S2_n_letrozole']}"),
    ("Adjusted for day-0 level", N["ancova_d14"], f"{N['n_combo']} v {N['n_letrozole']}"),
    ("Adjusted for luminal score change", N["luminal_adjusted"], f"{N['n_combo']} v {N['n_letrozole']}"),
    ("At least 1 malignant nucleus", N["cutoff1"], f"{N['cutoff1_n_combo']} v {N['cutoff1_n_letrozole']}"),
    ("At least 100 malignant nuclei", N["cutoff100"], f"{N['cutoff100_n_combo']} v {N['cutoff100_n_letrozole']}"),
    ("At least 300 malignant nuclei", N["cutoff300"], f"{N['cutoff300_n_combo']} v {N['cutoff300_n_letrozole']}"),
]
ax = mm_axes(fig, 52, 12, 55, 33)
style_axes(ax)
ys = np.arange(len(rows))[::-1]
for y, (lab, e, n) in zip(ys, rows):
    col = C_COMBO if y == ys[0] else PAL["violet"]
    ax.plot([e["lo"], e["hi"]], [y, y], color=col, lw=0.9, solid_capstyle="butt")
    ax.scatter([e["est"]], [y], s=12, color=col, zorder=3, edgecolor="white", linewidth=0.4)
    ax.text(1.62, y, n, ha="right", va="center", fontsize=5.5)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.2, 1.65)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Difference in day-14 change, log$_2$(CPM + 1)")
panel_letter(fig, ax, "D", dx_mm=-47)

# ------------------------------------------------------------------ E: genome-wide distribution
gw = pd.read_csv(RES / "genome_wide_effects.tsv", sep="\t")
ax = mm_axes(fig, 129, 12, 39, 33)
style_axes(ax)
bins = np.linspace(-1.5, 1.5, 61)
ax.hist(gw["est"].clip(-1.5, 1.5), bins=bins, color=PAL["blue_light"], edgecolor="white", linewidth=0.2)
v = gw.loc[gw.gene == "NECTIN4", "est"].iloc[0]
ax.axvline(v, color=C_COMBO, lw=1.0)
ax.text(v + 0.06, ax.get_ylim()[1] * 0.80, f"{gene('NECTIN4')}\n{N['nectin4_percentile']:.1f}th\npercentile",
        ha="left", va="top", fontsize=5.5)
ax.set_xlabel("Difference in day-14 change")
ax.set_ylabel("Genes")
ax.set_xlim(-1.5, 1.5)
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
OUT.parent.mkdir(exist_ok=True)
save(fig, str(OUT))
shutil.copy(str(OUT) + ".png", SITE)
print("saved", OUT)
