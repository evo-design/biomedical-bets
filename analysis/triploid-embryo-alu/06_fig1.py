"""Figure 1 for triploid-embryo-alu.

A  Schematic: 2PN and 3PN zygotes, 8-cell ATAC peak sets, and the peaks found in only one embryo type.
B  Alu overlap of 2PN-only and 3PN-only distal peaks at the 8-cell and 2-cell stages (unmatched, and GC/CpG matched).
C  Share of 8-cell 2PN distal peaks missing from 3PN embryos, by MACS-score decile, Alu against non-Alu.
D  Signal-level test: log2(3PN / 2PN) normalized signal at matched Alu and non-Alu distal peaks, both stages.
E  Normalized signal at 2PN-only distal peaks in 2PN and 3PN embryos, against random 1-kb windows.
F  chrX share of all peaks at both stages (the deficit is present before genome activation).
Writes figures/fig1.{pdf,png} and the site PNG. Reads only results/ and numbers.json.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = str(HERE / "figures" / "fig1")
SITE = REPO / "site" / "assets" / "figures" / "triploid-embryo-alu" / "fig1.png"
N = json.load(open(HERE / "numbers.json"))
fr = pd.read_csv(RES / "peak_fractions.tsv", sep="\t")
dec = pd.read_csv(RES / "score_deciles.tsv", sep="\t")
C2, C3 = PAL["blue"], PAL["magenta"]
CA, CN = PAL["violet"], PAL["mid"]

fig = new_figure(height_mm=104)

# ---------------- A: schematic
axA = mm_axes(fig, 2, 56, 50, 44)
axA.set_xlim(0, 50)
axA.set_ylim(0, 44)
axA.axis("off")
for y0, npn, col, lab in [(33, 2, C2, "2PN zygote"), (13, 3, C3, "3PN zygote")]:
    axA.add_patch(Circle((7, y0), 5.2, fc="white", ec=PAL["ink2"], lw=0.6))
    xs = [5.2, 8.8] if npn == 2 else [4.7, 9.3, 7.0]
    ys = [y0, y0] if npn == 2 else [y0 + 1.2, y0 + 1.2, y0 - 2.0]
    for x, y in zip(xs, ys):
        axA.add_patch(Circle((x, y), 1.4, fc=col, ec="none", alpha=0.85))
    axA.text(7, y0 - 7.6, lab, ha="center", va="top", fontsize=6)
    axA.add_patch(FancyArrowPatch((13.2, y0), (19.5, y0), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=PAL["ink2"]))
    # 8-cell embryo
    axA.add_patch(Circle((24.5, y0), 4.6, fc="white", ec=PAL["ink2"], lw=0.6))
    for ang in np.linspace(0, 2 * np.pi, 8, endpoint=False):
        axA.add_patch(Circle((24.5 + 2.6 * np.cos(ang), y0 + 2.6 * np.sin(ang)), 1.25, fc=col, ec="none", alpha=0.45))
    axA.text(24.5, y0 - 7.6, "8-cell", ha="center", va="top", fontsize=6)
    # peak track
    rng = np.random.default_rng(3 if npn == 2 else 5)
    axA.plot([31, 49], [y0, y0], color=PAL["ink2"], lw=0.5)
    for x in [32.2, 35.0, 39.5, 42.8, 46.6]:
        axA.add_patch(Rectangle((x, y0), 0.9, 4.2, fc=col, ec="none"))
    if npn == 2:
        for x in [37.3, 44.7]:
            axA.add_patch(Rectangle((x, y0), 0.9, 4.2, fc=col, ec="none"))
            axA.add_patch(Rectangle((x - 0.25, y0 - 2.2), 1.4, 1.2, fc=CA, ec="none"))
        axA.text(40, y0 + 6.2, "2PN-only peaks over Alu", ha="center", va="bottom", fontsize=6)
    axA.text(40, y0 - 3.6, "ATAC-seq peaks", ha="center", va="top", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=-2)

# ---------------- B: Alu overlap
axB = mm_axes(fig, 66, 60, 44, 38)
style_axes(axB)
groups = [("8cell", "unmatched", "8-cell\nunmatched"), ("8cell", "matched", "8-cell\nmatched"),
          ("2cell", "unmatched", "2-cell\nunmatched"), ("2cell", "matched", "2-cell\nmatched")]
x = np.arange(len(groups))
w = 0.36
for i, (st, s, _) in enumerate(groups):
    r = fr[(fr.stage == st) & (fr.set == s) & (fr.feature == "alu")].iloc[0]
    axB.bar(i - w / 2, 100 * r.frac_2pn, w, color=C2, edgecolor="none", label="2PN-only" if i == 0 else None)
    axB.bar(i + w / 2, 100 * r.frac_3pn, w, color=C3, edgecolor="none", label="3PN-only" if i == 0 else None)
axB.set_xticks(x)
axB.set_xticklabels([g[2] for g in groups], fontsize=6)
axB.tick_params(axis="x", length=0)
axB.set_ylabel("Distal peaks overlapping an Alu (%)")
axB.set_ylim(0, 72)
axB.legend(loc="upper right", fontsize=6, frameon=False)
panel_letter(fig, axB, "B", dx_mm=-9)

# ---------------- C: score deciles
axC = mm_axes(fig, 124, 60, 44, 38)
style_axes(axC)
d = dec[(dec.stage == "8cell") & (dec.direction == "2pn_absent_in_3pn")].sort_values("decile")
axC.plot(d.decile, 100 * d.alu_absent / d.alu_n, "-o", color=CA, ms=2.2, lw=0.8, label="overlaps an Alu")
axC.plot(d.decile, 100 * d.nonalu_absent / d.nonalu_n, "-o", color=CN, ms=2.2, lw=0.8, label="no Alu")
axC.set_xticks([1, 4, 7, 10])
axC.set_xlabel("MACS score decile of the 2PN peak")
axC.set_ylabel("2PN distal peaks missing in 3PN (%)")
axC.set_ylim(0, 95)
axC.legend(loc="upper right", fontsize=6, frameon=False)
panel_letter(fig, axC, "C", dx_mm=-9)

# ---------------- D: signal-level test
axD = mm_axes(fig, 14, 10, 44, 36)
style_axes(axD)
pos = 0
ticks, labs = [], []
for st, lab in [("8cell", "8-cell"), ("2cell", "2-cell")]:
    s = pd.read_csv(RES / f"signal_r_{st}.tsv.gz", sep="\t")
    for grp, col in [("alu", CA), ("nonalu", CN)]:
        v = s[s.group == grp].r.values
        parts = axD.violinplot([v], positions=[pos], widths=0.8, showextrema=False)
        for b in parts["bodies"]:
            b.set_facecolor(col)
            b.set_edgecolor("none")
            b.set_alpha(0.85)
        axD.plot([pos - 0.28, pos + 0.28], [np.median(v)] * 2, color=PAL["ink"], lw=0.8)
        pos += 1
    ticks.append(pos - 1.5)
    labs.append(lab)
    pos += 0.6
axD.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
axD.set_xticks(ticks)
axD.set_xticklabels(labs, fontsize=6)
axD.tick_params(axis="x", length=0)
axD.set_ylim(*N["fig1d"]["ylim"])  # values beyond this range are counted in numbers.json (fig1d.n_beyond)
axD.set_ylabel("log2(3PN / 2PN) signal")
axD.plot([], [], "s", color=CA, ms=4, label="Alu")
axD.plot([], [], "s", color=CN, ms=4, label="no Alu")
axD.legend(loc="upper right", fontsize=6, frameon=False, ncol=2, handletextpad=0.2, columnspacing=0.8)
panel_letter(fig, axD, "D", dx_mm=-12)

# ---------------- E: reduced, not absent
axE = mm_axes(fig, 72, 10, 38, 36)
style_axes(axE)
o = pd.read_csv(RES / "only_signal_8cell.tsv.gz", sep="\t")
data = [o[o.set == "2pn_only"].s2, o[o.set == "2pn_only"].s3, o[o.set == "background"].s3]
cols = [C2, C3, PAL["mid2"]]
floor = 0.003
bp = axE.boxplot([np.clip(v, floor, None) for v in data], positions=[0, 1, 2], widths=0.55, showfliers=False,
                 patch_artist=True, medianprops=dict(color=PAL["ink"], lw=0.8), whiskerprops=dict(lw=0.5),
                 capprops=dict(lw=0.5))
for b, c in zip(bp["boxes"], cols):
    b.set_facecolor(c)
    b.set_edgecolor(PAL["ink2"])
    b.set_linewidth(0.4)
axE.set_yscale("log")
axE.set_xticks([0, 1, 2])
axE.set_xticklabels(["2PN-only\nin 2PN", "2PN-only\nin 3PN", "random\nin 3PN"], fontsize=6)
axE.tick_params(axis="x", length=0)
axE.set_ylabel("Normalized 8-cell signal")
panel_letter(fig, axE, "E", dx_mm=-12)

# ---------------- F: chrX share
axF = mm_axes(fig, 126, 10, 42, 36)
style_axes(axF)
for i, (st, lab) in enumerate([("2cell", "2-cell"), ("8cell", "8-cell")]):
    axF.bar(i - w / 2, N[st]["chrX_pct_2pn"], w, color=C2, edgecolor="none", label="2PN" if i == 0 else None)
    axF.bar(i + w / 2, N[st]["chrX_pct_3pn"], w, color=C3, edgecolor="none", label="3PN" if i == 0 else None)
axF.set_xticks([0, 1])
axF.set_xticklabels(["2-cell", "8-cell"], fontsize=6)
axF.tick_params(axis="x", length=0)
axF.set_ylabel("Peaks on chrX (%)")
axF.set_ylim(0, 2.9)
axF.legend(loc="upper left", fontsize=6, frameon=False)
panel_letter(fig, axF, "F", dx_mm=-10)

audit_text(fig)
save(fig, OUT)
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(OUT + ".png", SITE)
print("wrote", OUT)
