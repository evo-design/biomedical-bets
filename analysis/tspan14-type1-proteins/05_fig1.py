"""Figure 1: the TSPAN14 locus moves type-I membrane proteins in plasma. Schematic, topology share of every trans
hotspot, composition of the 25 targets, direction at rs10748526, colocalization with TSPAN14 QTLs, and replication.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402
from common import GENE, read_tsv  # noqa: E402

N = json.loads((HERE / "numbers.json").read_text())
fig = new_figure(height_mm=122)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 2, 70, 56, 46)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")
ax.add_patch(mpatches.Rectangle((0, 38), 100, 12, fc=PAL["faint"], ec="none"))
for y in (38, 50):
    ax.plot([0, 100], [y, y], color=PAL["mid"], lw=0.6)
ax.text(1, 95, "blood", fontsize=6, va="top")
ax.text(99, 30, "cell", fontsize=6, va="top", ha="right")
# TSPAN14: four membrane passes
for i in range(4):
    ax.add_patch(mpatches.FancyBboxPatch((10 + i * 3.2, 36), 2.2, 16, boxstyle="round,pad=0,rounding_size=0.8",
                                         fc=PAL["violet_mid"], ec="none"))
ax.text(15.5, 22, "TSPAN14", ha="center", fontsize=6)
# ADAM10: single pass with a catalytic ectodomain
ax.add_patch(mpatches.Rectangle((26, 36), 2.2, 16, fc=PAL["blue_light"], ec="none"))
ax.add_patch(mpatches.Ellipse((27.1, 62), 12, 18, fc=PAL["blue_light"], ec="none"))
ax.text(27.1, 74, "ADAM10", ha="center", fontsize=6)
# a type-I protein: N terminus outside, cut at the stalk, ectodomain released
ax.add_patch(mpatches.Rectangle((44, 36), 2.2, 16, fc=PAL["magenta_light"], ec="none"))
ax.plot([45.1, 45.1], [52, 58], color=PAL["magenta"], lw=1.2)
ax.add_patch(mpatches.Ellipse((45.1, 78), 9, 22, fc=PAL["magenta"], ec="none", alpha=0.85))
ax.text(45.1, 92, "N", ha="center", fontsize=5.5)
ax.text(45.1, 31, "C", ha="center", fontsize=5.5, va="top")
ax.annotate("", xy=(43.5, 56), xytext=(34, 60), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK,
                                                                 mutation_scale=5))
ax.text(45.1, 22, "type I", ha="center", fontsize=6)
ax.annotate("", xy=(56, 90), xytext=(51, 80), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK,
                                                               mutation_scale=5))
ax.text(57, 91, "shed ectodomain\nin plasma", fontsize=6, va="center", linespacing=1.0)
# a type-II protein for contrast: N terminus inside
ax.add_patch(mpatches.Rectangle((80, 36), 2.2, 16, fc=PAL["light"], ec="none"))
ax.add_patch(mpatches.Ellipse((81.1, 64), 9, 20, fc=PAL["mid2"], ec="none"))
ax.text(81.1, 31, "N", ha="center", fontsize=5.5, va="top")
ax.text(81.1, 22, "type II", ha="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=1.0)

# ---------------------------------------------------------------- B: type-I share across hotspots
H = read_tsv("hotspots.tsv")
H = H[~H.mhc]
ax = mm_axes(fig, 72, 74, 40, 40)
style_axes(ax)
oth = H[H.locus != GENE]
ax.scatter(oth.n, oth.typeI, s=4, color=PAL["mid2"], lw=0)
me = H[H.locus == GENE].iloc[0]
ax.scatter([me.n], [me.typeI], s=12, color=PAL["magenta"], lw=0, zorder=3)
ax.annotate(gene(GENE), xy=(me.n, me.typeI), xytext=(me.n * 2.2, 0.99), fontsize=6, va="center",
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK))
ax.set_xscale("log")
ax.set_xticks([10, 30, 100, 300])
ax.set_xticklabels(["10", "30", "100", "300"])
ax.set_ylim(-0.03, 1.05)
ax.set_xlabel("Trans targets in hotspot")
ax.set_ylabel("Share single-pass type I")
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------------------------------------------------------- C: composition, targets vs measured panel
C = read_tsv("composition.tsv")
order = ["single-pass type I", "single-pass type II", "multi-pass", "GPI-anchored", "secreted", "other"]
cols = {"single-pass type I": PAL["magenta"], "single-pass type II": PAL["blue"], "multi-pass": PAL["violet_mid"],
        "GPI-anchored": PAL["sage"], "secreted": PAL["wheat"], "other": PAL["light"]}
ax = mm_axes(fig, 128, 74, 18, 40)
style_axes(ax)
for j, (grp, lab) in enumerate((("targets", "25\ntargets"), ("measured", "measured\npanel"))):
    g = C[C.group == grp].set_index("class").frac
    bottom = 0.0
    for k in order:
        v = float(g.get(k, 0.0))
        if v > 0:
            ax.bar(j, v, bottom=bottom, width=0.7, color=cols[k], lw=0)
        bottom += v
ax.set_xticks([0, 1])
ax.set_xticklabels(["25\ntargets", "measured\npanel"], fontsize=5.5, linespacing=1.0)
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 1)
ax.set_ylabel("Fraction of proteins")
handles = [mpatches.Patch(color=cols[k], lw=0) for k in order]
ax.legend(handles, order, loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=5.5, handlelength=0.8)
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------------------------------------------------------------- D: direction at rs10748526-C
D = read_tsv("direction.tsv").sort_values("lead_beta")
ax = mm_axes(fig, 16, 10, 34, 50)
style_axes(ax)
y = np.arange(len(D))
cls = read_tsv("window_targets.tsv").set_index("target")["class"]
for yi, r in zip(y, D.itertuples()):
    c = PAL["magenta"] if cls[r.target] == "single-pass type I" else PAL["ink2"]
    ax.plot([r.lead_beta - 1.96 * r.lead_se, r.lead_beta + 1.96 * r.lead_se], [yi, yi], color=c, lw=0.6)
    ax.scatter([r.lead_beta], [yi], s=6, color=c, lw=0, zorder=3)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(y)
ax.set_yticklabels(D.target, fontsize=4.6)
ax.tick_params(axis="y", length=0, pad=1)
ax.set_ylim(-0.8, len(D) - 0.2)
ax.set_xlabel("Effect per rs10748526-C (SD)")
panel_letter(fig, ax, "D", dx_mm=-12)

# ---------------------------------------------------------------- E: CLPP with TSPAN14 and PRXL2A QTLs
B = read_tsv("clpp_best.tsv")
piv = B.pivot_table(index="target", columns="qtl_gene", values="clpp", aggfunc="max").fillna(0.0)
piv = piv.sort_values(GENE)
ax = mm_axes(fig, 76, 10, 34, 50)
style_axes(ax)
yy = np.arange(len(piv))
ax.barh(yy + 0.18, piv[GENE], height=0.36, color=PAL["magenta"], lw=0, label=gene(GENE))
ax.barh(yy - 0.18, piv.get("PRXL2A", 0.0), height=0.36, color=PAL["mid"], lw=0, label=gene("PRXL2A"))
ax.axvline(0.1, color=INK, lw=0.5, ls=":")
ax.set_yticks(yy)
ax.set_yticklabels(piv.index, fontsize=5)
ax.tick_params(axis="y", length=0, pad=1)
ax.set_ylim(-0.7, len(piv) - 0.3)
ax.set_xlim(0, 1)
ax.set_xlabel("Colocalization with QTLs (CLPP)")
ax.legend(loc="lower right", fontsize=5.5, borderaxespad=0.1)
panel_letter(fig, ax, "E", dx_mm=-12)

# ---------------------------------------------------------------- F: replication, observed vs expected z
R = read_tsv("replication.tsv")
ax = mm_axes(fig, 128, 10, 38, 50)
style_axes(ax)
lab = {"qatar": "Qatari plasma", "ages": "Icelandic serum", "csf": "CSF"}
colr = {"qatar": PAL["magenta"], "ages": PAL["violet"], "csf": PAL["blue"]}
for c in ("csf", "qatar", "ages"):
    g = R[R.cohort == c]
    ax.scatter(g.expected_z.abs(), g.aligned_z, s=8, color=colr[c], lw=0, label=lab[c], zorder=3)
lim = max(R.expected_z.abs().max(), R.aligned_z.abs().max()) * 1.08
ax.plot([0, lim], [0, lim], color=PAL["mid"], lw=0.5)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xlim(0, lim)
ax.set_ylim(min(-3.5, R.aligned_z.min() * 1.1), lim)
for r in R[(R.cohort != "csf") & R.target.isin(["MET", "ITGA5", "CDH3"])].itertuples():
    ax.text(abs(r.expected_z) + 0.15, r.aligned_z, r.target, fontsize=5, va="center")
ax.set_xlabel("Expected z (UKB-PPP effect)")
ax.set_ylabel("Observed z, same direction")
ax.legend(loc="upper left", fontsize=5.5, handletextpad=0.2)
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "tspan14-type1-proteins"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
