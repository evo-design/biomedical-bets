"""Figure 2: Stk10 knockout mice lose blood lymphocytes but keep splenic T and B cells; Finnish carriers show no clear
infection excess; approved kinase inhibitors bind STK10 inconsistently across two profiling studies.
Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import RES, REPO  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
AN = pd.read_csv(RES / "impc_blood_animals.tsv", sep="\t")
SP = pd.read_csv(RES / "impc_spleen.tsv", sep="\t")
INF = pd.read_csv(RES / "finngen_r13_infections.tsv", sep="\t")
DR = pd.read_csv(RES / "drugs_stk10.tsv", sep="\t")
C_KO, C_CTRL = PAL["magenta"], PAL["mid"]
rng = np.random.default_rng(11)

fig = new_figure(height_mm=100)


def blood_panel(ax, param, ylab):
    style_axes(ax)
    xs = {("female", "control"): 0, ("female", "knockout"): 1, ("male", "control"): 2.6, ("male", "knockout"): 3.6}
    for (sex, grp), x in xs.items():
        v = AN[(AN.parameter == param) & (AN.sex == sex) & (AN.group == grp)].value.values
        if grp == "control":
            q1, med, q3 = np.percentile(v, [25, 50, 75])
            lo, hi = np.percentile(v, [5, 95])
            ax.add_patch(__import__("matplotlib").patches.Rectangle((x - 0.3, q1), 0.6, q3 - q1, color=PAL["light"], lw=0))
            ax.plot([x, x], [lo, q1], color=C_CTRL, lw=0.6)
            ax.plot([x, x], [q3, hi], color=C_CTRL, lw=0.6)
            ax.plot([x - 0.3, x + 0.3], [med, med], color=INK, lw=0.8)
        else:
            jit = rng.uniform(-0.18, 0.18, len(v))
            ax.scatter(x + jit, v, s=9, color=C_KO, lw=0, zorder=3)
            ax.plot([x - 0.28, x + 0.28], [np.median(v)] * 2, color=INK, lw=0.8, zorder=4)
    ax.set_xticks([0, 1, 2.6, 3.6])
    ax.set_xticklabels(["Ctrl", "KO", "Ctrl", "KO"])
    ax.set_xlim(-0.6, 4.2)
    ax.text(0.5, -0.17, "Female", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
    ax.text(3.1, -0.17, "Male", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
    ax.set_ylabel(ylab)


# ---------------------------------------------------------------- A, B: blood counts
axA = mm_axes(fig, 12, 61, 30, 34)
blood_panel(axA, "lymphocyte_count", r"Lymphocytes ($10^3$ per $\mu$l)")
axA.set_ylim(0, 9)
panel_letter(fig, axA, "A", dx_mm=-10)
axB = mm_axes(fig, 56, 61, 30, 34)
blood_panel(axB, "neutrophil_count", r"Neutrophils ($10^3$ per $\mu$l)")
axB.set_ylim(0, 2.6)
panel_letter(fig, axB, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: spleen vs blood ratios
lab = {"T cells": "T cells", "CD4 T cells": "CD4 T cells", "CD8+ T cells": "CD8 T cells", "Naïve CD8+ T cells": "Naive CD8 T cells",
       "Effector CD8+ T cells": "Effector CD8 T cells", "B cells": "B cells", "Follicular B cells": "Follicular B cells",
       "Marginal zone B cells": "Marginal zone B cells", "NK cells": "NK cells", "NKT cells (panel A)": "NKT cells"}
rows = [("Blood lymphocytes", N["impc"]["blood_ratio_f"], N["impc"]["blood_ratio_m"], True)]
rows += [(lab[r.population], r.f_ratio, r.m_ratio, False) for r in SP.itertuples()]
axC = mm_axes(fig, 122, 61, 46, 34)
style_axes(axC)
axC.set_yscale("linear")
for i, (name, f, m, isblood) in enumerate(rows):
    c = C_KO if isblood else PAL["blue"]
    axC.plot([min(f, m), max(f, m)], [i, i], color=c, lw=0.6, zorder=2)
    axC.scatter([f], [i], s=12, marker="o", color=c, lw=0, zorder=3)
    axC.scatter([m], [i], s=12, marker="s", facecolor="white", edgecolor=c, lw=0.7, zorder=3)
axC.set_xscale("log", base=2)
axC.set_xlim(0.3, 1.6)
axC.set_xticks([0.35, 0.5, 0.7, 1, 1.4])
axC.set_xticklabels(["0.35", "0.5", "0.7", "1", "1.4"])
axC.minorticks_off()
axC.axvline(1, color=INK, lw=0.5)
axC.axhline(0.5, color=PAL["mid2"], lw=0.4)
axC.set_yticks(range(len(rows)))
axC.set_yticklabels([r[0] for r in rows], fontsize=5.5)
axC.set_ylim(len(rows) - 0.4, -0.6)
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_xlabel("Knockout / control (mean)")
axC.scatter([], [], s=12, marker="o", color=PAL["ink2"], lw=0, label="female")
axC.scatter([], [], s=12, marker="s", facecolor="white", edgecolor=PAL["ink2"], lw=0.7, label="male")
axC.legend(loc="lower right", bbox_to_anchor=(1.02, 0.0), ncol=1, handletextpad=0.2)
panel_letter(fig, axC, "C", dx_mm=-30)

# ---------------------------------------------------------------- D: infection endpoints in FinnGen carriers
axD = mm_axes(fig, 12, 10, 64, 34)
style_axes(axD)
lp = -np.log10(INF.p)
axD.scatter(INF.OR, lp, s=9, color=PAL["violet"], lw=0, zorder=3, alpha=0.85)
axD.axhline(-np.log10(N["infections"]["bonferroni"]), color=INK, lw=0.5, ls=(0, (3, 2)))
axD.axvline(1, color=INK, lw=0.5)
axD.set_xscale("log", base=2)
axD.set_xticks([0.5, 1, 2, 4])
axD.set_xticklabels(["0.5", "1", "2", "4"])
axD.minorticks_off()
axD.set_xlim(0.45, 6)
axD.set_ylim(0, 3.4)
axD.set_xlabel("Odds ratio, frameshift carriers")
axD.set_ylabel(r"$-$log$_{10}$ P")
# labels sit away from the cloud of points, joined to their point by a thin leader line
for ph, name, tx, ty, ha in [("AB1_ZOSTER", "herpes zoster", 1.6, 0.12, "left"), ("J10_PNEUMONIA", "pneumonia", 0.95, 0.78, "right"),
                             ("AB1_HERPES_SIMPLEX_WIDE", "herpes simplex", 1.55, 1.95, "left")]:
    r = INF[INF.PHENO == ph].iloc[0]
    axD.scatter([r.OR], [-np.log10(r.p)], s=12, facecolor="none", edgecolor=INK, lw=0.6, zorder=4)
    axD.annotate(name, xy=(r.OR, -np.log10(r.p)), xytext=(tx, ty), ha=ha, va="center", fontsize=5.5,
                 arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=1, shrinkB=2.5))
axD.text(5.8, -np.log10(N["infections"]["bonferroni"]) + 0.06, "Bonferroni", ha="right", va="bottom", fontsize=5.5)
panel_letter(fig, axD, "D", dx_mm=-10)

# ---------------------------------------------------------------- E: STK10 binding of approved kinase inhibitors
d = DR[(DR.max_phase == 4) & DR.kd_nM_davis2011.notna() & DR.kd_nM_klaeger2017.notna()].copy()
axE = mm_axes(fig, 104, 10, 34, 34)
style_axes(axE)
strong = (d.kd_nM_davis2011 <= 100) & (~d.censored_davis2011.astype(bool))
for msk, c in [(~strong, PAL["mid"]), (strong, PAL["blue"])]:
    s = d[msk]
    cen = s.censored_klaeger2017.astype(bool) | s.censored_davis2011.astype(bool)
    axE.scatter(s[~cen].kd_nM_davis2011, s[~cen].kd_nM_klaeger2017, s=10, color=c, lw=0, zorder=3)
    axE.scatter(s[cen].kd_nM_davis2011, s[cen].kd_nM_klaeger2017, s=10, facecolor="white", edgecolor=c, lw=0.6, zorder=3)
axE.set_xscale("log")
axE.set_yscale("log")
axE.set_xlim(3, 5e4)
axE.set_ylim(30, 5e4)
axE.plot([3, 5e4], [3, 5e4], color=PAL["mid2"], lw=0.5, zorder=1)
axE.axvline(100, color=INK, lw=0.5, ls=(0, (3, 2)))
axE.axhline(100, color=INK, lw=0.5, ls=(0, (3, 2)))
axE.minorticks_off()
axE.set_xticks([10, 100, 1000, 10000])
axE.set_xticklabels(["10", "100", "1,000", "10,000"])
axE.set_yticks([100, 1000, 10000])
axE.set_yticklabels(["100", "1,000", "10,000"])
axE.set_xlabel("STK10 Kd, binding assay (nM)")
axE.set_ylabel("STK10 Kd, kinobeads (nM)")
for nm, dx, dy, ha in [("BOSUTINIB", 1.25, 1.25, "left"), ("ERLOTINIB", 1.25, 0.7, "left")]:
    r = d[d.pref_name == nm].iloc[0]
    axE.text(r.kd_nM_davis2011 * dx, r.kd_nM_klaeger2017 * dy, nm.lower(), ha=ha, va="center", fontsize=5.5)
panel_letter(fig, axE, "E", dx_mm=-12)

# ---------------------------------------------------------------- F: schematic of the proposed redistribution
import matplotlib.patches as mpatches  # noqa: E402
axF = mm_axes(fig, 142, 8, 29, 38)
axF.set_xlim(0, 10)
axF.set_ylim(0, 12)
axF.axis("off")
axF.add_patch(mpatches.FancyBboxPatch((0.4, 6.6), 9.2, 4.6, boxstyle="round,pad=0.2,rounding_size=0.8", fc=PAL["faint"],
                                      ec=PAL["mid"], lw=0.5))
axF.text(5, 10.6, "lymphoid tissue", ha="center", va="center", fontsize=5.5)
axF.add_patch(mpatches.FancyBboxPatch((0.4, 0.6), 9.2, 3.6, boxstyle="round,pad=0.2,rounding_size=0.8", fc="white",
                                      ec=PAL["mid"], lw=0.5))
axF.text(5, 1.3, "blood", ha="center", va="center", fontsize=5.5)
for x, y in [(2.0, 8.3), (3.6, 9.0), (5.2, 8.1), (6.8, 8.9), (8.2, 8.0), (2.8, 7.4), (7.4, 7.3)]:
    axF.add_patch(mpatches.Circle((x, y), 0.45, fc=PAL["blue_light"], ec=PAL["blue"], lw=0.5))
for x, y in [(3.5, 2.8), (6.2, 2.6)]:
    axF.add_patch(mpatches.Circle((x, y), 0.45, fc=PAL["blue_light"], ec=PAL["blue"], lw=0.5))
axF.annotate("", xy=(5, 4.6), xytext=(5, 6.5), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6, mutation_scale=6))
axF.plot([4.55, 5.45], [5.1, 6.0], color=C_KO, lw=0.9)
axF.text(5.7, 5.5, "exit?", ha="left", va="center", fontsize=5.5)
axF.text(0.4, 5.5, "less STK10", ha="left", va="center", fontsize=5.5)
panel_letter(fig, axF, "F", dx_mm=-3, dy_mm=-2)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "stk10-lymphocytes"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
