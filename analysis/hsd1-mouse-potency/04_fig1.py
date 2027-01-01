"""Figure 1: within a paper, mouse 11beta-HSD1 IC50 values scatter more widely around human values than mouse values of
other targets do, and series with a narrow potency range lose rank agreement. Reads only results/ and numbers.json.
Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import AN, NARROW_LOG_SPAN, REPO, RES, SLUG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(AN / "numbers.json"))
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
SITE.mkdir(parents=True, exist_ok=True)
P = pd.read_csv(RES / "bindingdb_panels.tsv", sep="\t")
ex = pd.read_csv(RES / "example_panel.tsv", sep="\t")
C = pd.read_csv(RES / "chembl_mouse_ic50_panels.tsv", sep="\t")
X = pd.read_csv(RES / "chembl_hsd_human_crossassay.tsv", sep="\t")
per4 = pd.read_csv(RES / "chembl_targets_ge4_panels.tsv", sep="\t")
HSD = "11-beta-hydroxysteroid dehydrogenase 1"
HC, OC = PAL["magenta"], PAL["dusty"]
rng = np.random.default_rng(5)


def strip(ax, i, v, col, w=0.22):
    ax.scatter(i + rng.uniform(-w, w, len(v)), v, s=6, color=col, lw=0, alpha=0.85, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=INK, lw=0.9, zorder=4)


fig = new_figure(112)
TOP, BOT, H = 66, 14, 38

# (A) the most discordant series
ax = mm_axes(fig, 14, TOP, 40, H)
style_axes(ax)
mb = ex.animal == ex.animal.min()
hb = ex.human == ex.human.min()
oth = ~(mb | hb)
ax.scatter(ex.animal[oth], ex.human[oth], s=12, color=PAL["mid"], lw=0, zorder=3)
ax.scatter(ex.animal[mb], ex.human[mb], s=16, color=HC, lw=0, zorder=4)
ax.scatter(ex.animal[hb], ex.human[hb], s=16, color=PAL["blue"], lw=0, zorder=4)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.6, 80)
ax.set_ylim(2.5, 80)
ax.set_xticks([1, 10])
ax.set_xticklabels(["1", "10"])
ax.set_yticks([3, 10, 30])
ax.set_yticklabels(["3", "10", "30"])
ax.minorticks_off()
ax.set_xlabel("Mouse IC50 (nM)")
ax.set_ylabel("Human IC50 (nM)")
ax.text(1.25, 50, "best on mouse", fontsize=6, ha="left", va="center")
ax.text(9.5, 3.6, "best on human", fontsize=6, ha="left", va="center")
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) scatter SD per panel in BindingDB
ax = mm_axes(fig, 70, TOP, 38, H)
style_axes(ax, grid=True)
h = P[P.hsd_mouse_ic50.astype(str) == "True"].scatter_sd
om = P[(P.rec != HSD) & (P.sp == "MOUSE") & (P.endpoint == "IC50")].scatter_sd
oa = P[P.rec != HSD].scatter_sd
for i, (v, col) in enumerate([(h, HC), (om, OC), (oa, PAL["mid"])]):
    strip(ax, i, v.values, col)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["11β-HSD1,\nmouse", "Others,\nmouse", "Others,\nall series"])
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(0, 1.6)
ax.set_ylabel("Scatter SD, log10(rodent / human)")
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) ChEMBL re-analysis: median scatter by target (targets with at least 4 panels)
ax = mm_axes(fig, 126, TOP, 40, H)
style_axes(ax, grid=True)
xs = np.arange(len(per4))
ax.bar(xs, per4.median_sd, width=0.62, color=[HC if s == "HSD11B1" else PAL["blue_light"] for s in per4.sym], lw=0, zorder=3)
for i, r in per4.iterrows():
    ax.text(i, r.median_sd + 0.015, str(int(r.panels)), ha="center", va="bottom", fontsize=5.5)
ax.axhline(NUM["chembl"]["other_median_sd_3"], color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=2)
ax.set_xticks(xs)
ax.set_xticklabels([gene(s) for s in per4.sym], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylim(0, 0.75)
ax.set_ylabel("Median scatter SD (ChEMBL)")
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) species versus assay: mouse-human against human-human (two assays) for 11beta-HSD1 in ChEMBL
ax = mm_axes(fig, 14, BOT, 40, H)
style_axes(ax, grid=True)
strip(ax, 0, C[C.sym == "HSD11B1"].scatter_sd.values, HC)
strip(ax, 1, X.scatter_sd.values, PAL["violet_mid"])
ax.set_xticks([0, 1])
ax.set_xticklabels(["Mouse vs\nhuman", "Human vs human,\ntwo assays"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 1.6)
ax.set_ylabel("11β-HSD1 scatter SD (ChEMBL)")
panel_letter(fig, ax, "D", dx_mm=-11)

# (E) rank agreement against the human potency range
ax = mm_axes(fig, 70, BOT, 96, H)
style_axes(ax, grid=True)
o = P[P.hsd_mouse_ic50.astype(str) != "True"]
hh = P[P.hsd_mouse_ic50.astype(str) == "True"]
ax.scatter(o.log_span_h, o.rho, s=6, color=PAL["mid"], lw=0, zorder=3, label="Other series")
ax.scatter(hh.log_span_h, hh.rho, s=10, color=HC, lw=0, zorder=4, label="11β-HSD1, mouse IC50")
ax.axvline(NARROW_LOG_SPAN, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=2)
ax.axhline(0.1, color=PAL["ink2"], lw=0.6, ls=(0, (1, 1.5)), zorder=2)
# x limits cover every series (human ranges from about 2-fold to over a million-fold)
x_lo = min(0.5, np.floor(10 * P.log_span_h.min()) / 10 - 0.1)
x_hi = max(5.2, np.ceil(10 * P.log_span_h.max()) / 10 + 0.1)
ax.set_xlim(x_lo, x_hi)
ax.set_ylim(-0.45, 1.05)
xt = [k for k in range(1, 8) if k <= x_hi]
ax.set_xticks(xt)
ax.set_xticklabels([f"{10 ** k:,}" for k in xt])
ax.set_xlabel("Human potency range within the series (max / min, fold)")
ax.set_ylabel("Spearman ρ, rodent vs human")
ax.legend(frameon=False, fontsize=6, loc="lower right", handletextpad=0.3, borderaxespad=0.2)
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
