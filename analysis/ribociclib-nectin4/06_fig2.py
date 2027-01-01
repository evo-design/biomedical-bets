#!/usr/bin/env python3
"""Figure 2 for ribociclib-nectin4: what bounds the FELINE result.

Reads results/ tables and results/numbers_{feline,bulk}.json; writes analysis/ribociclib-nectin4/figures/fig2.{pdf,png}
and copies the PNG to site/assets/figures/ribociclib-nectin4/fig2.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "ribociclib-nectin4" / "fig2.png"
SITE.parent.mkdir(parents=True, exist_ok=True)
N = json.load(open(RES / "numbers_feline.json"))
NB = json.load(open(RES / "numbers_bulk.json"))
C_LET, C_COMBO, C_OTHER, C_X = PAL["blue"], PAL["magenta"], PAL["mid"], PAL["violet"]
rng = np.random.default_rng(2)

fig = new_figure(height_mm=62)
Y0, H = 20, 36


def ci_bar(ax, x, e, col, w=0.28):
    ax.plot([x - w, x + w], [e["est"]] * 2, color=INK, lw=1.0, zorder=4)
    ax.plot([x, x], [e["lo"], e["hi"]], color=INK, lw=0.7, zorder=4)


# ------------------------------------------------------------------ A: within-arm change, FELINE and POETIC
ax = mm_axes(fig, 14, Y0, 28, H)
style_axes(ax)
rows = [(0, N["within_letrozole"], C_LET), (1, N["within_combo"], C_COMBO),
        (2.6, NB["poetic_control_within"], C_OTHER), (3.6, NB["poetic_ai_within"], C_LET)]
for x, e, col in rows:
    ax.plot([x, x], [e["lo"], e["hi"]], color=col, lw=1.0, solid_capstyle="butt")
    ax.scatter([x], [e["est"]], s=16, color=col, zorder=3, edgecolor="white", linewidth=0.4)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([0, 1, 2.6, 3.6])
ax.set_xticklabels(["Letrozole\n+ placebo", "Ribociclib\n+ letrozole", "No\ntreatment", "Aromatase\ninhibitor"],
                   fontsize=5.5, rotation=90)
ax.text(0.5, 0.62, "FELINE", ha="center", va="bottom", fontsize=6)
ax.text(3.1, 0.62, "POETIC", ha="center", va="bottom", fontsize=6)
ax.set_xlim(-0.6, 4.2)
ax.set_ylim(-0.55, 0.75)
ax.set_ylabel(f"Mean change in {gene('NECTIN4')}, log$_2$ units")
panel_letter(fig, ax, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: malignant vs normal-labeled epithelium
sp = pd.read_csv(RES / "specificity_patients.tsv", sep="\t")
ax = mm_axes(fig, 55, Y0, 28, H)
style_axes(ax)
lim = (-1.6, 2.0)
ax.plot(lim, lim, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.axhline(0, color=PAL["light"], lw=0.4, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.4, zorder=0)
for armv, col in ((0.0, C_LET), (1.0, C_COMBO)):
    d = sp[sp.combo == armv]
    ax.scatter(d["d_epi_ncount"], d["d_mal_ncount"], s=10, color=col, edgecolor="white", linewidth=0.3, zorder=3)
ax.set_xlim(lim)
ax.set_ylim(lim)
ax.set_xlabel("Change, normal-labeled\nepithelial nuclei")
ax.set_ylabel("Change, malignant nuclei")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C_COMBO, ms=3,
                          label=f"Ribociclib + letrozole ({N['spec_n_combo']})"),
                   Line2D([], [], marker="o", ls="", color=C_LET, ms=3,
                          label=f"Letrozole + placebo ({N['spec_n_letrozole']})")],
          loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, ax, "B", dx_mm=-10)

# ------------------------------------------------------------------ C: day 180
pt = pd.read_csv(RES / "nectin4_day180_patients.tsv", sep="\t")
ax = mm_axes(fig, 99, Y0, 19, H)
style_axes(ax)
for xi, (armv, col) in enumerate(((0.0, C_LET), (1.0, C_COMBO))):
    d = pt[pt.combo == armv]
    jit = rng.uniform(-0.17, 0.17, len(d))
    ax.scatter(xi + jit, d["delta"], s=8, facecolor="white", edgecolor=col, linewidth=0.7, zorder=3)
    x = d["delta"].values
    m, se = x.mean(), x.std(ddof=1) / np.sqrt(len(x))
    q = stats.t.ppf(0.975, len(x) - 1)
    ci_bar(ax, xi, {"est": m, "lo": m - q * se, "hi": m + q * se}, col)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
ax.set_xticks([0, 1])
ax.set_xticklabels([f"Letrozole\n+ placebo ({N['d180_n_letrozole']})", f"Ribociclib\n+ letrozole ({N['d180_n_combo']})"],
                   fontsize=5.5, rotation=90)
ax.set_xlim(-0.6, 1.6)
ax.set_ylabel(f"Day 180 minus day 0, {gene('NECTIN4')},\nlog$_2$(CPM + 1)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: MCF-7 xenografts
xm = pd.read_csv(RES / "xenograft_mice.tsv", sep="\t")
ax = mm_axes(fig, 131, Y0, 20, H)
style_axes(ax)
groups = [("Vehicle", C_OTHER), ("Ribociclib", C_X), ("Palbociclib", C_X), ("Abemaciclib", C_X)]
for xi, (g_, col) in enumerate(groups):
    d = xm[xm.drug == g_]["y"].values
    jit = rng.uniform(-0.18, 0.18, len(d))
    ax.scatter(xi + jit, d, s=7, color=col, edgecolor="white", linewidth=0.3, zorder=3)
    ax.plot([xi - 0.3, xi + 0.3], [d.mean()] * 2, color=INK, lw=1.0, zorder=4)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([f"{g_} ({int((xm.drug == g_).sum())})" for g_, _ in groups], rotation=90, fontsize=5.5)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylabel(f"Xenograft {gene('NECTIN4')},\nlog$_2$(CPM + 1)")
panel_letter(fig, ax, "D", dx_mm=-10)

# ------------------------------------------------------------------ E: NeoPalAna
npa = pd.read_csv(RES / "neopalana_pairs.tsv", sep="\t")
ax = mm_axes(fig, 162, Y0, 9, H)
style_axes(ax)
for r in npa.itertuples():
    ax.plot([0, 1], [r.C1D1, r.C1D15], color=PAL["mid2"], lw=0.5, zorder=1)
ax.scatter(np.zeros(len(npa)), npa["C1D1"], s=5, color=C_LET, zorder=2, edgecolor="none")
ax.scatter(np.ones(len(npa)), npa["C1D15"], s=5, color=C_X, zorder=2, edgecolor="none")
ax.plot([0, 1], [npa["C1D1"].mean(), npa["C1D15"].mean()], color=INK, lw=1.0, zorder=3)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Anastrozole", "+ palbociclib"], rotation=90, fontsize=5.5)
ax.set_xlim(-0.35, 1.35)
ax.set_ylabel(f"{gene('NECTIN4')}, log$_2$ ratio")
panel_letter(fig, ax, "E", dx_mm=-10)

audit_text(fig)
OUT.parent.mkdir(exist_ok=True)
save(fig, str(OUT))
shutil.copy(str(OUT) + ".png", SITE)
print("saved", OUT)
