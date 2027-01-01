"""Step 10. Figure 3: the calibrator PFKP keeps its published isoform selectivity with genetic complex I loss.
Reads results/ only; writes figures/fig3.{pdf,png} and copies the PNG to site/assets/figures/pgp-oxphos-defects/."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

sys.path.insert(0, str(HERE))
from common import CIQ, ISOFORMS, OXQ, RES, load  # noqa: E402

h, dm = load("pfk_hap1.json"), load("pfk_depmap.json")
ci = pd.read_csv(RES / "pfk_hap1_ci_qgi.tsv", sep="\t", index_col=0)
bq = pd.read_csv(RES / "pfk_hap1_by_query.tsv", sep="\t")
dp = pd.read_csv(RES / "pfk_depmap_isoforms.tsv", sep="\t")
GREY, OX_C = PAL["mid"], PAL["magenta"]
ISO_C = {"PFKP": PAL["blue"], "PFKL": PAL["violet"], "PFKM": PAL["violet"]}
rng = np.random.default_rng(0)

fig = new_figure(height_mm=66)
Y0, HH = 11, 44

# ------------------------------------------------------------------ A: genome-wide qGI in the two complex I queries
ax = mm_axes(fig, 11, Y0, 35, HH)
style_axes(ax)
ax.scatter(ci.FOXRED1, ci.NDUFA2, s=0.8, c=GREY, lw=0, rasterized=True, zorder=2)
for v in (-0.3,):
    ax.axvline(v, color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)), zorder=1)
    ax.axhline(v, color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)), zorder=1)
# label position (x, y) in data units; a leader line is drawn when the label sits away from the point
lab = {"PFKP": (ISO_C["PFKP"], None), "PFKL": (ISO_C["PFKL"], (0.75, -1.05)), "PFKM": (ISO_C["PFKM"], (0.75, -1.6)),
       "GOT1": (PAL["ink2"], None), "PGP": (OX_C, None)}
for g, (c, pos) in lab.items():
    row = ci[ci.symbol == g]
    if len(row) != 1:
        raise RuntimeError(f"{g} not found once in pfk_hap1_ci_qgi.tsv")
    x, y = float(row.FOXRED1.iloc[0]), float(row.NDUFA2.iloc[0])
    ax.scatter(x, y, s=13, c=c, edgecolors="white", lw=0.4, zorder=5)
    if pos is None:
        ax.text(x + 0.17, y, gene(g), fontsize=6, ha="left", va="center", zorder=6)
    else:
        ax.plot([x, pos[0] - 0.05], [y, pos[1]], color=PAL["ink2"], lw=0.4, zorder=4)
        ax.text(pos[0], pos[1], gene(g), fontsize=6, ha="left", va="center", zorder=6)
ax.set_xlim(-2.9, 1.9)
ax.set_ylim(-4.2, 1.9)
ax.set_xticks([-2, -1, 0, 1])
ax.set_yticks([-4, -3, -2, -1, 0, 1])
ax.set_xlabel(f"qGI with {gene('FOXRED1')} knockout")
ax.set_ylabel(f"qGI with {gene('NDUFA2')} knockout")

# ------------------------------------------------------------------ B: each isoform across the 222 query knockouts
ax = mm_axes(fig, 58, Y0, 36, HH)
style_axes(ax)
for i, g in enumerate(ISOFORMS):
    s = bq[bq.gene == g]
    bg = s[~s["query"].isin(OXQ)]
    xj = i + rng.uniform(-0.28, 0.12, len(bg))
    nc = ~bg.neg_call.values
    ax.scatter(xj[nc], bg.qGI.values[nc], s=2.2, c=GREY, lw=0, zorder=2, rasterized=True)
    ax.scatter(xj[~nc], bg.qGI.values[~nc], s=4, c=GREY, edgecolors=PAL["ink2"], lw=0.4, zorder=3)
    ox = s[s["query"].isin(OXQ)].sort_values("qGI")
    xo = i + 0.24 + np.linspace(-0.04, 0.04, len(ox))
    for xx, (_, rr) in zip(xo, ox.iterrows()):
        filled = bool(rr.neg_call)
        ax.scatter(xx, rr.qGI, s=9, c=OX_C if filled else "white", edgecolors=OX_C, lw=0.6, zorder=4)
    if g == "PFKP":
        for q, name, dy in (("FOXRED1", "FOXRED1", 0.08), ("ATP5J", "ATP5PF", 0.0), ("NDUFA2", "NDUFA2", -0.08),
                            ("ATP5L", "ATP5MG", 0.0)):
            v = float(ox.loc[ox["query"] == q, "qGI"].iloc[0])
            ax.text(i + 0.36, v + dy, gene(name), fontsize=5.5, ha="left", va="center")
ax.axhline(-0.3, color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)), zorder=1)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks(range(3))
ax.set_xticklabels([gene(g) for g in ISOFORMS])
ax.set_xlim(-0.5, 2.75)
b_vals = bq[bq.gene.isin(ISOFORMS)].qGI.to_numpy()
ax.set_ylim(min(-2.15, np.nanmin(b_vals) - 0.07), max(1.0, np.nanmax(b_vals) + 0.07))   # cover every query
ax.set_ylabel("Interaction score (qGI)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=2.6, mfc=GREY, mec="none", label=f"Other queries ({h['n_queries'] - h['n_oxphos_queries']})"),
                   Line2D([], [], marker="o", ls="", ms=3.2, mfc=OX_C, mec=OX_C, label="OXPHOS-related, called"),
                   Line2D([], [], marker="o", ls="", ms=3.2, mfc="white", mec=OX_C, label="OXPHOS-related, not called")],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=5.5, ncol=1)

# ------------------------------------------------------------------ C: K562 inhibitor screens (To et al. 2019)
ax = mm_axes(fig, 106, Y0, 18, HH)
style_axes(ax)
k = h["k562_to2019"]
drugs = list(k)
for i, g in enumerate(ISOFORMS):
    v = np.array([k[d][g]["dZ"] for d in drugs])
    ax.scatter(i + np.linspace(-0.2, 0.2, len(v)), v, s=9, c=ISO_C[g], lw=0, zorder=3)
ax.axhline(-2.4, color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)), zorder=1)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks(range(3))
ax.set_xticklabels([gene(g) for g in ISOFORMS])
ax.set_xlim(-0.5, 2.5)
ax.set_ylim(-5.2, 1.2)
ax.set_ylabel("K562 drug-modifier score (dZ)")

# ------------------------------------------------------------------ D: DepMap, complex I-low lines
ax = mm_axes(fig, 137, Y0, 33, HH)
style_axes(ax)
for i, g in enumerate(ISOFORMS):
    for j, (lowflag, c) in enumerate(((False, GREY), (True, OX_C))):
        v = dp.loc[dp.ci_low == lowflag, f"{g}_gene_effect"].dropna()
        x0 = 2.6 * i + j
        ax.scatter(x0 + rng.uniform(-0.3, 0.3, len(v)), v, s=1.2, c=c, lw=0, rasterized=True, zorder=2)
        q1, md, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([x0 - 0.38, x0 + 0.38], [md, md], color=PAL["ink"], lw=0.9, zorder=4)
        ax.plot([x0, x0], [q1, q3], color=PAL["ink"], lw=0.6, zorder=4)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks([0.5, 3.1, 5.7])
ax.set_xticklabels([gene(g) for g in ISOFORMS])
ax.set_xlim(-0.6, 6.6)
d_vals = dp[[f"{g}_gene_effect" for g in ISOFORMS]].to_numpy().ravel()
ax.set_ylim(min(-1.0, np.nanmin(d_vals) - 0.05), max(0.8, np.nanmax(d_vals) + 0.07))   # cover every line
ax.set_ylabel("Gene effect (Chronos)")
nl, nr = dm["n_low"], dm["n_rest"]
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=2.6, mfc=GREY, mec="none", label=f"Other lines ({nr})"),
                   Line2D([], [], marker="o", ls="", ms=2.6, mfc=OX_C, mec="none",
                          label=f"Complex I-low lines ({nl})")],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=5.5)

for a, l in zip(fig.axes, "ABCD"):
    panel_letter(fig, a, l, dx_mm=-10.5, dy_mm=8.0)
audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig3"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "pgp-oxphos-defects"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig3.png", site / "fig3.png")
print("fig3 written")
