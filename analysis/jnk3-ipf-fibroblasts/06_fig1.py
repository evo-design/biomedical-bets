"""Figure 1: MAPK10 in human IPF lungs. Alveolar fibroblasts by donor and study, MAPK10 by cell type, the share of
MAPK10 reads by cell type, and the bulk rise before and after adjusting for ciliated-cell signal.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "jnk3-ipf-fibroblasts" / "fig1.png"
C_CTL, C_IPF = PAL["dusty"], PAL["magenta"]
FIB = ["Alveolar fibroblasts", "Adventitial fibroblasts", "Peribronchial fibroblasts", "Myofibroblasts",
       "Subpleural fibroblasts"]
INDEP = ["Misharin_Budinger_2018", "Sheppard_2020", "Schiller_2020"]


def lg(x):
    return np.log10(np.asarray(x, float) + 1)


def log_ticks(ax, axis, vals=(0, 10, 100, 1000)):
    t = lg(vals)
    lab = [f"{v:,}" for v in vals]
    if axis == "y":
        ax.set_yticks(t)
        ax.set_yticklabels(lab)
    else:
        ax.set_xticks(t)
        ax.set_xticklabels(lab)


T = pd.read_csv(RES / "hlca_donors.tsv", sep="\t")
CT = pd.read_csv(RES / "hlca_celltypes.tsv", sep="\t")
B = pd.read_csv(RES / "bulk_mapk10.tsv", sep="\t")

fig = new_figure(height_mm=64)
rng = np.random.default_rng(3)

# ------------------------------------------------------------------ A: alveolar fibroblasts, donor level
axA = mm_axes(fig, 12, 14, 43, 44)
style_axes(axA)
groups = [("Kaminski", T.study == "Kaminski_2020"), ("Banovich\nand Kropski", T.study == "Banovich_Kropski_2020"),
          ("Three other\nstudies", T.study.isin(INDEP))]
for i, (lab, m) in enumerate(groups):
    for cond, dx, col in (("Healthy", -0.19, C_CTL), ("IPF", 0.19, C_IPF)):
        v = T.loc[m & (T.cond == cond), "AF_MAPK10"].dropna().values
        x = i + dx + rng.uniform(-0.08, 0.08, len(v))
        axA.scatter(x, lg(v), s=7, color=col, edgecolor="white", linewidth=0.3, zorder=3)
        axA.plot([i + dx - 0.14, i + dx + 0.14], [lg(v.mean())] * 2, color=PAL["ink"], lw=0.8, zorder=4)
axA.set_xticks(range(len(groups)))
axA.set_xticklabels([g[0] for g in groups])
axA.set_xlim(-0.6, len(groups) - 0.4)
axA.set_ylim(-0.08, lg(1500))
log_ticks(axA, "y")
axA.set_ylabel(f"{gene('MAPK10')} in alveolar fibroblasts (CPM)")
axA.legend(handles=[Line2D([], [], marker="o", ls="", color=C_CTL, ms=3, label="Control"),
                    Line2D([], [], marker="o", ls="", color=C_IPF, ms=3, label="IPF")],
           loc="upper right", bbox_to_anchor=(1.02, 1.04), ncol=2)
panel_letter(fig, axA, "A", dx_mm=-11)

# ------------------------------------------------------------------ B: MAPK10 by cell type (two main studies)
axB = mm_axes(fig, 83, 14, 22, 44)
style_axes(axB)
main = CT[CT.set == "main"].set_index(["ct", "cond"])
cts = ["Multiciliated", "Goblet", "AT2", "AT1", "Alveolar fibroblasts", "Adventitial fibroblasts"]
for k, c in enumerate(cts):
    y = len(cts) - 1 - k
    h, d = main.loc[(c, "Healthy")].mapk10_cpm, main.loc[(c, "IPF")].mapk10_cpm
    axB.plot(lg([h, d]), [y, y], color=PAL["mid"], lw=0.8, zorder=1)
    axB.scatter(lg([h]), [y], s=9, color=C_CTL, edgecolor="white", linewidth=0.3, zorder=3)
    axB.scatter(lg([d]), [y], s=9, color=C_IPF, edgecolor="white", linewidth=0.3, zorder=3)
axB.set_yticks(range(len(cts)))
axB.set_yticklabels(list(reversed(cts)))
axB.set_ylim(-0.6, len(cts) - 0.4)
axB.set_xlim(lg(1), lg(1000))
log_ticks(axB, "x", (1, 10, 100, 1000))
axB.set_xlabel(f"{gene('MAPK10')} (CPM)")
panel_letter(fig, axB, "B", dx_mm=-24)

# ------------------------------------------------------------------ C: share of MAPK10 reads by cell type
axC = mm_axes(fig, 114, 14, 11, 44)
style_axes(axC)
mm = CT[CT.set == "main"]
parts = [("Multiciliated", lambda s: s.ct == "Multiciliated", PAL["violet_mid"]),
         ("AT2", lambda s: s.ct == "AT2", PAL["sage_light"]),
         ("Fibroblasts", lambda s: s.ct.isin(FIB), PAL["peach"]),
         ("Other", lambda s: ~s.ct.isin(FIB + ["Multiciliated", "AT2"]), PAL["light"])]
for i, cond in enumerate(["Healthy", "IPF"]):
    s = mm[mm.cond == cond]
    bottom = 0.0
    for lab, f, col in parts:
        v = 100 * s[f(s)].umi_share.sum()
        axC.bar(i, v, bottom=bottom, width=0.7, color=col, edgecolor="white", linewidth=0.3)
        bottom += v
axC.set_xticks([0, 1])
axC.set_xticklabels(["Control", "IPF"], rotation=45, ha="right", rotation_mode="anchor")
axC.set_xlim(-0.6, 1.6)
axC.set_ylim(0, 100)
axC.set_ylabel(f"Share of {gene('MAPK10')} reads (%)")
axC.legend(handles=[Patch(color=c, label=l) for l, _, c in reversed(parts)], loc="upper left",
           bbox_to_anchor=(1.0, 1.0), handlelength=0.8)
panel_letter(fig, axC, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: bulk cohorts, raw and ciliated-adjusted
axD = mm_axes(fig, 153, 14, 17, 44)
style_axes(axD)
bm = B[B.gene == "MAPK10"].reset_index(drop=True)
for i, r in bm.iterrows():
    tr = stats.t.ppf(0.975, r.n_ipf + r.n_ctl - 2)
    ta = stats.t.ppf(0.975, r.ciladj_dof)
    for dx, est, se, t, face in ((-0.15, r.raw_coef, r.raw_se, tr, C_IPF), (0.15, r.ciladj_coef, r.ciladj_se, ta, "white")):
        axD.plot([i + dx] * 2, [est - t * se, est + t * se], color=PAL["ink2"], lw=0.6, zorder=2)
        axD.scatter([i + dx], [est], s=10, facecolor=face, edgecolor=C_IPF, linewidth=0.6, zorder=3)
axD.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
axD.set_xticks(range(len(bm)))
axD.set_xticklabels(bm.cohort, rotation=45, ha="right", rotation_mode="anchor")
axD.set_xlim(-0.6, len(bm) - 0.4)
axD.set_ylim(-0.3, 1.25)
axD.set_ylabel(f"{gene('MAPK10')} log$_2$ fold change in IPF")
axD.legend(handles=[Line2D([], [], marker="o", ls="", markerfacecolor=C_IPF, markeredgecolor=C_IPF, ms=3,
                           label="Unadjusted"),
                    Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=C_IPF, ms=3,
                           label="Adjusted")],
           loc="upper left", bbox_to_anchor=(-0.02, 1.06))
panel_letter(fig, axD, "D", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
