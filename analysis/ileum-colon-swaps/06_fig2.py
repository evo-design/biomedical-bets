"""Figure 2: what the exchanged samples do to a metaplasia analysis (reads results/ and numbers.json only)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from scipy import stats

from common import FIG, HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
met = json.load(open(RES / "metaplasia.json"))
top = pd.read_csv(RES / "top20_inflamed_colon.tsv", sep="\t")
sw = pd.read_csv(RES / "scores_with_swaps.tsv", sep="\t")
cl = pd.read_csv(RES / "scores_cleaned.tsv", sep="\t")
ILE, COL, SWAP, META = PAL["blue"], PAL["mid"], PAL["magenta"], PAL["violet"]

fig = new_figure(height_mm=62)
Y0, H = 13, 42

# ---------------- A: top 20 inflamed biopsies by raw score ----------------
ax = mm_axes(fig, 11, Y0, 34, H)
style_axes(ax)
cols = []
for r in top.itertuples():
    if r.ileal_A:
        cols.append(SWAP)
    elif r.biopsy == met["highest_colonic"]["biopsy"]:
        cols.append(META)
    else:
        cols.append(COL)
# points rather than bars: the score is a mean log2 CPM with no natural zero, and the axis starts at 4
ax.scatter(top["rank"], top.raw_score, c=cols, s=12, lw=0, zorder=2)
ax.set_xlim(0.3, 20.7)
ax.set_ylim(4, 9)
ax.set_xticks([1, 5, 10, 15, 20])
ax.set_xlabel(f"rank among {N['metaplasia']['inflamed_n']} inflamed biopsies")
ax.set_ylabel("metaplasia score (mean log2 CPM)")
ax.scatter([], [], c=SWAP, s=12, lw=0, label="ileal identity")
ax.scatter([], [], c=META, s=12, lw=0, label="highest non-ileal")
ax.scatter([], [], c=COL, s=12, lw=0, label="colonic or intermediate")
ax.legend(loc="upper right", fontsize=5.5, borderaxespad=0.0)
panel_letter(fig, ax, "A", dx_mm=-9)

# ---------------- B: score against SATB2 ----------------
ax = mm_axes(fig, 56, Y0, 34, H)
style_axes(ax)
keep = sw[~sw.ileal_A]
ax.scatter(keep.SATB2, keep.raw_score, s=2.5, c=COL, lw=0, alpha=0.8, rasterized=True, label="kept")
ax.scatter(sw.loc[sw.ileal_A, "SATB2"], sw.loc[sw.ileal_A, "raw_score"], s=8, c=SWAP, lw=0, label="ileal identity")
hc = met["highest_colonic"]
ax.scatter([hc["SATB2"]], [sw.loc[sw.biopsy == hc["biopsy"], "raw_score"].iloc[0]], s=12, marker="D", c=META, lw=0)
ax.set_xlabel(f"{gene('SATB2')} (log2 CPM)")
ax.set_ylabel("metaplasia score (mean log2 CPM)")
ax.legend(loc="upper right", fontsize=5.5, borderaxespad=0.0, markerscale=1.3)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------- C: distribution after cleaning, one skewed component against two Gaussians ----------------
ax = mm_axes(fig, 101, Y0, 30, H)
style_axes(ax)
x = cl.score_z.values
z = (x - x.mean()) / x.std()
ax.hist(z, bins=np.linspace(-1.5, 7, 44), density=True, color=PAL["blue_light"], lw=0)
gx = np.linspace(-1.5, 7, 400)
p = met["gse193677_cleaned"]["shape_score"]["jsu_params"]
ax.plot(gx, stats.johnsonsu.pdf(gx, *p), color=PAL["blue_dark"], lw=0.8, label="Johnson-SU")
w_, m_, s_ = (met["gse193677_cleaned"]["shape_score"][k] for k in ("gmm2_weights", "gmm2_means", "gmm2_sds"))
mix = sum(wi * stats.norm.pdf(gx, mi, si) for wi, mi, si in zip(w_, m_, s_))
ax.plot(gx, mix, color=SWAP, lw=0.8, ls=(0, (2, 1.5)), label="two Gaussians")
ax.set_xlabel("standardized score, cleaned")
ax.set_ylabel("density")
ax.set_xlim(-1.5, 7)
ax.legend(loc="upper right", fontsize=5.5, borderaxespad=0.0)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------- D: BIC differences ----------------
ax = mm_axes(fig, 148, Y0, 22, H)
style_axes(ax)
M = N["metaplasia"]
G = N["gse109142"]
rows = [("score, with", M["jsu_gmm_with"], SWAP), ("score, cleaned", M["jsu_gmm_clean"], ILE),
        ("residual, with", M["resid_jsu_gmm_with"], SWAP), ("residual, cleaned", M["resid_jsu_gmm_clean"], ILE),
        ("PROTECT score", G["jsu_gmm"], PAL["sage"]), ("PROTECT residual", G["resid_jsu_gmm"], PAL["sage"])]
y = np.arange(len(rows))[::-1]
ax.barh(y, [r[1] for r in rows], color=[r[2] for r in rows], height=0.6, lw=0)
ax.axvline(0, color=PAL["ink"], lw=0.5)
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], fontsize=5.5)
ax.set_xlabel("BIC, one skewed\nminus two Gaussians")
ax.set_xlim(-75, 15)
panel_letter(fig, ax, "D", dx_mm=-20)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", site / "fig2.png")
print("fig2 written")
