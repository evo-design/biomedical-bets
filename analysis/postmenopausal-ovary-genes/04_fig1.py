"""Figure 1: genes that rise with ovarian age before 50 keep rising after it, when follicle markers are flat.
Reads results/ and numbers.json only."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import BRACKETS, HERE, MODEL_LABEL, MODELS, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
br = pd.read_csv(RES / "bracket_means.tsv", sep="\t").set_index("bracket")
tt = pd.read_csv(RES / "gene_age_t.tsv.gz", sep="\t", index_col=0)
NAMED = N["named_genes"]                      # chosen in 02_models.py from donors 20-49 only
GCOL = dict(zip(NAMED, [PAL["magenta"], PAL["violet"], PAL["blue"], PAL["sage"], PAL["peach"], PAL["red"]]))
MCOL = {"cov": PAL["blue"], "nocov": PAL["mid"], "comp": PAL["violet_mid"]}
x = np.arange(len(BRACKETS))
xt = [b.replace("-", "–") for b in BRACKETS]

fig = new_figure(height_mm=104)

# ---------------- A: follicle marker scores by decade ----------------
ax = mm_axes(fig, 12, 60, 42, 38)
style_axes(ax)
ax.axvspan(2.5, 5.4, color=PAL["faint"], lw=0, zorder=0)
# follicle colors are kept distinct from the gene colors of panel B
for k, c, lab in (("oocyte", PAL["red"], "oocyte"), ("granulosa", PAL["ink2"], "granulosa"), ("theca", PAL["dusty_dark"], "theca")):
    m, s = br[f"{k}_mean"].values, br[f"{k}_se"].values
    ax.errorbar(x, m, yerr=s, color=c, lw=0.9, marker="o", ms=2.5, capsize=0, elinewidth=0.6, label=lab)
ax.set_xticks(x, xt, rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.4, 5.4)
ax.set_ylabel("follicle marker score (mean z)")
ax.set_xlabel("age (years)")
ax.legend(loc="upper center", bbox_to_anchor=(0.42, 1.0), fontsize=6)
ax.text(3.95, ax.get_ylim()[1] - 0.03 * np.ptp(ax.get_ylim()), "50 and over", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------- B: the named genes by decade ----------------
ax = mm_axes(fig, 68, 60, 38, 38)
style_axes(ax)
ax.axvspan(2.5, 5.4, color=PAL["faint"], lw=0, zorder=0)
ends = {}
for g in NAMED:
    m, s = br[f"{g}_mean"].values, br[f"{g}_se"].values
    ax.errorbar(x, m - m[0], yerr=s, color=GCOL[g], lw=0.9, marker="o", ms=2.5, capsize=0, elinewidth=0.6)
    ends[g] = m[-1] - m[0]
# line labels at the right edge, at each line's last value, spread apart where they would overlap
gap = 0.07 * np.ptp(ax.get_ylim())
order = sorted(ends, key=ends.get)
ylab = {}
for g in order:
    ylab[g] = max(ends[g], ylab[order[order.index(g) - 1]] + gap) if order.index(g) else ends[g]
shift = (np.mean([ends[g] for g in order]) - np.mean([ylab[g] for g in order]))
for g in order:
    yy = ylab[g] + shift
    ax.plot([5.55, 5.8], [yy, yy], color=GCOL[g], lw=1.2, clip_on=False, solid_capstyle="butt")
    ax.text(5.9, yy, gene(g), fontsize=6, va="center", ha="left")
ax.set_xticks(x, xt, rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.4, 5.4)
ax.set_ylabel("change in log$_2$(TPM + 1)")
ax.set_xlabel("age (years)")
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------- C: age t before vs after 50 (technical-covariate model) ----------------
ax = mm_axes(fig, 138, 60, 32, 38)
style_axes(ax)
u = tt[tt.universe]
ax.scatter(u.cov_pre, u.cov_post, s=1.2, color=PAL["mid2"], lw=0, rasterized=True)
top = u.sort_values("cov_pre", ascending=False, kind="mergesort").head(15)
pos = top.cov_post > 0
ax.scatter(top.cov_pre[pos], top.cov_post[pos], s=7, color=PAL["blue"], lw=0, zorder=3)
ax.scatter(top.cov_pre[~pos], top.cov_post[~pos], s=7, facecolor="white", edgecolor=PAL["blue"], lw=0.6, zorder=3)
for g in NAMED:
    r = u[u.symbol == g].iloc[0]
    ax.scatter([r.cov_pre], [r.cov_post], s=16, facecolor="none", edgecolor=PAL["ink"], lw=0.5, zorder=4)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.axvline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xlabel("age t, donors 20–49")
ax.set_ylabel("age t, donors 50–79")
lim = max(np.abs(u.cov_pre).max(), np.abs(u.cov_post).max()) + 0.3
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D: share of top-k pre-menopausal risers that rise after 50 ----------------
ax = mm_axes(fig, 12, 12, 62, 32)
style_axes(ax)
w = 0.26
for i, m in enumerate(MODELS):
    s = N["selection"][m]
    vals = [s["top15_pct"], s["top50_pct"], s["top200_pct"]]
    xs = np.arange(3) + (i - 1) * w
    ax.bar(xs, vals, width=w * 0.92, color=MCOL[m], lw=0, label=MODEL_LABEL[m])
    for xx in xs:
        ax.plot([xx - w * 0.46, xx + w * 0.46], [s["background_pct"]] * 2, color=PAL["ink"], lw=0.8)
ax.set_xticks(np.arange(3), ["top 15", "top 50", "top 200"])
ax.set_ylim(0, 100)
ax.set_ylabel("rising after 50 (%)")
ax.set_xlabel("steepest risers in donors 20–49")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------- E: named genes, age t in each half and model ----------------
ax = mm_axes(fig, 128, 12, 40, 32)
cols = [(m, h) for m in MODELS for h in ("pre", "post")]
MJ = json.load(open(RES / "models.json"))     # unrounded t statistics, so the labels round correctly
mat = np.array([[MJ["named"][g][f"{m}_{h}"] for (m, h) in cols] for g in NAMED])
im = ax.imshow(mat, cmap="Blues", vmin=0, vmax=6.5, aspect="auto")
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        ax.text(j, i, f"{mat[i, j]:.1f}", ha="center", va="center", fontsize=5.5)
ax.set_yticks(range(len(NAMED)), [gene(g) for g in NAMED])
ax.set_xticks(range(len(cols)), ["20–49", "50–79"] * 3, rotation=45, ha="right", rotation_mode="anchor")
for j, m in enumerate(MODELS):
    ax.text(2 * j + 0.5, -0.65, {"cov": "technical\ncovariates", "nocov": "no\ncovariates", "comp": "plus\ncompartments"}[m],
            ha="center", va="bottom", fontsize=6)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
panel_letter(fig, ax, "E", dx_mm=-12, dy_mm=5)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
dst = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", dst / "fig1.png")
print("wrote fig1")
