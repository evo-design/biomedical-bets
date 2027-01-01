"""Figure 1: every 25-26 pcw column of the v10 matrices is a copy of another donor's column (reads results/ only)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, LATE, RES, SLUG, age_days

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
hist = pd.read_csv(RES / "cross_hist.tsv", sep="\t")
summ = pd.read_csv(RES / "release_summary.tsv", sep="\t").set_index("release")
pr = pd.read_csv(RES / "pair_r.tsv", sep="\t")
xr = pd.read_csv(RES / "xrelease.tsv", sep="\t")
mk = pd.read_csv(RES / "markers.tsv", sep="\t")
CP, GR, GN = PAL["magenta"], PAL["mid"], PAL["blue"]
T = lambda a: np.log10(age_days(a))          # age axis: log10(days after conception)
TICKS = [(T("10 pcw"), "10 pcw"), (np.log10(266), "birth"), (T("3 yrs"), "3 yrs"), (T("30 yrs"), "30 yrs")]
TICKS_A = [(T("12 pcw"), "12 pcw"), (np.log10(266), "birth"), (T("3 yrs"), "3 yrs")]

fig = new_figure(height_mm=104)

# ---------------- A: schematic of the copies ----------------
ax = mm_axes(fig, 4, 56, 60, 44)
ax.set_xlim(1.78, 3.42)
ax.set_ylim(-1.2, 5.2)
ax.axis("off")
ax.plot([1.8, 3.4], [0, 0], color=PAL["ink2"], lw=0.6)
for x, lab in TICKS_A:
    ax.plot([x, x], [-0.12, 0.12], color=PAL["ink2"], lw=0.6)
    ax.text(x, -0.35, lab, ha="center", va="top", fontsize=6)
src = {"H376.VIII.54": T("3 yrs"), "H376.IIB.52": T("12 pcw")}
pairs = [("25 pcw", "A1C", "H376.VIII.54", "3 yrs ITC"), ("26 pcw", "V1C", "H376.VIII.54", "3 yrs V1C"),
         ("26 pcw", "DFC", "H376.VIII.54", "3 yrs AMY"), ("26 pcw", "STC", "H376.IIB.52", "12 pcw HIP")]
for k, (age, reg, sd, sreg) in enumerate(pairs):
    y = 1.0 + k * 1.0
    x0, x1 = T(age), src[sd]
    ax.scatter([x0], [y], s=14, color=CP, lw=0, zorder=3)
    ax.scatter([x1], [y], s=14, color=GR, lw=0, zorder=3)
    ax.annotate("", xy=(x1 + (-0.03 if x1 > x0 else 0.03), y), xytext=(x0 + (0.03 if x1 > x0 else -0.03), y),
                arrowprops=dict(arrowstyle="<|-", color=PAL["ink2"], lw=0.6, mutation_scale=5, shrinkA=0, shrinkB=0))
    ax.text(x0, y + 0.3, f"{age} {reg}", ha="center", va="bottom", fontsize=5.5)
    ax.text(x1, y + 0.3, sreg, ha="center", va="bottom", fontsize=5.5)
ax.text(T("25 pcw"), 5.0, "labeled\n25–26 pcw sample", ha="center", va="center", fontsize=6)
ax.text(T("3 yrs"), 5.0, "sample whose\ndata it carries", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-3, dy_mm=-1)

# ---------------- B: cross-donor correlations, v10 genes ----------------
ax = mm_axes(fig, 80, 62, 38, 34)
style_axes(ax)
h = hist[hist.release == "v10_genes"]
lo = h.lo.values
ax.bar(lo, h.n_other.values, width=0.0025, align="edge", color=GR, lw=0)
hf = h[h.n_flagged > 0]                       # the flagged pairs, drawn at their true count in their bins
ax.bar(hf.lo.values, hf.n_flagged.values, width=0.0025, align="edge", color=CP, lw=0)
ax.axvline(summ.loc["v10_genes", "same_donor_max"], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yscale("log")
ax.set_xlim(0.80, 1.005)
ax.set_ylim(0.7, 2e4)
ax.set_xticks([0.8, 0.9, 1.0])
ax.set_xlabel("Pearson r between columns")
ax.set_ylabel("Cross-donor pairs")
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------- C: the same label pairs in five releases ----------------
ax = mm_axes(fig, 140, 62, 30, 34)
style_axes(ax)
rels = ["v10_genes", "v10_exons", "v3c_genes", "v3c_exons", "array_genes"]
names = ["v10 genes", "v10 exons", "v3c genes", "v3c exons", "exon array"]
for i, rel in enumerate(rels):
    y = len(rels) - 1 - i
    m = summ.loc[rel, "other_cross_max"]
    ax.plot([0.55, m], [y, y], color=PAL["light"], lw=3.2, solid_capstyle="butt", zorder=1)
    rr = pr[pr.release == rel].r.values
    ax.scatter(rr, y + np.array([-0.18, -0.06, 0.06, 0.18]), s=7, color=CP, lw=0, zorder=3)
ax.set_yticks(range(len(rels)))
ax.set_yticklabels(names[::-1])
ax.set_xlim(0.55, 1.01)
ax.set_xticks([0.6, 0.8, 1.0])
ax.set_ylim(-0.6, len(rels) - 0.4)
ax.set_xlabel("Pearson r")
panel_letter(fig, ax, "C", dx_mm=-17)

# ---------------- D: own-label agreement between releases ----------------
ax = mm_axes(fig, 14, 12, 38, 34)
style_axes(ax)
o = xr[~xr.flagged].r_own_v3c
bins = np.arange(0.6, 1.0001, 0.01)
ax.hist(o, bins=bins, color=GR, lw=0)
fl = xr[xr.flagged].r_own_v3c
ax.hist(fl, bins=bins, color=CP, lw=0)        # true counts (one column per bin); triangles mark them
ax.scatter(fl, np.full(len(fl), 7.0), marker="v", s=7, color=CP, lw=0, zorder=3)
ax.set_xlim(0.6, 1.0)
ax.set_xticks([0.6, 0.8, 1.0])
ax.set_xlabel("r, v10 column vs v3c column\nof the same sample")
ax.set_ylabel("Columns")
panel_letter(fig, ax, "D", dx_mm=-10)


# ---------------- E, F: marker genes by age ----------------
def marker(ax, g, ylab):
    v10 = mk[(mk.release == "v10_genes") & (mk.gene == g)]
    v3 = mk[(mk.release == "v3c_genes") & (mk.gene == g) & mk.late]
    x = v10.age.map(T)
    ax.scatter(x[~v10.late], v10.log2[~v10.late], s=2.5, color=GR, lw=0, alpha=0.7, rasterized=True)
    ax.scatter(v3.age.map(T), v3.log2, s=11, facecolor="none", edgecolor=GN, lw=0.7, zorder=3)
    ax.scatter(x[v10.late], v10.log2[v10.late], s=11, color=CP, lw=0, zorder=4)
    ax.axvline(np.log10(266), color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
    ax.set_xticks([t for t, _ in TICKS])
    ax.set_xticklabels([l for _, l in TICKS], rotation=0)
    ax.set_xlim(T("8 pcw") - 0.05, T("40 yrs") + 0.05)
    ax.set_ylabel(ylab)
    ax.set_xlabel("Age")


ax = mm_axes(fig, 72, 12, 44, 34)
style_axes(ax)
marker(ax, "DCX", f"{gene('DCX')}, log2(RPKM + 1)")
panel_letter(fig, ax, "E", dx_mm=-10)
ax = mm_axes(fig, 127, 12, 44, 34)
style_axes(ax)
marker(ax, "MBP", f"{gene('MBP')}, log2(RPKM + 1)")
# legend
ax.scatter([], [], s=11, color=CP, lw=0, label="25–26 pcw, v10")
ax.scatter([], [], s=11, facecolor="none", edgecolor=GN, lw=0.7, label="same donors, v3c")
ax.scatter([], [], s=4, color=GR, lw=0, label="other v10 columns")
ax.legend(loc="upper left", frameon=False, fontsize=5.5, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)
panel_letter(fig, ax, "F", dx_mm=-10)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
dst = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", dst / "fig1.png")
print("fig1 written")
