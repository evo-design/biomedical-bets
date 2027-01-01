"""Figure 1: long-gene decline in Tabula Muris Senis single-cell data appears only in contrasts with the 3-month cohort.
Reads results/ and numbers.json only."""
import json
import shutil
import sys

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
CROSS, WITHIN, YOUNG = PAL["magenta"], PAL["blue"], PAL["sage"]
rng = np.random.default_rng(0)


def strip(ax, xs, vals, color, med=True, s=6, med_vals=None):
    """Jittered points with a median bar; med_vals, if given, are the values the bar summarizes."""
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    jit = rng.uniform(-0.18, 0.18, len(v))
    ax.scatter(np.full(len(v), xs) + jit, v, s=s, color=color, lw=0, alpha=0.85, zorder=3)
    mv = v if med_vals is None else np.asarray(med_vals, float)[np.isfinite(np.asarray(med_vals, float))]
    if med and len(mv):
        m = np.median(mv)
        ax.plot([xs - 0.3, xs + 0.3], [m, m], color=PAL["ink"], lw=1.0, zorder=4)


def lab(c):
    a, b = c.split("v")
    return f"{a} v {b}"


fig = new_figure(height_mm=112)

# ---------------- A: schematic of the two collection waves ----------------
ax = mm_axes(fig, 2, 62, 50, 44)
ax.set_xlim(0, 50); ax.set_ylim(0, 44); ax.axis("off")
x24 = 3 + 3 * 9.2 + 3.5
x18 = 3 + 9.2 + 3.5
ax.text(1, 41, "first collection, published 2018", fontsize=6, va="center")
ax.add_patch(mpatches.FancyBboxPatch((x24 - 3.5, 31.5), 7, 5, boxstyle="round,pad=0.3", fc=PAL["magenta_light"], ec="none"))
ax.text(x24, 34, "3 mo", fontsize=6, ha="center", va="center")
ax.text(1, 24, "later collection, published 2020", fontsize=6, va="center")
for i, a in enumerate(["1", "18", "21", "24", "30"]):
    x0 = 3 + i * 9.2
    ax.add_patch(mpatches.FancyBboxPatch((x0, 14.5), 7, 5, boxstyle="round,pad=0.3",
                                         fc=PAL["sage_light"] if a == "1" else PAL["blue_light"], ec="none"))
    ax.text(x0 + 3.5, 17, f"{a} mo", fontsize=6, ha="center", va="center")
ax.annotate("", xy=(x24, 30.8), xytext=(x24, 20.3), arrowprops=dict(arrowstyle="<->", color=CROSS, lw=0.8, mutation_scale=5))
ax.text(x24 + 2.2, 25.6, "across\ncollections", fontsize=6, ha="left", va="center")
ax.annotate("", xy=(x18, 13.6), xytext=(x24, 13.6),
            arrowprops=dict(arrowstyle="<->", color=WITHIN, lw=0.8, mutation_scale=5, connectionstyle="arc3,rad=-0.4"))
ax.text((x18 + x24) / 2, 4.5, "within the later collection", fontsize=6, ha="center", va="center")
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-2)

# ---------------- B: Smart-seq2, 24 v 3 vs 24 v 18 paired by organ ----------------
o = pd.read_csv(RES / "tms_ss2_organs.tsv", sep="\t")
ax = mm_axes(fig, 66, 62, 38, 42)
style_axes(ax)
p = o[o.contrast == "24v3"].set_index("organ").pooled_rho.to_frame("a").join(
    o[o.contrast == "18v3"].set_index("organ").pooled_rho.to_frame("c"), how="outer").join(
    o[o.contrast == "24v18"].set_index("organ").pooled_rho.to_frame("b"), how="outer")
pp = p.dropna(subset=["a", "b"])
for _, r in pp.iterrows():
    ax.plot([1, 2], [r.a, r.b], color=PAL["mid2"], lw=0.4, zorder=1)
for x, col, c in ((0, "c", CROSS), (1, "a", CROSS), (2, "b", WITHIN)):
    v = p[col].dropna().values
    ax.scatter(np.full(len(v), x), v, s=6, color=c, lw=0, alpha=0.85, zorder=3)
    ax.plot([x - 0.3, x + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=1.0, zorder=4)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xticks([0, 1, 2], ["18 v 3", "24 v 3", "24 v 18"])
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("length–age correlation (ρ)")
ax.set_xlabel("age contrast (months)")
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------- C: 10x, all contrasts ----------------
t = pd.read_csv(RES / "tms_10x_organs.tsv", sep="\t")
ax = mm_axes(fig, 117, 62, 52, 42)
style_axes(ax)
order = [("24v3", CROSS), ("21v3", CROSS), ("18v3", CROSS), ("24v18", WITHIN), ("30v18", WITHIN),
         ("18v1", WITHIN), ("21v1", WITHIN), ("24v1", WITHIN), ("30v1", WITHIN), ("3v1", YOUNG)]
for i, (c, col) in enumerate(order):
    strip(ax, i, t[t.contrast == c].pooled_rho, col, s=5)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xticks(range(len(order)), [lab(c) for c, _ in order], rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel("length–age correlation (ρ)")
ax.set_xlabel("age contrast (months)")
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------------- D: Smart-seq2 depth and genes detected by age ----------------
q = N["tms"]["ss2"]["qc"]
ax = mm_axes(fig, 12, 12, 26, 34)
style_axes(ax)
ages = ["3", "18", "24"]
cols = [CROSS, WITHIN, WITHIN]
ax.bar(range(3), [q[a]["median_genes"] for a in ages], color=cols, width=0.65, lw=0)
ax.set_xticks(range(3), [f"{a} mo" for a in ages])
ax.set_ylabel("median genes detected per cell")
ax.set_ylim(0, 3000)
for i, a in enumerate(ages):
    ax.text(i, q[a]["median_genes"] + 60, f"{q[a]['median_counts'] / 1e3:.0f}k", ha="center", va="bottom", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------- E: same-study bulk ----------------
b = pd.read_csv(RES / "bulk_organs.tsv", sep="\t")
ax = mm_axes(fig, 54, 12, 50, 34)
style_axes(ax)
cols_b = [("24v3", "24 v 3"), ("18v3", "18 v 3"), ("24v18", "24 v 18"), ("lin_3to27", "trend 3–27")]
for i, (c, _) in enumerate(cols_b):
    v = b[c].values
    brain = (b.tissue == "Brain").values
    strip(ax, i, v[~brain], PAL["dusty"], s=5, med_vals=v)  # median bar over all organs, brain included
    ax.scatter([i + 0.25], v[brain], s=10, marker="D", color=PAL["violet"], lw=0, zorder=5)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xticks(range(len(cols_b)), [l for _, l in cols_b])
ax.set_xlim(-0.6, len(cols_b) - 0.4)
ax.set_ylabel("length–age correlation (ρ)")
ax.set_xlabel("age contrast (months)")
ax.scatter([], [], s=10, marker="D", color=PAL["violet"], lw=0, label="brain")
ax.legend(loc="lower left", fontsize=6, handletextpad=0.2)
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------------- F: GTEx tissues ----------------
g = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t")
ax = mm_axes(fig, 120, 12, 49, 34)
style_axes(ax)
for i, (m, name) in enumerate([("M1", "age only"), ("M2", "adjusted")]):
    strip(ax, 2 * i, g[~g.brain][m], PAL["dusty"], s=5)
    strip(ax, 2 * i + 0.9, g[g.brain][m], PAL["violet"], s=5)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xticks([0, 0.9, 2, 2.9], ["other", "brain", "other", "brain"])
ax.text(0.45, -0.14, "age only", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.text(2.45, -0.14, "adjusted", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.set_xlim(-0.6, 3.5)
ax.set_ylabel("length–age correlation (ρ)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
dst = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", dst / "fig1.png")
print("wrote fig1")
