#!/usr/bin/env python3
"""Figure 2: the SLC13A1 loss is more than a proportional shift toward colon in non-inflamed pouches, and is not
explained by array batch or by a signal near background.
Reads results/ileum_enriched.tsv, results/gse65270_pairs.tsv and numbers.json only."""
import shutil

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from common import *
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene

N = json.load(open(HERE / "numbers.json"))
E = pd.read_csv(RES / "ileum_enriched.tsv", sep="\t").set_index("gene")
P = pd.read_csv(RES / "gse65270_pairs.tsv", sep="\t")
C13, C10, CF6 = PAL["magenta"], PAL["blue"], PAL["ink2"]
B = N["bulk"]

fig = new_figure(height_mm=58)

# ---------------------------------------------------------------- A: ileum-enriched genes, non-inflamed pouches
ax = mm_axes(fig, 12, 11, 36, 42)
style_axes(ax)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
oth = E.drop(index=["SLC13A1", "SLC10A2", "FABP6", "CUBN"])
ax.scatter(oth.ileum_minus_colon, oth.d_noninflamed, s=3, color=PAL["mid2"], lw=0, zorder=1)
lab = {"SLC13A1": (C13, (-0.3, -0.05), "right"), "SLC10A2": (C10, (0.25, -0.22), "left"),
       "FABP6": (CF6, (0.0, 0.2), "center"), "CUBN": (PAL["ink2"], (-0.3, 0.0), "right")}
for g, (c, (dx, dy), ha) in lab.items():
    r = E.loc[g]
    ax.scatter(r.ileum_minus_colon, r.d_noninflamed, s=14, color=c if g != "CUBN" else "white",
               edgecolor=c if g == "CUBN" else "white", linewidth=0.6, zorder=3)
    ax.text(r.ileum_minus_colon + dx, r.d_noninflamed + dy, f"{gene(g)} ({int(r.rank_noninflamed)})", fontsize=6,
            ha=ha, va="center")
ax.set_xlim(0.8, 8.2)
ax.set_ylim(-1.75, 1.15)
ax.set_xlabel("Healthy ileum minus colon (log2)")
ax.set_ylabel("Mean change in pouch (log2)")
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- B: fraction of the ileum-colon range lost
ax = mm_axes(fig, 59, 11, 31, 42)
style_axes(ax)
subs = [("all", "All"), ("noninflamed", "Non-\ninflamed"), ("inflamed", "Inflamed")]
w = 0.26
for i, (k, labk) in enumerate(subs):
    for j, (q, c) in enumerate([("SLC13A1", C13), ("SLC10A2", C10), ("FABP6", CF6)]):
        v = N["derived"]["p1_pct"][k][q]
        ax.bar(i + (j - 1) * (w + 0.03), v, width=w, color=c, edgecolor="none", zorder=2)
ax.set_xticks(range(len(subs)))
ax.set_xticklabels([f"{l}\n({B['p1'][k]['n']})" for k, l in subs], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.set_ylim(0, 40)
ax.set_ylabel("Share of ileum–colon range lost (%)")
hand = [Line2D([], [], ls="", marker="s", ms=3.6, color=c) for c in (C13, C10, CF6)]
ax.legend(hand, [gene("SLC13A1"), gene("SLC10A2"), gene("FABP6")], loc="upper left", fontsize=6,
          handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: site effect with individual and batch fixed effects
ax = mm_axes(fig, 102, 11, 27, 42)
style_axes(ax)
fe = B["gse65270_fixed_effects"]
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
for i, (k, labk) in enumerate(subs):
    for j, (mod, mk, fc) in enumerate([("indiv", "o", "white"), ("indiv_batch", "o", C13)]):
        r = fe[f"{k}_rel_{mod}"]
        x = i + (j - 0.5) * 0.3
        ax.plot([x, x], r["ci95"], color=C13, lw=0.8, zorder=2)
        ax.scatter(x, r["coef"], s=13, marker=mk, facecolor=fc, edgecolor=C13, linewidth=0.7, zorder=3)
ax.set_xticks(range(len(subs)))
ax.set_xticklabels([l for _, l in subs], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.55, len(subs) - 0.45)
ax.set_ylim(-1.9, 0.3)
ax.set_yticks([-1.5, -1.0, -0.5, 0.0])
ax.set_ylabel(f"Site effect on {gene('SLC13A1')} − {gene('SLC10A2')}")
hand = [Line2D([], [], ls="", marker="o", ms=3.4, mfc=fc, mec=C13, mew=0.7) for fc in ("white", C13)]
ax.legend(hand, ["person", "person + batch"], loc="lower left", fontsize=6, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: levels against array background
ax = mm_axes(fig, 141, 11, 29, 42)
style_axes(ax)
bg = B["background"]["unannotated_median_ileum"]
ax.axhline(bg, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
rng = np.random.default_rng(11)
cols = [("ileum_SLC13A1", 0, C13), ("pouch_SLC13A1", 1, C13), ("ileum_SLC10A2", 2.4, C10), ("pouch_SLC10A2", 3.4, C10)]
for col, x, c in cols:
    v = P[col].values
    ax.scatter(x + rng.uniform(-0.25, 0.25, len(v)), v, s=3, color=c, lw=0, alpha=0.8, zorder=2)
    ax.plot([x - 0.35, x + 0.35], [np.median(v)] * 2, color=INK, lw=0.8, zorder=3)
ax.set_xticks([0, 1, 2.4, 3.4])
ax.set_xticklabels(["pre-\npouch", "pouch", "pre-\npouch", "pouch"], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.text(0.5, 14.3, gene("SLC13A1"), fontsize=6, ha="center")
ax.text(2.9, 14.3, gene("SLC10A2"), fontsize=6, ha="center")
ax.set_xlim(-0.6, 4.0)
ax.set_ylim(3.6, 15.0)
ax.set_ylabel("Array signal (log2)")
panel_letter(fig, ax, "D", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig2.png")
print("wrote", out)
