"""Figure 1: CP rises in cartilage-class cells of regenerating rabbit ear wounds, not in mouse; spiny-mouse wound
protein agrees. Reads results/ and numbers.json only."""
import json
import shutil

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SITE
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

N = json.load(open(HERE / "numbers.json"))
RAB, MUS, ACO = PAL["magenta"], PAL["blue"], PAL["violet"]
fig = new_figure(height_mm=104)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 4, 58, 50, 40)
ax.set_xlim(0, 50)
ax.set_ylim(0, 40)
ax.axis("off")


def ear(y0, cells_color, label, closes):
    # skin (light) - cartilage (wheat) - skin, cut by a punch wound in the middle
    for x0, x1 in [(2, 19), (31, 48)]:
        ax.add_patch(mpatches.Rectangle((x0, y0), x1 - x0, 7, fc=PAL["faint"], ec=PAL["mid"], lw=0.5))
        ax.add_patch(mpatches.Rectangle((x0, y0 + 2.6), x1 - x0, 1.8, fc=PAL["wheat"], ec="none"))
    if closes:
        ax.add_patch(mpatches.Rectangle((19, y0 + 2.6), 12, 1.8, fc="none", ec=PAL["wheat"], lw=0.8, ls=(0, (2, 1.5))))
    else:
        ax.plot([19.5, 30.5], [y0 + 6.2, y0 + 6.2], color=PAL["mid"], lw=1.4)
    rng = np.random.default_rng(3)
    for xe in (17.2, 32.8):
        for k in range(4):
            ax.add_patch(mpatches.Circle((xe + rng.uniform(-1.4, 1.4), y0 + 3.5 + rng.uniform(-0.5, 0.5)), 0.55,
                                         fc=cells_color, ec="none"))
    ax.text(25, y0 + 9.2, label, ha="center", va="bottom")


ear(25, RAB, "Rabbit: wound regenerates", True)
ear(5, PAL["mid"], "Mouse: wound scars", False)
ax.text(25, 21.5, "ear punch, cartilage cells at the cut edge", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=-2)

# ---------------- B: CP in cartilage-class cells by library ----------------
ax = mm_axes(fig, 68, 60, 40, 36)
style_axes(ax)
cc = N["gse301379"]["cp_cpm_cart"]
for sp, libs, col, dx in [("Rabbit", ["R0a", "R0b", "R5", "R10a", "R10b"], RAB, -0.12),
                          ("Mouse", ["M0", "M5", "M10"], MUS, 0.12)]:
    days = np.array([int(l[1:].rstrip("ab")) for l in libs])
    vals = np.array([cc[l] for l in libs])
    xs = np.searchsorted([0, 5, 10], days) + dx
    ax.scatter(xs, vals, s=14, color=col, zorder=3, label=sp, edgecolor="white", lw=0.3)
    means = [np.exp(np.mean(np.log(vals[days == d]))) for d in (0, 5, 10)]
    ax.plot(np.arange(3) + dx, means, color=col, lw=0.8, zorder=2)
ax.set_yscale("log")
ax.set_ylim(5, 4000)
ax.set_xticks(range(3), ["0", "5", "10"])
ax.set_xlim(-0.5, 2.5)
ax.set_xlabel("Day after injury")
ax.set_ylabel(f"{gene('CP')} in cartilage-class cells (CPM)")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.04))
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------- C: genome-wide rabbit-minus-mouse change ----------------
ax = mm_axes(fig, 124, 60, 42, 36)
style_axes(ax)
R = pd.read_csv(RES / "gene_ranks.tsv", sep="\t")
R = R[R.eps == 5]
ax.scatter(R.contrast_d5, R.contrast_d10, s=2, color=PAL["mid"], lw=0, rasterized=True, zorder=1)
cp = R[R.gene == "CP"].iloc[0]
ax.scatter([cp.contrast_d5], [cp.contrast_d10], s=16, color=RAB, zorder=3, edgecolor="white", lw=0.3)
ax.annotate(gene("CP"), (cp.contrast_d5, cp.contrast_d10), xytext=(-12, 3), textcoords="offset points",
            ha="right", va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlabel("Rabbit minus mouse, day 5 (log2)")
ax.set_ylabel("Rabbit minus mouse, day 10 (log2)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D: CP-high cells carry cartilage markers ----------------
ax = mm_axes(fig, 12, 10, 40, 36)
style_axes(ax)
hi = N["gse301379"]["cphigh"]
groups = [("Day 5", hi["R5"]["cphigh_cart_pct"], hi["R5"]["other_cart_pct_depthmatched"]),
          ("Day 5,\nstrict", 100.0 * hi["R5"]["cphigh_cart_strict"] / hi["R5"]["cphigh_strict"],
           None),
          ("Day 10,\nreplicate 2", hi["R10b"]["cphigh_cart_pct"], hi["R10b"]["other_cart_pct_depthmatched"])]
lib = pd.read_csv(RES / "gse301379_libraries.tsv", sep="\t").set_index("library")
strict_other = 100 * lib.loc["R5", "other_cart_frac_depthmatched_strict"]
groups[1] = (groups[1][0], groups[1][1], strict_other)
x = np.arange(len(groups))
ax.bar(x - 0.19, [g[1] for g in groups], 0.36, color=RAB, label=f"High-{gene('CP')} cells")
ax.bar(x + 0.19, [g[2] for g in groups], 0.36, color=PAL["mid2"], label="Other cells, depth-matched")
ax.set_xticks(x, [g[0] for g in groups])
ax.set_ylim(0, 115)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel("Cartilage-class cells (%)")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.12), ncol=1)
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------- E: protein, plasma-normalized, by week ----------------
ax = mm_axes(fig, 68, 10, 40, 36)
style_axes(ax)
S = pd.read_csv(RES / "protein_cp_samples.tsv", sep="\t")
order = ["Uninj", "W1", "W2", "W3", "W4"]
for sp, col, dx, lab in [("Aco", ACO, -0.12, "Spiny mouse"), ("Mus", MUS, 0.12, "Laboratory mouse")]:
    s = S[S.species == sp]
    xs = s.time.map({t: i for i, t in enumerate(order)}) + dx
    ax.scatter(xs, s.rel_uninj_plasma9, s=5, color=col, alpha=0.55, lw=0, zorder=2)
    m = s.groupby("time").rel_uninj_plasma9.mean().reindex(order)
    ax.plot(np.arange(5) + dx, m.values, color=col, lw=0.9, zorder=3, label=lab, marker="o", ms=2.5)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks(range(5), ["0", "1", "2", "3", "4"])
ax.set_xlabel("Week after injury")
ax.set_ylabel("CP protein change, plasma-normalized (log2)")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.1))
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------------- F: CP against plasma proteins (week 2 interaction) ----------------
ax = mm_axes(fig, 132, 10, 34, 36)
style_axes(ax)
pc = N["protein"]["plasma_controls_w2_median_all"]
names = [k for k in sorted(pc, key=lambda k: pc[k]) if k != "ALB"]
vals = [pc[k] for k in names]
cols = [RAB if k == "CP" else PAL["mid"] for k in names]
ax.barh(range(len(names)), vals, color=cols, height=0.7)
ax.set_yticks(range(len(names)), names)
ax.axvline(0, color=PAL["ink"], lw=0.5)
ax.set_xlabel("Spiny minus laboratory mouse,\nweek 2 change (log2)")
ax.set_xlim(-2.5, 3)
panel_letter(fig, ax, "F", dx_mm=-12)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
