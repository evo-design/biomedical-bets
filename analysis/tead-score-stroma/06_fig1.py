"""Figure 1: in 18 breast tumours with matched bulk and single-cell RNA, the bulk four-gene score follows nonmalignant
cells. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "tead-score-stroma"
N = json.load(open(HERE / "numbers.json"))
tum = pd.read_csv(RES / "wu_tumour_scores.tsv", sep="\t", index_col=0)
cor = pd.read_csv(RES / "wu_correlations.tsv", sep="\t").set_index("score")
sh = pd.read_csv(RES / "wu_split_half.tsv", sep="\t").set_index("compartment")

C_MAL = PAL["blue"]
C_REST = PAL["magenta"]

fig = new_figure(100)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 2, 54, 56, 40)
ax.set_xlim(0, 56)
ax.set_ylim(0, 40)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=0.5)
rng = np.random.default_rng(3)
# tumour piece
ax.add_patch(FancyBboxPatch((1, 9), 15, 13, boxstyle="round,pad=0.5,rounding_size=3", fc=PAL["faint"],
                            ec=PAL["mid"], lw=0.5))
for _ in range(22):
    x, y = rng.uniform(2.5, 14.5), rng.uniform(10.5, 20.5)
    ax.add_patch(Circle((x, y), 0.9, fc=C_MAL if rng.uniform() < 0.55 else C_REST, ec="none"))
ax.text(8.5, 7.3, "Tumor", ha="center", va="top", fontsize=6)
# arrows
ax.annotate("", xy=(24, 27.5), xytext=(17, 20), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK, mutation_scale=6))
ax.annotate("", xy=(24, 9.5), xytext=(17, 12), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK, mutation_scale=6))
# bulk
ax.add_patch(FancyBboxPatch((25, 25), 7, 6.5, boxstyle="round,pad=0.3,rounding_size=1.2", fc=PAL["light"], ec="none"))
ax.text(34.5, 28.2, "Bulk RNA,\none score", ha="left", va="center", fontsize=6)
# single cells split
for i, (col, lab, y0) in enumerate([(C_MAL, "Cancer cells,", 12.5), (C_REST, "All other cells,", 4.5)]):
    for j in range(5):
        ax.add_patch(Circle((26 + 1.9 * j, y0 + 1.5), 0.8, fc=col, ec="none"))
    ax.text(36.5, y0 + 1.5, lab + "\npooled score", ha="left", va="center", fontsize=6)
ax.text(25, 19.5, "Single cells", ha="left", va="center", fontsize=6)
ax.text(1, 40, "Score: mean log$_2$(1 + CPM) of " + gene("CCN1") + ", " + gene("CCN2") + ",\n"
        + gene("ANKRD1") + ", and " + gene("AMOTL2"), ha="left", va="top", fontsize=6)

# ------------------------------------------------------------------ B, C: scatter plots
for k, (col, xcol, xl, key) in enumerate([
        (C_MAL, "malignant_four", "Cancer-cell score", "rho_bulk_malignant"),
        (C_REST, "nonmalignant_four", "Other-cell score", "rho_bulk_nonmalignant")]):
    ax = mm_axes(fig, 76 + k * 50, 60, 36, 33)
    style_axes(ax)
    ax.scatter(tum[xcol], tum.bulk_four, s=14, color=col, edgecolor="white", lw=0.4, zorder=3)
    ax.set_xlabel(xl)
    ax.set_ylabel("Bulk score" if k == 0 else "")
    r = N["matched"]["four"][key]
    ax.text(0.04 if k else 0.96, 0.96, f"ρ = {r:.2f}".replace("-", "−"), transform=ax.transAxes,
            ha="left" if k else "right", va="top", fontsize=6)
    panel_letter(fig, ax, "BC"[k], dx_mm=-11.0)

# ------------------------------------------------------------------ D: difference in correlations
rows = [("four", "All four genes", C_REST), ("without_CCN1", "Without " + gene("CCN1"), PAL["violet"]),
        ("without_CCN2", "Without " + gene("CCN2"), PAL["violet"]),
        ("without_ANKRD1", "Without " + gene("ANKRD1"), PAL["violet"]),
        ("without_AMOTL2", "Without " + gene("AMOTL2"), PAL["violet"]),
        ("ANKRD1_AMOTL2", gene("ANKRD1") + " and " + gene("AMOTL2") + " only", PAL["violet"]),
        ("ITGA3", gene("ITGA3"), C_MAL), ("ERBB2", gene("ERBB2"), C_MAL), ("ESR1", gene("ESR1"), C_MAL),
        ("COL1A1", gene("COL1A1"), PAL["mauve"]), ("DCN", gene("DCN"), PAL["mauve"])]
ax = mm_axes(fig, 34, 9, 62, 36)
style_axes(ax)
ys = np.array([0, 1.2, 2.2, 3.2, 4.2, 5.2, 6.4, 7.4, 8.4, 9.6, 10.6])
for y, (key, lab, col) in zip(ys, rows):
    r = cor.loc[key]
    ax.plot([r.boot_lo, r.boot_hi], [y, y], color=col, lw=1.0, zorder=2, solid_capstyle="butt")
    ax.scatter([r["diff"]], [y], s=13, color=col, zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_yticks(ys)
ax.set_yticklabels([lab for _, lab, _ in rows])
ax.set_ylim(ys[-1] + 0.6, -0.6)
ax.set_xlim(-1.25, 1.6)
ax.set_xticks([-1, -0.5, 0, 0.5, 1, 1.5])
ax.set_xticklabels(["−1", "−0.5", "0", "0.5", "1", "1.5"])
ax.set_xlabel("ρ(bulk, other cells) − ρ(bulk, cancer cells)")
ax.tick_params(axis="y", length=0)
for y0, y1, lab in [(-0.3, 5.5, "Score"), (6.1, 8.7, "Cancer-cell\ngenes"), (9.3, 10.9, "Fibroblast\ngenes")]:
    ax.plot([1.66, 1.66], [y0, y1], color=PAL["mid"], lw=0.5, clip_on=False)
    ax.text(1.73, (y0 + y1) / 2, lab, ha="left", va="center", fontsize=6, clip_on=False)
panel_letter(fig, ax, "D", dx_mm=-33.0)

# ------------------------------------------------------------------ E: reliability against agreement with bulk
ax = mm_axes(fig, 132, 9, 30, 36)
style_axes(ax)
for i, (comp, col, key) in enumerate([("malignant", C_MAL, "rho_bulk_malignant"),
                                      ("nonmalignant", C_REST, "rho_bulk_nonmalignant")]):
    x0 = i * 1.0
    s = sh.loc[comp]
    ax.plot([x0 - 0.17, x0 - 0.17], [s.q025, s.q975], color=col, lw=1.0, solid_capstyle="butt")
    ax.scatter([x0 - 0.17], [s.median_rho], s=13, color="white", edgecolor=col, lw=0.9, zorder=3)
    ax.scatter([x0 + 0.17], [cor.loc["four", key]], s=13, color=col, zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Cancer\ncells", "Other\ncells"])
ax.set_xlim(-0.55, 1.55)
ax.set_ylim(-0.4, 1.05)
ax.set_ylabel("Spearman ρ across tumors")
ax.scatter([], [], s=13, color="white", edgecolor=INK, lw=0.9, label="Half against half")
ax.scatter([], [], s=13, color=INK, label="Against bulk")
ax.legend(loc="lower right", bbox_to_anchor=(1.02, -0.02), fontsize=6, handletextpad=0.2)
panel_letter(fig, ax, "E", dx_mm=-11.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
