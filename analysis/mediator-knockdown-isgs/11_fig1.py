"""Figure 1: the ISG score of every knockdown in the X-Atlas/Orion HCT116 screen."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

R = A / "results"
d = pd.read_csv(R / "hct116_scores.tsv.gz", sep="\t").set_index("target")
lfc = pd.read_csv(R / "hct116_isg_lfc.tsv.gz", sep="\t")
MED, TX, CTRL = PAL["blue"], PAL["magenta"], PAL["violet"]
medn = d[d.index.str.match(r"^MED\d+L?$")]
fig = new_figure(height_mm=78)

# ---------------------------------------------------------------- A: ranked ISG scores
ax = mm_axes(fig, 13, 13, 44, 58)
style_axes(ax)
s = d.sort_values("isg_rz", ascending=False)
ax.plot(np.arange(1, len(s) + 1), s.isg_rz.values, color=PAL["mid"], lw=1.0, zorder=1)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ctl = d[d.is_pos]
ax.scatter(ctl["rank"], ctl.isg_rz, s=14, facecolor="none", edgecolor=CTRL, lw=0.8, zorder=3)
ax.scatter(medn["rank"], medn.isg_rz, s=12, color=MED, lw=0, zorder=4)
lab = {"MED29": (9, 11.0), "MED9": (30, 9.6), "MED20": (75, 7.6), "MED24": (110, 6.4), "MED25": (2200, 2.6)}
for t, (x, y) in lab.items():
    ax.annotate(gene(t), xy=(medn.loc[t, "rank"], medn.loc[t, "isg_rz"]), xytext=(x, y), fontsize=6, va="center",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=0, shrinkB=2))
ax.annotate(gene("LSM11"), xy=(ctl.loc["LSM11", "rank"], ctl.loc["LSM11", "isg_rz"]), xytext=(700, 4.6), fontsize=6,
            va="center", arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=0, shrinkB=2))
ax.set_xscale("log")
ax.set_xlim(0.8, len(s) * 1.3)
ax.set_ylim(-8, 15)
ax.set_xlabel("Rank of 8,987 knockdowns")
ax.set_ylabel("ISG score (robust z)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MED, ms=3.5, label="MED subunits"),
                   Line2D([], [], marker="o", ls="", mfc="none", mec=CTRL, ms=3.8, label="positive controls")],
          loc="lower left", fontsize=6, handletextpad=0.2, borderaxespad=0.2, frameon=False)
panel_letter(fig, ax, "A", dx_mm=-11, dy_mm=2)

# ---------------------------------------------------------------- B: ISG score against knockdown strength
ax = mm_axes(fig, 70, 13, 48, 58)
style_axes(ax)
x = d.n_de + 1
oth = ~(d.is_med | d.is_txn)
ax.scatter(x[oth], d.isg_rz[oth], s=2.5, color=PAL["mid"], lw=0, zorder=1, rasterized=True)
tx = d.is_txn & ~d.is_med
ax.scatter(x[tx], d.isg_rz[tx], s=9, color=TX, lw=0, zorder=3)
ax.scatter(x[d.is_med], d.isg_rz[d.is_med], s=11, color=MED, lw=0, zorder=4)
ax.axvline(401, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=2)
ax.text(370, 14.6, "400 DE genes", fontsize=6, ha="right", va="center")
for t, (xx, yy) in {"MED29": (2600, 12.4), "MED9": (180, 10.2), "POLR2H": (2600, 9.6), "INTS5": (6300, 7.0),
                    "TAF12": (6000, 3.9)}.items():
    ax.annotate(gene(t), xy=(d.loc[t, "n_de"] + 1, d.loc[t, "isg_rz"]), xytext=(xx, yy), fontsize=6, ha="center",
                va="center", arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=0, shrinkB=2))
ax.set_xscale("log")
ax.set_xlim(0.8, 12000)
ax.set_ylim(-8, 15)
ax.set_xlabel("Differentially expressed genes + 1")
ax.set_ylabel("ISG score (robust z)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MED, ms=3.5, label="Mediator"),
                   Line2D([], [], marker="o", ls="", color=TX, ms=3.3, label="other transcription\nmachinery")],
          loc="lower left", fontsize=6, handletextpad=0.2, borderaxespad=0.2, frameon=False)
panel_letter(fig, ax, "B", dx_mm=-11, dy_mm=2)

# ---------------------------------------------------------------- C: per-ISG log2 fold changes
cols = ["MED29", "MED9", "MED20", "MED24", "POLR2H", "INTS5"]
M = lfc.pivot_table(index="feature", columns="target", values="lfc").reindex(columns=cols)
M = M.loc[M[cols[:4]].mean(axis=1).sort_values(ascending=False).index]
cmap = LinearSegmentedColormap.from_list("div", [PAL["blue_dark"], PAL["blue"], "#ffffff", PAL["magenta"], "#7a2f5c"])
cmap.set_bad(PAL["light"])
ax = mm_axes(fig, 136, 13, 24, 58)
im = ax.imshow(np.ma.masked_invalid(M.values), aspect="auto", cmap=cmap, vmin=-3, vmax=3, interpolation="nearest")
ax.set_xticks(range(len(cols)))
ax.set_xticklabels([gene(c) for c in cols], rotation=90, fontsize=6)
ax.set_yticks(range(len(M)))
ax.set_yticklabels([gene(g) for g in M.index], fontsize=4.8)
ax.tick_params(length=0, pad=1.5)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.axvline(3.5, color=INK, lw=0.6)
ax.xaxis.set_ticks_position("bottom")
cax = mm_axes(fig, 163, 30, 2.2, 30)
cb = fig.colorbar(im, cax=cax)
cb.outline.set_visible(False)
cb.ax.tick_params(labelsize=6, length=2, width=0.5, color=INK)
cb.set_label("log2 fold change", fontsize=6, labelpad=2)
panel_letter(fig, ax, "C", dx_mm=-14, dy_mm=2)

audit_text(fig)
save(fig, str(A / "figures" / "fig1"))
site_dir = A.parents[1] / "site" / "assets" / "figures" / "mediator-knockdown-isgs"
site_dir.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig1.png", site_dir / "fig1.png")
print("fig1 written; heatmap genes", len(M))
