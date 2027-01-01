"""Figure 1: in GSE264331, four of the first eight count matrices sit under the other donor's record and diabetes label,
two under another section of the same donor, and one matrix is filed twice."""
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, SEQ_BLUE, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import FIG, RES, SITE, descriptor  # noqa: E402

r = lambda f, **kw: pd.read_csv(RES / f, sep="\t", **kw)
M = r("mapping.tsv")
dep = r("fit_depth.tsv", index_col=0)
T = descriptor().set_index("geo")
title_of = M.set_index("gsm").title
gsm_of = M.set_index("title").gsm
LAB = {"T2D": PAL["magenta_light"], "NGT": PAL["blue_light"]}
CROSS, SAME, DUP = PAL["red"], PAL["ink2"], PAL["ink"]

fig = new_figure(height_mm=128)

# (A) where the first eight matrices come from ------------------------------------------------------------------
ax = mm_axes(fig, 2, 60, 72, 62)
ax.set_xlim(0, 72)
ax.set_ylim(-14, 62)
ax.axis("off")
first = M.iloc[:8].reset_index(drop=True)
y = {t: 52 - 6.6 * i for i, t in enumerate(first.title)}
bw, bh, xl, xr = 19, 4.6, 1, 46
ax.text(xl + bw / 2, 58.5, "GEO record\n(title and label)", ha="center", va="bottom", fontsize=6)
ax.text(xr + 12.5, 58.5, "Section whose matrix\nis attached", ha="center", va="bottom", fontsize=6)
sec_no = {}
for t in first.title:
    row = T.loc[t]
    sec_no[t] = f"{row.status} donor, section {row.replicate}"
for t in first.title:
    lab = first.set_index("title").loc[t, "label"]
    ax.add_patch(mpatches.FancyBboxPatch((xl, y[t] - bh / 2), bw, bh, boxstyle="round,pad=0,rounding_size=0.8",
                                         fc=LAB[lab], ec="none"))
    ax.text(xl + 1.4, y[t], t, ha="left", va="center", fontsize=6)
    ax.text(xl + bw - 1.4, y[t], lab, ha="right", va="center", fontsize=6)
    st = T.loc[t, "status"]
    ax.add_patch(mpatches.FancyBboxPatch((xr, y[t] - bh / 2), 25, bh, boxstyle="round,pad=0,rounding_size=0.8",
                                         fc=LAB[st], ec="none"))
    ax.text(xr + 12.5, y[t], sec_no[t], ha="center", va="center", fontsize=6)
dup_mid = (y["Vis3-C"] + y["Vis3-D"]) / 2
for row in first.itertuples():
    y0 = y[row.title]
    if row.duplicate_content:
        ax.plot([xl + bw + 0.6, xr - 5.5], [y0, dup_mid], color=DUP, lw=0.8, ls=(0, (2.2, 1.4)))
        continue
    y1 = y[row.implied_title]
    col, lw = (CROSS, 1.2) if row.kind == "other donor" else (SAME, 0.8)
    ax.plot([xl + bw + 0.6, xr - 0.6], [y0, y1], color=col, lw=lw, solid_capstyle="round")
# bracket: one matrix, two records
bx = xr - 5.5
ax.plot([bx, bx + 1.6, bx + 1.6, bx + 1.6, bx + 1.6, bx], [dup_mid, dup_mid, y["Vis3-C"], y["Vis3-D"], dup_mid, dup_mid],
        color=DUP, lw=0.6)
ax.plot([bx + 1.6, xr - 0.6], [y["Vis3-C"]] * 2, color=DUP, lw=0.6)
ax.plot([bx + 1.6, xr - 0.6], [y["Vis3-D"]] * 2, color=DUP, lw=0.6)
leg = [(Line2D([], [], color=CROSS, lw=1.2), "Other donor, opposite label"),
       (Line2D([], [], color=SAME, lw=0.8), "Same donor, other section"),
       (Line2D([], [], color=DUP, lw=0.8, ls=(0, (2.2, 1.4))), "One matrix on two records (section 3 or 4)")]
ax.legend([h for h, _ in leg], [s for _, s in leg], loc="upper left", bbox_to_anchor=(0.0, 0.135), fontsize=6,
          handlelength=2.2, borderaxespad=0)
ax.add_patch(mpatches.Rectangle((49, -13.2), 2.6, 2.2, fc=LAB["T2D"], ec="none"))
ax.text(52.3, -12.1, "T2D", va="center", fontsize=6)
ax.add_patch(mpatches.Rectangle((59, -13.2), 2.6, 2.2, fc=LAB["NGT"], ec="none"))
ax.text(62.3, -12.1, "NGT", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-3)

# (B) 16 x 16 mask fits ---------------------------------------------------------------------------------------
order = M.gsm.tolist()
Z = dep.loc[order, order].values
ax = mm_axes(fig, 98, 66, 54, 54)
cmap = LinearSegmentedColormap.from_list("seq", ["#ffffff"] + SEQ_BLUE)
im = ax.imshow(Z, cmap=cmap, vmin=0.3, vmax=1.0, interpolation="nearest", aspect="equal")
n = len(order)
for i in range(n):
    ax.add_patch(mpatches.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, ec=PAL["ink"], lw=0.6))
for i, row in enumerate(M.itertuples()):
    j = order.index(gsm_of[row.implied_title])
    if j != i:
        ax.scatter(j, i, s=6, color=CROSS if row.kind == "other donor" else SAME, lw=0, zorder=3)
    if row.duplicate_content:
        ax.scatter(i, i, s=5, facecolor="none", edgecolor=DUP, lw=0.5, zorder=3)
ax.axhline(7.5, color=PAL["ink"], lw=0.5)
ax.axvline(7.5, color=PAL["ink"], lw=0.5)
labels = [title_of[g] for g in order]
ax.set_xticks(range(n))
ax.set_xticklabels(labels, rotation=90, fontsize=5)
ax.set_yticks(range(n))
ax.set_yticklabels(labels, fontsize=5)
ax.tick_params(length=1.5, pad=1)
ax.set_xlabel("Tissue mask of GEO record")
ax.set_ylabel("Count matrix attached to GEO record")
for s in ("top", "right"):
    ax.spines[s].set_visible(True)
cax = mm_axes(fig, 156, 66, 2.2, 54)
cb = fig.colorbar(im, cax=cax)
cb.outline.set_linewidth(0.4)
cb.ax.tick_params(labelsize=6, length=1.5, width=0.4)
cb.set_label("Mask fit (AUC)", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-19, dy_mm=0)

# (C) own mask against the mask of the record named by the file -------------------------------------------------
ax = mm_axes(fig, 12, 13, 60, 34)
style_axes(ax)
for i, row in enumerate(M.itertuples()):
    own = dep.loc[row.gsm, row.gsm]
    imp = dep.loc[row.gsm, gsm_of[row.implied_title]]
    col = CROSS if row.kind == "other donor" else (SAME if row.kind.startswith("same") else PAL["mid"])
    if row.kind != "own file":
        ax.plot([i, i], [own, imp], color=col, lw=0.8, zorder=1)
    ax.scatter(i, imp, s=9, color=col if row.kind != "own file" else PAL["ink2"], lw=0, zorder=3)
    ax.scatter(i, own, s=9, facecolor="white", edgecolor=PAL["ink"], lw=0.6, zorder=4)
ax.axvline(7.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks(range(n))
ax.set_xticklabels(labels, rotation=90, fontsize=5)
ax.set_xlim(-0.7, n - 0.3)
ax.set_ylim(0.4, 1.0)
ax.set_yticks([0.4, 0.6, 0.8, 1.0])
ax.set_ylabel("Mask fit (AUC)")
h = [Line2D([], [], ls="", marker="o", ms=3, mfc="white", mec=PAL["ink"], mew=0.6),
     Line2D([], [], ls="", marker="o", ms=3, mfc=PAL["ink2"], mec="none")]
ax.legend(h, ["Record's own mask", "Mask of the record named\nby the file"], loc="lower left",
          bbox_to_anchor=(0.52, 0.0), fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-10, dy_mm=1)

# (D) sex-chromosome genes ---------------------------------------------------------------------------------------
ax = mm_axes(fig, 88, 13, 32, 34)
style_axes(ax)
agree = M.expr_sex == M.record_sex
ax.scatter(M.xist_cpm[agree], M.y_cpm[agree], s=10, color=PAL["mid"], lw=0, zorder=2, label="Agrees with record's donor")
ax.scatter(M.xist_cpm[~agree], M.y_cpm[~agree], s=10, color=CROSS, lw=0, zorder=3,
           label="Contradicts record's donor")
ax.set_xlim(-9, 110)
ax.set_ylim(-20, 380)
ax.set_xticks([0, 50, 100])
ax.set_yticks([0, 100, 200, 300])
ax.set_xlabel(f"{gene('XIST')} (CPM)")
ax.set_ylabel("Seven Y-chromosome genes (CPM)")
ax.legend(loc="upper right", bbox_to_anchor=(1.04, 1.04), fontsize=6, handletextpad=0.1)
panel_letter(fig, ax, "D", dx_mm=-11, dy_mm=1)

# (E) the duplicated matrix, spot by spot --------------------------------------------------------------------------
sp = r("spot_pairs.tsv")
ax = mm_axes(fig, 136, 13, 32, 34)
style_axes(ax)
s = sp[sp.pair == "sequential"]
ax.scatter(s.depth_a, s.depth_b, s=2, color=PAL["mid"], lw=0, label="Two sequential sections", rasterized=False)
d = sp[sp.pair == "duplicate"]
ax.scatter(d.depth_a, d.depth_b, s=2, color=PAL["blue_dark"], lw=0, label="Vis3-C and Vis3-D")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(30, 1e5)
ax.set_ylim(30, 1e5)
ax.set_xlabel("UMIs per spot, first matrix")
ax.set_ylabel("UMIs per spot, second matrix")
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.06), fontsize=6, markerscale=2.5, handletextpad=0.1)
panel_letter(fig, ax, "E", dx_mm=-11, dy_mm=1)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", SITE / "fig1.png")
