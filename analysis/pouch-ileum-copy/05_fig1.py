"""Figure 1: the merged pouch block of participant cdp_1 repeats the participant's ileum block (reads results/ only)."""
import json
import shutil
import sys

import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import COPY_BLOCK, FIG, HERE, RES, SLUG, SOURCE_BLOCK, file_key

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, SEQ_BLUE, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

COPY, POUCH, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]
ident = json.load(open(RES / "identity.json"))
ov = pd.read_csv(RES / "barcode_overlaps.tsv", sep="\t")
rr = pd.read_csv(RES / "block_vs_file_r.tsv", sep="\t")
ov["file_label"] = [file_key(f) for f in ov.file]
rr["file_label"] = [file_key(f) for f in rr.rna_file]

fig = new_figure(height_mm=64)
Y0, H = 13, 42

# A: schematic of the merged release and the two deposited libraries of participant cdp_1
ax = mm_axes(fig, 2, Y0 - 4, 44, H + 8)
ax.set_xlim(0, 44)
ax.set_ylim(0, 50)
ax.axis("off")
blocks = sorted(ident["blocks"].items(), key=lambda kv: kv[1]["first_column"])
ncol = ident["cells"]
x0, w, yb, hb = 2, 40, 33, 4
for name, b in blocks:
    xa = x0 + w * (b["first_column"] - 1) / ncol
    xb = x0 + w * b["last_column"] / ncol
    col = COPY if name in (COPY_BLOCK, SOURCE_BLOCK) else PAL["light"]
    ax.add_patch(mpatches.Rectangle((xa, yb), xb - xa, hb, facecolor=col, edgecolor="white", lw=0.4))
ax.text(x0 + w, yb - 1.0, "merged matrix,\n22 samples", ha="right", va="top", fontsize=6)
cA = x0 + w * (ident["blocks"][COPY_BLOCK]["first_column"] - 1 + ident["blocks"][COPY_BLOCK]["cells"] / 2) / ncol
cB = x0 + w * (ident["blocks"][SOURCE_BLOCK]["first_column"] - 1 + ident["blocks"][SOURCE_BLOCK]["cells"] / 2) / ncol
ax.text(cA, yb - 1.0, "pouch\ncdp_1", ha="center", va="top", fontsize=6)
ax.text(cB, yb - 1.0, "ileum\ncdp_1", ha="center", va="top", fontsize=6)
ax.annotate("", xy=(cB, yb + hb + 0.3), xytext=(cA, yb + hb + 0.3),
            arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.6, connectionstyle="arc3,rad=-0.35"))
ax.text((cA + cB) / 2, yb + hb + 3.6, "identical", ha="center", va="bottom", fontsize=6)
# deposited libraries
bw, bh, by = 15, 6, 6
px, ix = 4, 25
ax.add_patch(mpatches.FancyBboxPatch((px, by), bw, bh, boxstyle="round,pad=0.3", facecolor="white", edgecolor=POUCH, lw=0.8))
ax.add_patch(mpatches.FancyBboxPatch((ix, by), bw, bh, boxstyle="round,pad=0.3", facecolor=PAL["magenta_light"],
                                     edgecolor=COPY, lw=0.8))
ax.text(px + bw / 2, by + bh / 2, "pouch library\nGSM7881818", ha="center", va="center", fontsize=6)
ax.text(ix + bw / 2, by + bh / 2, "ileum library\nGSM7881819", ha="center", va="center", fontsize=6)
for c in (cA, cB):
    ax.annotate("", xy=(ix + bw / 2, by + bh + 0.6), xytext=(c, yb - 7.5),
                arrowprops=dict(arrowstyle="-|>", color=COPY, lw=0.7, mutation_scale=6))
ax.text((px + ix + bw) / 2, by - 1.5, "deposited per-sample files", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-0.5, dy_mm=-2.5)

# B: share of each merged block's barcodes found in each deposited RNA library
order = ([f"pouch_ctrl_{i}" for i in range(1, 6)] + [f"pouch_cdp_{i}" for i in range(1, 7)] +
         [f"ileum_ctrl_{i}" for i in range(1, 6)] + [f"ileum_cdp_{i}" for i in range(1, 7)])
rna = ov[ov.kind == "rna"].copy()
rna["frac"] = rna.shared / rna.n_block_cells
Mx = rna.pivot_table(index="block", columns="file_label", values="frac").loc[order, order]
ax = mm_axes(fig, 68, Y0, H, H)
cmap = mcolors.LinearSegmentedColormap.from_list("seqb", ["#ffffff"] + SEQ_BLUE[1:])
im = ax.imshow(Mx.to_numpy(), cmap=cmap, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
for k in (5, 11, 16):
    ax.axhline(k - 0.5, color=PAL["ink2"], lw=0.3)
    ax.axvline(k - 0.5, color=PAL["ink2"], lw=0.3)
r_i, c_i = order.index(COPY_BLOCK), order.index(SOURCE_BLOCK)
ax.add_patch(mpatches.Rectangle((c_i - 0.5, r_i - 0.5), 1, 1, fill=False, edgecolor=COPY, lw=1.0))
ax.add_patch(mpatches.Rectangle((r_i - 0.5, r_i - 0.5), 1, 1, fill=False, edgecolor=POUCH, lw=1.0, ls=(0, (1.5, 1))))
groups = [("Pouch, ctrl", 0, 5), ("Pouch, CDP", 5, 11), ("Ileum, ctrl", 11, 16), ("Ileum, CDP", 16, 22)]
ax.set_xticks([(a + b - 1) / 2 for _, a, b in groups])
ax.set_xticklabels([g for g, _, _ in groups], rotation=30, ha="right")
ax.set_yticks([(a + b - 1) / 2 for _, a, b in groups])
ax.set_yticklabels([g for g, _, _ in groups])
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_xlabel("Deposited RNA library", labelpad=1)
ax.set_ylabel("Merged block", labelpad=1)
cax = mm_axes(fig, 68 + H - 12, Y0 + H + 2.2, 12, 1.6)
cb = fig.colorbar(im, cax=cax, ticks=[0, 1], orientation="horizontal")
cb.outline.set_linewidth(0.4)
cb.ax.xaxis.set_ticks_position("top")
cb.ax.tick_params(length=1.5, labelsize=6, pad=1)
cax.text(-0.08, 0.5, "share of block barcodes", transform=cax.transAxes, ha="right", va="center", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-19)

# C: share of each deposited library's barcodes found in the repeated block
ax = mm_axes(fig, 126, Y0, 16, H)
style_axes(ax)
cb_ = ov[ov.block == COPY_BLOCK].copy()
cb_["pct"] = 100 * cb_.shared / cb_.n_file_barcodes
rng = np.random.default_rng(1)
kinds = [("rna", "RNA"), ("tcr", "TCR"), ("bcr", "BCR")]
for xi, (k, _) in enumerate(kinds):
    sub = cb_[cb_.kind == k]
    for _, r in sub.iterrows():
        if r.file_label == SOURCE_BLOCK:
            ax.scatter([xi], [r.pct], s=16, color=COPY, zorder=4)
        elif r.file_label == COPY_BLOCK:
            ax.scatter([xi + 0.22], [r.pct], s=14, facecolor="white", edgecolor=POUCH, lw=0.8, zorder=4)
        else:
            ax.scatter([xi + rng.uniform(-0.25, 0.1)], [r.pct], s=6, color=GREY, zorder=3, lw=0)
ax.set_xticks(range(3))
ax.set_xticklabels([lab for _, lab in kinds])
ax.set_xlim(-0.5, 2.5)
ax.set_ylim(-2, 100)
ax.set_ylabel("Library barcodes in repeated block (%)")
panel_letter(fig, ax, "C", dx_mm=-11)

# D: median per-cell correlation between merged values and deposited raw counts
ax = mm_axes(fig, 155, Y0, 15, H)
style_axes(ax)
own = rr[(rr.file_label == rr.block) & (rr.block != COPY_BLOCK)]
ax.scatter(rng.uniform(-0.2, 0.2, len(own)), own.median_cell_r, s=6, color=GREY, lw=0, zorder=3)
cp = rr[(rr.block == COPY_BLOCK) & (rr.file_label == COPY_BLOCK)].median_cell_r.iloc[0]
ci = rr[(rr.block == COPY_BLOCK) & (rr.file_label == SOURCE_BLOCK)].median_cell_r.iloc[0]
ax.scatter([1], [cp], s=14, facecolor="white", edgecolor=POUCH, lw=0.8, zorder=4)
ax.scatter([2], [ci], s=16, color=COPY, zorder=4)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["other blocks", "pouch library", "ileum library"], rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.5, 2.5)
ax.set_ylim(0, 1.03)
ax.set_ylabel("Median per-cell r")
panel_letter(fig, ax, "D", dx_mm=-11)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", site / "fig1.png")
print("wrote", FIG / "fig1.png")
