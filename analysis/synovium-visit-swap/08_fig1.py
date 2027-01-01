"""Figure 1: the deposited matrix and the raw reads carry opposite visit labels (reads results/ and numbers.json)."""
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
near = pd.read_csv(RES / "identity_nearest.tsv", sep="\t")
cv = pd.read_csv(RES / "identity_change_vectors.tsv", sep="\t")
rq = pd.read_csv(RES / "requant_per_run.tsv", sep="\t")
lc = pd.read_csv(RES / "identity_libsize_change.tsv", sep="\t", index_col=0)
ly = pd.read_csv(RES / "identity_lymphoid.tsv", sep="\t")
SW, CT, GR = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(height_mm=112)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 1, 60, 56, 48)
ax.set_xlim(0, 56)
ax.set_ylim(0, 48)
ax.axis("off")
ax.text(12, 45, "deposited\ncount matrix", ha="center", va="top", fontsize=6)
ax.text(44, 45, "raw reads, NCBI\nrecount, GEO2R", ha="center", va="top", fontsize=6)
ys = {"pre": 30, "post": 14}
for x0 in (4, 36):
    for lab, y in ys.items():
        ax.add_patch(mpatches.FancyBboxPatch((x0, y - 3.5), 16, 7, boxstyle="round,pad=0.4", facecolor=PAL["faint"],
                                             edgecolor=PAL["ink2"], lw=0.5))
        ax.text(x0 + 8, y, "before" if lab == "pre" else "week 12", ha="center", va="center", fontsize=6)
for a, b in [("pre", "post"), ("post", "pre")]:
    ax.annotate("", xy=(35.2, ys[b]), xytext=(20.8, ys[a]),
                arrowprops=dict(arrowstyle="<|-|>", color=SW, lw=0.8, mutation_scale=6, shrinkA=0, shrinkB=0))
ax.text(28, 4.5, "same library, opposite label", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-3)

# ---------------- B: nearest profile ----------------
ax = mm_axes(fig, 72, 66, 38, 38)
style_axes(ax)
lo_b = min(-0.2, np.floor(10 * min(near.r_nominal.min(), near.r_opposite.min())) / 10 - 0.05)
ax.plot([lo_b, 1], [lo_b, 1], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.scatter(near.r_nominal, near.r_opposite, s=7, c=SW, lw=0, alpha=0.85, clip_on=False)
ax.set_xlim(lo_b, 1)
ax.set_ylim(lo_b, 1)
ax.set_xticks([-0.5, 0, 0.5, 1])
ax.set_yticks([-0.5, 0, 0.5, 1])
ax.set_xlabel("r with same-title column")
ax.set_ylabel("r with other-visit column")
ax.text(0.97, 0.03, f"{N['nearest_profile']['n']} NCBI profiles", transform=ax.transAxes, ha="right", va="bottom", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------- C: change vectors ----------------
ax = mm_axes(fig, 126, 66, 42, 38)
style_axes(ax)
bins = np.arange(-1, 0.101, 0.025)
ax.hist(cv.r, bins=bins, color=SW, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xlim(-1, 0.1)
ax.set_xticks([-1, -0.5, 0])
ax.set_xlabel("r of post-minus-pre change,\ndeposited vs NCBI")
ax.set_ylabel("Patients")
panel_letter(fig, ax, "C", dx_mm=-8)

# ---------------- D: runs re-quantified from reads ----------------
ax = mm_axes(fig, 10, 12, 38, 38)
style_axes(ax)
d = rq[rq.table == "deposited"]
c = rq[(rq.table == "ncbi") & rq.r_nominal.notna()]
lo_d = min(0.0, np.floor(10 * np.nanmin(pd.concat([d.r_nominal, d.r_opposite, c.r_nominal, c.r_opposite]))) / 10 - 0.05)
ax.plot([lo_d, 0.9], [lo_d, 0.9], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.scatter(c.r_nominal, c.r_opposite, s=9, facecolors="white", edgecolors=CT, lw=0.7, label="NCBI table (control)",
           clip_on=False)
ax.scatter(d.r_nominal, d.r_opposite, s=9, c=SW, lw=0, label="deposited table", clip_on=False)
ax.set_xlim(lo_d, 0.9)
ax.set_ylim(lo_d, 0.9)
ax.set_xticks([-0.4, 0, 0.4, 0.8])
ax.set_yticks([-0.4, 0, 0.4, 0.8])
ax.set_xlabel("r with same-title column")
ax.set_ylabel("r with other-visit column")
ax.legend(loc="lower left", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, ax, "D", dx_mm=-9)

# ---------------- E: library sizes ----------------
ax = mm_axes(fig, 68, 12, 38, 38)
style_axes(ax)
ax.axhline(0, color=PAL["light"], lw=0.4)
ax.axvline(0, color=PAL["light"], lw=0.4)
ax.scatter(lc.d_log_ena, lc.d_log_dep, s=7, c=SW, lw=0, alpha=0.85)
ax.set_xlabel("Change in log reads per run\n(sequence archive, by title)")
ax.set_ylabel("Change in log column total\n(deposited, by title)")
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------------- F: lymphoid score in good responders ----------------
ax = mm_axes(fig, 126, 12, 42, 38)
style_axes(ax)
for i, (tab, lab) in enumerate([("deposited", "deposited\nlabels"), ("ncbi", "NCBI\nlabels")]):
    g = ly[(ly.table == tab) & (ly.status == "Responder")]
    x0 = 3 * i
    for r in g.itertuples():
        col = SW if r.change < 0 else CT
        ax.plot([x0, x0 + 1], [r.pre, r.post], color=col, lw=0.5, alpha=0.8)
        ax.scatter([x0, x0 + 1], [r.pre, r.post], s=3, c=col, lw=0, zorder=3)
ax.set_xticks([0, 1, 3, 4])
ax.set_xticklabels(["before", "wk 12", "before", "wk 12"])
ax.set_xlim(-0.5, 4.5)
ax.set_ylim(0, 1.12)
ax.set_yticks([0, 0.5, 1])
ax.text(0.5, 1.12, "deposited labels", ha="center", va="top", fontsize=6)
ax.text(3.5, 1.12, "NCBI labels", ha="center", va="top", fontsize=6)
ax.set_ylabel("Lymphoid chemokine score")
panel_letter(fig, ax, "F", dx_mm=-8)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
