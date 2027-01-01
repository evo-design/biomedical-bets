"""Figure 2: checks on the CoA fall (specificity among metabolites, position in the run) (reads results/ only)."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, SEQ_BLUE, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "aged-muscle-coa"
LABEL = {"Muscle (Quad)": "Muscle", "Pancreas": "Pancreas", "Thymus": "Thymus", "Tongue": "Tongue",
         "Kidney": "Kidney", "Spleen": "Spleen", "Brain": "Brain", "Liver": "Liver", "Bladder": "Bladder",
         "Heart": "Heart", "Lung": "Lung"}
AGE_COL = {1: SEQ_BLUE[1], 3: SEQ_BLUE[2], 18: SEQ_BLUE[3], 21: SEQ_BLUE[5], 24: SEQ_BLUE[6]}

fig = new_figure(height_mm=96)
# panels A and B share one y range, set to cover every metabolite in both organs
_t = pd.concat([pd.read_csv(RES / f"metabolite_age_t_{tag}.tsv", sep="\t").age_t_med for tag in ("muscle", "pancreas")])
RANK_YLIM = (min(-11.5, float(_t.min()) - 0.6), max(9.5, float(_t.max()) + 0.6))


def rank_panel(ax, tag, title, marks, letter):
    T = pd.read_csv(RES / f"metabolite_age_t_{tag}.tsv", sep="\t").reset_index(drop=True)
    x = np.arange(1, len(T) + 1)
    ax.scatter(x, T.age_t_med, s=2.5, color=PAL["mid"], lw=0, zorder=2)
    for met, lab, dx, dy, ha in marks:
        i = int(T.index[T.metabolite == met][0])
        c = PAL["magenta"] if met == "Coenzyme A" else PAL["ink2"]
        ax.scatter(x[i], T.age_t_med.iloc[i], s=12, color=c, ec="white", lw=0.3, zorder=3)
        ax.text(x[i] + dx, T.age_t_med.iloc[i] + dy, lab, ha=ha, va="center", fontsize=6)
    ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
    ax.set_xlim(-4, len(T) + 5)
    ax.set_ylim(*RANK_YLIM)
    ax.set_xlabel(f"Rank among {len(T)} metabolites")
    ax.text(0.04, 0.97, title, transform=ax.transAxes, ha="left", va="top", fontsize=7)
    style_axes(ax)
    panel_letter(fig, ax, letter)


ax_a = mm_axes(fig, 12, 58, 42, 33)
rank_panel(ax_a, "muscle", "Muscle", [("Phosphocreatine", "Phosphocreatine", 5, 0, "left"),
                                       ("Coenzyme A", "CoA", 6, -1.3, "left"),
                                       ("ATP", "ATP", 4, 1.0, "left")], "A")
ax_a.set_ylabel("Age t (median-normalized)")
ax_b = mm_axes(fig, 66, 58, 42, 33)
rank_panel(ax_b, "pancreas", "Pancreas", [("Coenzyme A", "CoA", 5, 0, "left"), ("ATP", "ATP", -5, 0.9, "right")], "B")
ax_b.set_yticklabels([])

# ---------------- C: order check of the ratio ----------------
oc = pd.read_csv(RES / "order_check.tsv", sep="\t")
oc = oc[oc["var"] == "ratio"].set_index("organ")
order = oc.sort_values("age_t").index.tolist()
ax = mm_axes(fig, 132, 58, 36, 31)
for i, o in enumerate(order):
    a, b = oc.at[o, "age_t"], oc.at[o, "age_t_order_adjusted"]
    ax.plot([a, b], [i, i], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter(a, i, s=10, color=PAL["violet"], lw=0, zorder=3)
    ax.scatter(b, i, s=10, facecolor="white", edgecolor=PAL["violet"], lw=0.7, zorder=3)
ax.axvline(0, color=PAL["ink"], lw=0.5, zorder=0)
for v in (-2, 2):
    ax.axvline(v, color=PAL["light"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([LABEL[o] for o in order])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-7, 13)
ax.set_xlabel("Ratio age t")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3, color=PAL["violet"], label="As deposited"),
                   Line2D([], [], marker="o", ls="", ms=3, mfc="white", mec=PAL["violet"], mew=0.7,
                          label="Trend removed")],
          loc="lower left", bbox_to_anchor=(-0.05, 1.0), ncol=2, fontsize=6, borderaxespad=0.1, columnspacing=0.8)
style_axes(ax)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "C", dx_mm=-14)

# ---------------- D, E: CoA by sample number ----------------
mv = pd.read_csv(RES / "mouse_values.tsv", sep="\t")


def run_panel(ax, organ, letter, legend=False):
    g = mv[mv.organ == organ].sort_values("idx")
    for a, h in g.groupby("age"):
        ax.scatter(h.idx, h.log2_coa, s=6, color=AGE_COL[a], lw=0, zorder=3, label=f"{a} mo")
    for (sx, a), h in g.groupby(["sex", "age"]):
        ax.plot([h.idx.min() - 0.3, h.idx.max() + 0.3], [h.log2_coa.mean()] * 2, color=AGE_COL[a], lw=0.8,
                zorder=2)
    b = g[g.sex == "Female"].idx.min() - 0.5
    ax.axvline(b, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    lo, hi = g.log2_coa.min(), g.log2_coa.max()
    ax.set_ylim(lo - 0.25 * (hi - lo), hi + 0.25 * (hi - lo))
    yt = ax.get_ylim()[1] - 0.05 * (ax.get_ylim()[1] - ax.get_ylim()[0])
    ax.text(b - 1, yt, "Males", ha="right", va="top", fontsize=6)
    ax.text(b + 1, yt, "Females", ha="left", va="top", fontsize=6)
    ax.set_xlim(0, 71)
    ax.set_xlabel("Sample number in the deposit")
    ax.text(0.0, 1.04, LABEL[organ], transform=ax.transAxes, ha="left", va="bottom", fontsize=7)
    style_axes(ax)
    panel_letter(fig, ax, letter)
    if legend:
        ax.legend(loc="lower left", ncol=5, fontsize=6, borderaxespad=0.1, columnspacing=0.8, handletextpad=0.1)


ax_d = mm_axes(fig, 12, 10, 72, 34)
run_panel(ax_d, "Kidney", "D", legend=True)
ax_d.set_ylabel("log2 CoA")
ax_e = mm_axes(fig, 96, 10, 72, 34)
run_panel(ax_e, "Muscle (Quad)", "E")

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig2.png")
print("wrote", out)
