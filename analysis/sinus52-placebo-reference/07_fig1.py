"""Figure 1: the placebo column of Table E4 is referenced to one early-termination array of another sex."""
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

from common import FIG, HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

e4 = pd.read_csv(RES / "e4_recomputed.tsv", sep="\t")
alt = pd.read_csv(RES / "alternatives.tsv", sep="\t")
wd = pd.read_csv(RES / "within_subject_sex_diff.tsv", sep="\t")
ident = dict(pd.read_csv(RES / "identity_summary.tsv", sep="\t", dtype=str).values)
MAG, GRAY, BLUE = PAL["magenta"], PAL["mid"], PAL["blue"]

fig = new_figure(height_mm=103)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 4, 57, 50, 41)
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
xs = {"Baseline": 1.6, "Week 24": 5.0, "Early\ntermination": 8.4}
for lab, x in xs.items():
    ax.text(x, 9.6, lab, ha="center", va="top", fontsize=6)
rows = [8.0, 7.0, 6.0, 4.4, 3.4]
for i, y in enumerate(rows):
    ax.add_patch(FancyArrowPatch((xs["Baseline"] + 0.35, y), (xs["Week 24"] - 0.35, y), arrowstyle="-|>",
                                 mutation_scale=5, lw=0.6, color=PAL["ink2"]))
    ax.plot(xs["Baseline"], y, "o", ms=3.6, mfc="white", mec=PAL["ink2"], mew=0.6)
    ax.plot(xs["Week 24"], y, "o", ms=3.6, color=BLUE, mec=BLUE)
for xx in (xs["Baseline"], xs["Week 24"]):
    ax.plot([xx] * 3, [5.0, 5.25, 5.5], ls="", marker="o", ms=0.9, color=PAL["ink2"])
yt = rows[-1]
ax.plot(xs["Early\ntermination"], yt, "D", ms=3.8, color=MAG, mec=MAG)
ax.add_patch(FancyArrowPatch((xs["Early\ntermination"] - 0.2, yt - 0.35), (xs["Week 24"] + 0.15, yt - 0.4),
                             connectionstyle="arc3,rad=-0.45", arrowstyle="-|>", mutation_scale=5, lw=0.8, color=MAG))
ax.text(xs["Early\ntermination"], yt + 0.75, "sex mismatch", ha="center", va="bottom", fontsize=6)
ax.text(0.2, 1.25, "Stated design: mean of 19 changes\nfrom baseline (gray arrows)", ha="left", va="center", fontsize=6)
ax.text(0.2, -0.2, "Table E4 fit: week 24 against\none early-termination array", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-3, dy_mm=1.5)

# ---------------- B: identity scatter ----------------
ax = mm_axes(fig, 68, 62, 36, 36)
style_axes(ax)
m = e4.printed_placebo.notna()
ax.scatter(e4.paired_placebo[m], e4.printed_placebo[m], s=4, color=GRAY, lw=0, label="Paired baseline mean", zorder=2)
ax.scatter(e4.et_reference_placebo[m], e4.printed_placebo[m], s=4, color=MAG, lw=0, label="Early-termination reference",
           zorder=3)
lim = (-10, 10)
ax.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xticks([-10, -5, 0, 5, 10]); ax.set_yticks([-10, -5, 0, 5, 10])
ax.set_xlabel("Recomputed placebo change (log2)")
ax.set_ylabel("Printed placebo change (log2)")
ax.legend(loc="lower right", fontsize=6, handletextpad=0.1, borderaxespad=0.0, markerscale=1.6)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------- C: alternatives ----------------
short = {
    "Paired baseline mean (the stated design)": "Paired baseline mean (stated)",
    "Patient-intercept model, all placebo participants, baseline reference": "Baseline reference, all placebo",
    "Unpaired mean of all placebo arrays": "Unpaired visit means",
    "ET array used as week 24 for its participant": "ET array as week 24",
    "ET array used as baseline for its participant": "ET array as baseline",
    "ET array averaged with week 24": "ET averaged with week 24",
    "Participant with the ET array dropped": "ET participant dropped",
    "Median paired change": "Median paired change",
    "Reversed sign (baseline minus week 24)": "Reversed sign",
    "Week 24 minus ET array, one participant alone": "Week 24 minus ET, alone",
    "Patient-intercept model, ET reference": "ET reference (model)",
}
best_other = int(ident["assignment_other_max_matches"])
labels = [short[c] for c in alt.construction] + ["ET array given to another"]
vals = list(alt["matches_within_0.005"]) + [best_other]
order = np.arange(len(labels))[::-1]
ax = mm_axes(fig, 141, 62, 28, 36)
style_axes(ax)
cols = [MAG if l == "ET reference (model)" else GRAY for l in labels]
ax.barh(order, vals, height=0.62, color=cols, lw=0)
ax.set_yticks(order)
ax.set_yticklabels(labels, fontsize=6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 195); ax.set_xticks([0, 50, 100, 150])
ax.set_xlabel(f"Entries matched (of {int(ident['n_numeric_placebo'])})")
for y, v in zip(order, vals):
    ax.text(v + 4, y, str(v), va="center", ha="left", fontsize=5.5)
ax.set_ylim(-0.6, len(labels) - 0.4)
panel_letter(fig, ax, "C", dx_mm=-35)

# ---------------- D: range test ----------------
ax = mm_axes(fig, 13, 12, 62, 36)
style_axes(ax)
d = e4[m].sort_values("printed_placebo").reset_index(drop=True)
x = np.arange(len(d))
ax.vlines(x, d.min_individual_placebo_change, d.max_individual_placebo_change, color=PAL["light"], lw=0.9, zorder=1)
ax.scatter(x, d.paired_placebo, s=2.5, color=BLUE, lw=0, zorder=2)
out = d.outside_individual_range.astype(bool)
ax.scatter(x[~out], d.printed_placebo[~out], s=4, color=PAL["ink2"], lw=0, zorder=3)
ax.scatter(x[out], d.printed_placebo[out], s=5, color=MAG, lw=0, zorder=4)
ax.axhline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_xlim(-3, len(d) + 2); ax.set_xticks([0, 50, 100, 150])
ax.set_xlabel("Table E4 entries, ranked by printed placebo change")
ax.set_ylabel("Placebo change (log2)")
h = [Line2D([], [], color=PAL["light"], lw=2.5), Line2D([], [], ls="", marker="o", ms=2.2, color=BLUE),
     Line2D([], [], ls="", marker="o", ms=2.6, color=PAL["ink2"]), Line2D([], [], ls="", marker="o", ms=2.6, color=MAG)]
ax.legend(h, ["Range of 19 individual changes", "Paired mean", "Printed, inside range", "Printed, outside range"],
          loc="upper left", fontsize=6, borderaxespad=0.0)
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------- E: P values ----------------
ax = mm_axes(fig, 90, 12, 34, 36)
style_axes(ax)
mp = e4.printed_p.notna() & e4.printed_dfc.notna()
ax.scatter(e4.printed_p[mp], e4.p_clean_onesided[mp], s=4, color=GRAY, lw=0, label="Paired difference", zorder=2)
ax.scatter(e4.printed_p[mp], e4.p_hybrid_onesided[mp], s=4, color=MAG, lw=0, label="Early-termination difference",
           zorder=3)
ax.plot([0, 1], [0, 1], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xlim(-0.02, 0.52); ax.set_ylim(-0.02, 0.58)
ax.set_xticks([0, 0.25, 0.5]); ax.set_yticks([0, 0.25, 0.5])
ax.set_xlabel("Printed P value")
ax.set_ylabel("Recomputed P value")
ax.legend(loc="upper left", bbox_to_anchor=(0.1, 1.04), fontsize=6, handletextpad=0.1, borderaxespad=0.0,
          markerscale=1.6)
panel_letter(fig, ax, "E", dx_mm=-9)

# ---------------- F: sex check ----------------
ax = mm_axes(fig, 139, 12, 31, 36)
style_axes(ax)
cats = [("baseline-week 24 pair", "Matched\npairs", PAL["ink2"]),
        ("discordant baseline-week 24 pair", "Mis-\nmatched\npair", BLUE),
        ("ET array vs its participant's other arrays", "ET vs\nown", MAG),
        ("other ET array vs baseline", "Other\nET", PAL["ink2"])]
rng = np.random.default_rng(7)
for i, (k, lab, c) in enumerate(cats):
    y = wd.loc[wd.kind == k, "abs_score_diff"].values
    xj = i + (rng.uniform(-0.22, 0.22, len(y)) if len(y) > 3 else np.linspace(-0.08, 0.08, len(y)) if len(y) > 1 else 0)
    ax.scatter(xj, y, s=5, color=c, lw=0, zorder=2)
ax.set_xticks(range(len(cats)))
ax.set_xticklabels([c[1] for c in cats], fontsize=5.5)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, len(cats) - 0.4)
ax.set_ylim(0, 4.2)
ax.set_ylabel("Sex score difference")
panel_letter(fig, ax, "F", dx_mm=-9)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "sinus52-placebo-reference"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", site / "fig1.png")
print("fig1 written")
