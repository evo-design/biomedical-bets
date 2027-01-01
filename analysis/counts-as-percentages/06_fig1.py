#!/usr/bin/env python3
"""Figure 1: the PRESERVE 1 best-overall-response values behave as participant counts.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies the PNG to
site/assets/figures/counts-as-percentages/fig1.png."""
import csv
import datetime as dt
import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

RES = HERE / "results"
num = json.load(open(HERE / "numbers.json"))
P = num["preserve1"]
rows = list(csv.DictReader(open(RES / "preserve1_bor.tsv"), delimiter="\t"))
COL = {"trilaciclib": PAL["magenta"], "placebo": PAL["blue"]}
ABBR = {"Complete response": "CR", "Partial response": "PR", "Stable disease": "SD", "Progressive disease": "PD",
        "Not evaluable": "NE"}
cats = list(ABBR)

fig = new_figure(height_mm=55)
Y0, H = 10, 38

# ---------------------------------------------------------------- A: posted values and the paper's counts
ax = mm_axes(fig, 11, Y0, 40, H)
style_axes(ax)
w = 0.36
for j, arm in enumerate(("trilaciclib", "placebo")):
    for i, c in enumerate(cats):
        r = next(x for x in rows if x["arm"] == arm and x["category"] == c)
        x = i + (j - 0.5) * (w + 0.04)
        ax.bar(x, int(r["registry_value"]), width=w, color=COL[arm], lw=0, zorder=2)
        ax.scatter(x, int(r["table_s2_count"]), marker="D", s=9, facecolor="white", edgecolor=INK, lw=0.5, zorder=3)
ax.set_xticks(range(len(cats)))
ax.set_xticklabels([ABBR[c] for c in cats])
ax.set_ylim(0, 100)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel("Posted value")
ax.legend(handles=[Patch(color=COL["trilaciclib"], lw=0, label="Trilaciclib"),
                   Patch(color=COL["placebo"], lw=0, label="Placebo"),
                   Line2D([], [], marker="D", ls="", markersize=3, markerfacecolor="white", markeredgecolor=INK,
                          markeredgewidth=0.5, label="Paper count")],
          loc="upper right", bbox_to_anchor=(1.02, 1.04))
panel_letter(fig, ax, "A", dx_mm=-9)

# ---------------------------------------------------------------- B: sums against N and against 100
ax = mm_axes(fig, 62, Y0, 22, H)
style_axes(ax)
for j, arm in enumerate(("trilaciclib", "placebo")):
    s, n = P[f"sum_{arm}"], P[f"n_{arm}"]
    ax.bar(j, s, width=0.55, color=COL[arm], lw=0, zorder=2)
    ax.plot([j - 0.36, j + 0.36], [n, n], color=INK, lw=0.9, zorder=3)
ax.axhline(100, color=PAL["ink2"], lw=0.6, ls=(0, (2.5, 1.5)), zorder=1)
ax.text(-0.82, 103, "100", ha="left", va="bottom", fontsize=6)
ax.set_xlim(-0.85, 1.6)
ax.set_ylim(0, 160)
ax.set_yticks([0, 40, 80, 120, 160])
ax.set_xticks([0, 1])
ax.set_xticklabels(["Trilaciclib", "Placebo"])
ax.set_ylabel("Sum of the five values")
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------------------------------------------------------- C: three readings of complete plus partial response
ax = mm_axes(fig, 96, Y0, 38, H)
style_axes(ax, grid=True)
readings = [("As labelled", "crpr_labelled"), ("Count / N", "crpr_count_pct"), ("Confirmed (record)", "registry_orr")]
for i, (lab, key) in enumerate(readings):
    for j, arm in enumerate(("trilaciclib", "placebo")):
        ax.bar(i + (j - 0.5) * 0.38, P[f"{key}_{arm}"], width=0.34, color=COL[arm], lw=0, zorder=2)
ax.set_xticks(range(3))
ax.set_xticklabels(["As\nlabeled", "Count\n÷ N", "Confirmed\n(record)"])
ax.set_ylim(0, 100)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel("CR + PR (% of patients)")
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: record history
ax = mm_axes(fig, 141, Y0, 29, H)
ax.set_axis_off()
d = lambda s: dt.date.fromisoformat(s[:10]).toordinal()
events = [(P["results_first_submitted"], "Results\nsubmitted"), (P["results_qc_date"], "Met review\ncriteria"),
          (P["results_first_posted"], "Posted"), (num["data_timestamp"], "Unchanged")]
t0, t1 = d(events[0][0]), d(events[-1][0])
span = t1 - t0
ys = [0.92, 0.70, 0.48, 0.10]
x = 0.06
ax.plot([x, x], [ys[0], ys[-1]], color=PAL["mid"], lw=0.8, zorder=1)
ax.plot([x, x], [ys[2], ys[-1]], color=PAL["magenta"], lw=2.2, solid_capstyle="butt", zorder=2)
for (date, lab), y in zip(events, ys):
    ax.scatter(x, y, s=14, color=INK if lab != "Posted" else PAL["magenta"], lw=0, zorder=3)
    ax.text(x + 0.09, y, f"{lab.replace(chr(10), ' ')}\n{date[:10]}", ha="left", va="center", fontsize=6,
            linespacing=1.15)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
panel_letter(fig, ax, "D", dx_mm=-3)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "counts-as-percentages"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
