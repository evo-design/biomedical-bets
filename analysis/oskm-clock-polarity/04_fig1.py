"""Figure 1: after transient reprogramming, hypomethylation and hypermethylation clocks split at day 17 (results/)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "oskm-clock-polarity"
C_HYPO, C_HYPER = PAL["magenta"], PAL["blue"]
num = json.load(open(HERE / "numbers.json"))
cd = pd.read_csv(RES / "clock_deltas.tsv", sep="\t")
cd = cd[cd.scheme == "donor"]
sh = pd.read_csv(RES / "methylation_shift.tsv", sep="\t")
sh = sh[(sh.scheme == "donor") & (sh.grp == "OFF")]

fig = new_figure(height_mm=118)

# ---------------- A: design ----------------
ax = mm_axes(fig, 2, 70, 92, 44)
ax.set_xlim(0, 92)
ax.set_ylim(0, 44)
ax.axis("off")


def box(x, y, w, h, text, face):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.2,rounding_size=1.0", fc=face, ec=PAL["mid"],
                                lw=0.5))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6, linespacing=1.1)


def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=PAL["ink2"]))


ages = num["design"]["donor_ages"]
box(1, 30, 19, 9, f"Skin fibroblasts\n3 donors, {min(ages)}\u2013{max(ages)} y", PAL["faint"])
arrow(20.6, 34.5, 25.4, 34.5)
box(26, 30, 22, 9, "OSKM on\n10, 13, 15, or 17 days", PAL["violet_light"])
arrow(48.6, 34.5, 53.4, 34.5)
box(54, 35, 36, 6.5, "Transiently reprogrammed", PAL["magenta_light"])
box(54, 26.5, 36, 6.5, "Failed to reprogram", PAL["faint"])
ax.text(72, 23.2, "sorted, then OSKM off for 4 or more weeks", ha="center", va="center", fontsize=6)
box(26, 17.5, 22, 7, "Factor-on samples", PAL["faint"])
arrow(37, 29.4, 37, 25.1)
box(54, 14.5, 36, 7, "Mock-infected controls,\nsame donor and day", PAL["faint"])
ref = num["reference"]
ax.text(1, 11, f"Clocks trained on blood of {ref['n_hannum']:,} people aged "
        f"{ref['hannum_age_min']:.0f}\u2013{ref['hannum_age_max']:.0f} (Hannum):", ha="left", va="center", fontsize=6)
n_cl = num["parameters"]["n_clock_cpgs"]
ax.text(4, 6, f"hypermethylation clock: the {n_cl:,} CpGs that gain methylation with age most strongly",
        ha="left", va="center", fontsize=6)
ax.text(4, 1.5, f"hypomethylation clock: the {n_cl:,} CpGs that lose methylation with age most strongly",
        ha="left", va="center", fontsize=6)
ax.plot([1.5, 3.2], [6, 6], color=C_HYPER, lw=2.0, solid_capstyle="butt")
ax.plot([1.5, 3.2], [1.5, 1.5], color=C_HYPO, lw=2.0, solid_capstyle="butt")
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-3)

# ---------------- B: why a uniform loss splits the clocks ----------------
ax = mm_axes(fig, 112, 72, 52, 38)
x = np.linspace(0, 1, 50)
ax.plot(x, 0.35 + 0.4 * x, color=C_HYPER, lw=1.2)
ax.plot(x, 0.75 - 0.4 * x, color=C_HYPO, lw=1.2)
xa = 0.55
for f, c in ((lambda v: 0.35 + 0.4 * v, C_HYPER), (lambda v: 0.75 - 0.4 * v, C_HYPO)):
    y0 = f(xa)
    ax.scatter([xa], [y0], s=14, color=c, zorder=3)
    ax.annotate("", xy=(xa, y0 - 0.12), xytext=(xa, y0), arrowprops=dict(arrowstyle="-|>", color=PAL["ink2"], lw=0.6,
                                                                       mutation_scale=6))
    xn = (y0 - 0.12 - 0.35) / 0.4 if c == C_HYPER else (0.75 - (y0 - 0.12)) / 0.4
    ax.scatter([xn], [y0 - 0.12], s=14, facecolor="white", edgecolor=c, lw=0.8, zorder=3)
    ax.plot([xa, xn], [y0 - 0.12, y0 - 0.12], color=c, lw=0.6, ls=(0, (2, 1.5)))
ax.text(0.98, 0.83, "Gains with age", fontsize=6, ha="right", va="center")
ax.text(0.02, 0.83, "Loses with age", fontsize=6, ha="left", va="center")
ax.text(0.25, 0.38, "reads younger", fontsize=6, ha="center", va="top")
ax.text(0.85, 0.34, "reads older", fontsize=6, ha="center", va="top")
ax.set_xlim(0, 1)
ax.set_ylim(0.15, 0.9)
ax.set_xticks([])
ax.set_yticks([])
ax.set_xlabel("Age")
ax.set_ylabel("Methylation")
style_axes(ax)
ax.text(0.5, 0.96, "Same loss of methylation", transform=ax.transAxes, ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-6)

# ---------------- C: clock deltas ----------------
ax = mm_axes(fig, 14, 12, 92, 46)
cats = [("ON", None, "Factor\non"), ("OFF", 10, "Day 10"), ("OFF", 13, "Day 13"), ("OFF", 15, "Day 15"),
        ("OFF", 17, "Day 17"), ("FAILED", None, "Failed")]
rng = np.random.default_rng(4)
for i, (g, d, _) in enumerate(cats):
    sub = cd[(cd.grp == g) & ((cd.day == d) if d else True)]
    for k, (col, c, dx) in enumerate((("d_hyper", C_HYPER, -0.18), ("d_hypo", C_HYPO, 0.18))):
        v = sub[col].to_numpy()
        jit = rng.uniform(-0.07, 0.07, len(v))
        ax.scatter(i + dx + jit, v, s=7, color=c, lw=0, alpha=0.85, zorder=3)
        ax.plot([i + dx - 0.13, i + dx + 0.13], [v.mean(), v.mean()], color=PAL["ink"], lw=0.9, zorder=4)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
ax.axvspan(0.5, 4.5, color=PAL["faint"], lw=0, zorder=0)
ax.text(2.5, 21.5, "Transiently reprogrammed, after withdrawal", ha="center", va="center", fontsize=6)
ax.set_xticks(range(len(cats)))
ax.set_xticklabels([c[2] for c in cats], fontsize=6, linespacing=1.0)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.5, len(cats) - 0.5)
ax.set_ylim(-38, 24)
ax.set_ylabel("Clock age minus controls (years)")
h = [Line2D([], [], marker="o", color=C_HYPER, lw=0, ms=3, label="Hypermethylation clock"),
     Line2D([], [], marker="o", color=C_HYPO, lw=0, ms=3, label="Hypomethylation clock")]
ax.legend(handles=h, loc="lower left", fontsize=6, borderaxespad=0.2)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-12)

# ---------------- D: both CpG sets lose methylation ----------------
ax = mm_axes(fig, 124, 12, 44, 46)
for _, r in sh.iterrows():
    o = (r.day - 13.5) * 0.03
    ax.plot([o, 1 + o], [r.median_change_age_hyper, r.median_change_age_hypo], color=PAL["light"], lw=0.6, zorder=1)
for k, (col, c) in enumerate((("median_change_age_hyper", C_HYPER), ("median_change_age_hypo", C_HYPO))):
    for d, mk in ((10, "o"), (13, "s"), (15, "^"), (17, "D")):
        v = sh.loc[sh.day == d, col]
        ax.scatter(np.full(len(v), k) + (d - 13.5) * 0.03, v, s=9, marker=mk, color=c, lw=0, zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Age-gain\nCpGs", "Age-loss\nCpGs"], linespacing=1.0)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.5, 1.5)
ax.set_ylabel("Median methylation change\nvs controls (beta)", linespacing=1.0)
h = [Line2D([], [], marker=mk, color=PAL["ink2"], lw=0, ms=3, label=f"Day {d}")
     for d, mk in ((10, "o"), (13, "s"), (15, "^"), (17, "D"))]
ax.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=6, ncol=4, borderaxespad=0.1,
          columnspacing=0.5, handletextpad=0.2)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-14)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig1.png")
print("wrote", out)
