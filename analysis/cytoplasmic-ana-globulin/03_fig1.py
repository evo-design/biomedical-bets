#!/usr/bin/env python3
"""Figure 1: cytoplasmic HEp-2 staining, serum globulin, and the two public tests of the 1999-2004 sera.
Reads numbers.json only; writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import Circle
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

SLUG = HERE.name
N = json.load(open(HERE / "numbers.json"))
C_E, C_L = PAL["blue"], PAL["magenta"]          # 1999-2004 and 2011-12 (newer test)
C_OLD = PAL["ink2"]                               # earlier test
C_GROUP = {"neither": PAL["mid"], "earlier only": PAL["ink2"], "newer only": PAL["blue"], "both": PAL["violet"]}

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: overlap of the two tests' cytoplasmic calls
ax = mm_axes(fig, 3, 52, 50, 46)
ax.set_xlim(0, 50)
ax.set_ylim(0, 46)
ax.set_aspect("equal")
ax.axis("off")
P = N["paired"]
n_old, n_new, n_both = P["n_earlier_call"], P["n_newer_call"], P["n_both_calls"]
r1 = 11.0
r2 = r1 * np.sqrt(n_new / n_old)


def lens(d, a, b):
    """Area shared by circles of radii a and b whose centres are d apart."""
    if d >= a + b:
        return 0.0
    if d <= abs(a - b):
        return np.pi * min(a, b) ** 2
    t1 = a * a * np.arccos((d * d + a * a - b * b) / (2 * d * a))
    t2 = b * b * np.arccos((d * d + b * b - a * a) / (2 * d * b))
    t3 = 0.5 * np.sqrt((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b))
    return t1 + t2 - t3


target = np.pi * r1 * r1 * n_both / n_old       # areas proportional to counts
d = brentq(lambda x: lens(x, r1, r2) - target, abs(r1 - r2) + 1e-6, r1 + r2 - 1e-6)
cx1, cy = 25 - d / 2, 25
cx2 = 25 + d / 2
ax.add_patch(Circle((cx1, cy), r1, facecolor=PAL["light"], edgecolor=C_OLD, lw=0.8, alpha=0.9))
ax.add_patch(Circle((cx2, cy), r2, facecolor=PAL["blue_light"], edgecolor=C_E, lw=0.8, alpha=0.6))
ax.text(cx1 - r1 / 2.2, cy, f"{n_old - n_both}", ha="center", va="center", fontsize=7)
ax.text((cx1 + r1 + cx2 - r2) / 2, cy, f"{n_both}", ha="center", va="center", fontsize=7)
ax.text(cx2 + r2 / 2.2, cy, f"{n_new - n_both}", ha="center", va="center", fontsize=7)
ax.text(cx1 - 2, cy + r1 + 2.0, "Earlier test\n(3+ or 4+)", ha="center", va="bottom", fontsize=6)
ax.text(cx2 + 2, cy + r2 + 2.0, "Newer test\n(any grade)", ha="center", va="bottom", fontsize=6)
ax.text(25, 5.5, f"Same {P['n_both_tests']:,} sera, 1999–2004\n{P['n_neither']:,} called by neither",
        ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0.5, dy_mm=-0.5)

# ------------------------------------------------------------------ B: adjusted globulin differences (forest)
ax = mm_axes(fig, 92, 55, 75, 44)
style_axes(ax)
M = N["models"]
rows = [
    ("Cytoplasmic call, newer test", "cyt", "new"),
    ("  without nuclear staining", "cyt_no_nuclear", "new"),
    ("  faint (1+) vs none", "faint_vs_none", "new"),
    ("  globulin below 4 g/dL", "cyt_glob_below4", "new"),
    ("  albumin as outcome", "albumin", "new"),
    ("Nuclear-only staining", "nuclear_only", "new"),
    ("Earlier call (3+ or 4+)", "call", "old"),
    ("Earlier grade 2+ or more", "ge2", "old"),
    ("Earlier grade, per step", "per_grade", "old"),
    ("Newer only vs earlier only", "newer_only_vs_earlier_only", "old"),
]
ys = np.arange(len(rows))[::-1].astype(float)
ys[6:] -= 0.6                                       # gap before the earlier-test block
for (lab, key, kind), y in zip(rows, ys):
    if kind == "new":
        for wave, col, dy in (("early", C_E, 0.17), ("late", C_L, -0.17)):
            r = M[wave][key]
            ax.plot([r["lo_raw"], r["hi_raw"]], [y + dy] * 2, color=col, lw=0.8, solid_capstyle="butt")
            ax.plot(r["beta_raw"], y + dy, "o", ms=3.2, color=col, mec="white", mew=0.4, zorder=3)
    else:
        r = M["earlier_test"][key]
        ax.plot([r["lo_raw"], r["hi_raw"]], [y] * 2, color=C_OLD, lw=0.8, solid_capstyle="butt")
        ax.plot(r["beta_raw"], y, "s", ms=3.0, color=C_OLD, mec="white", mew=0.4, zorder=3)
ax.axvline(0, color=PAL["ink"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows], ha="left")
ax.tick_params(axis="y", length=0, pad=60)
ax.set_ylim(ys.min() - 0.6, ys.max() + 0.6)
ax.set_xlim(-0.2, 0.6)
ax.set_xticks([-0.2, 0, 0.2, 0.4, 0.6])
ax.set_xlabel("Adjusted difference (g/dL)")
ax.spines["left"].set_visible(False)
h1, = ax.plot([], [], "o", ms=3.2, color=C_E, label="1999–2004")
h2, = ax.plot([], [], "o", ms=3.2, color=C_L, label="2011–2012")
h3, = ax.plot([], [], "s", ms=3.0, color=C_OLD, label="Earlier test")
ax.legend(handles=[h1, h2, h3], loc="lower right", bbox_to_anchor=(1.02, 0.14), handletextpad=0.2)
panel_letter(fig, ax, "B", dx_mm=-30, dy_mm=-1)

# ------------------------------------------------------------------ C: prevalence of the newer call by globulin band
ax = mm_axes(fig, 12, 12, 32, 30)
style_axes(ax)
labels = ["<2.5", "2.5-3.0", "3.0-3.5", "3.5-4.0", ">=4.0"]
ticks = ["<2.5", "2.5–3", "3–3.5", "3.5–4", "≥4"]
x = np.arange(len(labels))
for wave, col, dx, lab in (("early", C_E, -0.08, "1999–2004"), ("late", C_L, 0.08, "2011–2012")):
    b = N[wave]["bands"]
    p = np.array([100 * b[k]["prev"] for k in labels])
    lo = np.array([100 * b[k]["lo"] for k in labels])
    hi = np.array([100 * b[k]["hi"] for k in labels])
    ax.vlines(x + dx, lo, hi, color=col, lw=0.6)
    ax.plot(x + dx, p, "-o", color=col, ms=2.8, lw=0.8, mec="white", mew=0.4, label=lab)
ax.set_xticks(x)
ax.set_xticklabels(ticks)
ax.set_xlabel("Serum globulin (g/dL)")
ax.set_ylabel("Cytoplasmic call, newer test (%)")
ax.set_ylim(0, 30)
ax.legend(loc="upper left", handletextpad=0.3)
panel_letter(fig, ax, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: mean globulin by cytoplasm grade in each test
ax = mm_axes(fig, 58, 12, 34, 30)
style_axes(ax)
G = N["grades"]
old = [g for g in G if g["test"] == "earlier"]
new = [g for g in G if g["test"] == "newer"]
xo = np.arange(5)
xn = np.arange(3) + 6
for xs, gs, col, mk in ((xo, old, C_OLD, "s"), (xn, new, C_E, "o")):
    ax.vlines(xs, [g["lo"] for g in gs], [g["hi"] for g in gs], color=col, lw=0.6)
    ax.plot(xs, [g["mean_raw"] for g in gs], "-" + mk, color=col, ms=2.8, lw=0.8, mec="white", mew=0.4)
ax.set_xticks(list(xo) + list(xn))
ax.set_xticklabels(["0", "1", "2", "3", "4", "0", "1", "2–4"])
ax.set_xlim(-0.6, 8.6)
ax.set_ylim(2.6, 3.7)
ax.set_ylabel("Mean globulin (g/dL)")
ax.text(2, 2.66, "Earlier test", ha="center", va="bottom", fontsize=6)
ax.text(7, 2.66, "Newer test", ha="center", va="bottom", fontsize=6)
ax.set_xlabel("Cytoplasm grade, 1999–2004 sera")
panel_letter(fig, ax, "D", dx_mm=-10)

# ------------------------------------------------------------------ E, F: the four call groups
order = ["neither", "earlier only", "newer only", "both"]
names = ["Neither", "Earlier only", "Newer only", "Both"]
yy = np.arange(4)[::-1]
grp = P["groups"]
ax = mm_axes(fig, 120, 12, 22, 30)
style_axes(ax)
for g, y in zip(order, yy):
    r = grp[g]
    ax.plot([r["globulin_lo"], r["globulin_hi"]], [y, y], color=C_GROUP[g], lw=0.8)
    ax.plot(r["globulin_mean_raw"], y, "o", ms=3.4, color=C_GROUP[g], mec="white", mew=0.4, zorder=3)
ax.axvline(grp["neither"]["globulin_mean_raw"], color=PAL["ink"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(yy)
ax.set_yticklabels(names)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, 3.6)
ax.set_xlim(2.8, 3.7)
ax.set_xticks([2.8, 3.2, 3.6])
ax.set_xlabel("Mean globulin (g/dL)")
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "E", dx_mm=-17)

ax = mm_axes(fig, 147, 12, 21, 30)
style_axes(ax)
for g, y in zip(order, yy):
    r = grp[g]
    ax.plot([100 * r["ip_lo"], 100 * r["ip_hi"]], [y, y], color=C_GROUP[g], lw=0.8)
    ax.plot(100 * r["ip_frac"], y, "o", ms=3.4, color=C_GROUP[g], mec="white", mew=0.4, zorder=3)
ax.set_yticks(yy)
ax.set_yticklabels([])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, 3.6)
ax.set_xlim(0, 50)
ax.set_xlabel("Specific antibody (%)")
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "F", dx_mm=-3)

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
