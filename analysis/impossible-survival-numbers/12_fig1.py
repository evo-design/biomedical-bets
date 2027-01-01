#!/usr/bin/env python3
"""Figure 1: the arithmetic and its behavior on simulated output.

(A) Attainable Kaplan-Meier values for groups of 2 to 12, with the zones below 100/N and above 100(N-1)/N.
(B) CheckMate 066 (NCT01721772): overall survival rates of outcome measure 9 and progression-free survival rates of
    outcome measure 3, by arm.
(C) Share of planted errors flagged in simulated trials, by error type and size of the affected arm.

Inputs: results/cases.json, results/sim_planted.tsv. Outputs: figures/fig1.png and fig1.pdf, and a copy of the PNG in
site/assets/figures/<slug>/.
"""
import csv
import json
import math
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, SEQ_BLUE, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

from common import A, RES, km_support  # noqa: E402

Z = 1.959964
ERR_LABEL = [("digit_typo", "One digit changed"), ("rows_swapped", "Two rows swapped"),
             ("limit_swap", "Limits swapped"), ("narrow_ci_x2", "Interval from SE/2"),
             ("narrow_ci_x4", "Interval from SE/4"), ("ci_level_90_as_95", "90% interval labeled 95%"),
             ("pct_as_prop", "Proportions under % unit"), ("prop_as_pct", "% under proportion unit"),
             ("hr_narrow_x2", "HR interval from SE/2"), ("hr_narrow_x4", "HR interval from SE/4"),
             ("copy_arm", "Copied to the other arm*"), ("copy_endpoint", "Copied to the other endpoint*"),
             ("n_smaller", r"Printed N 1 to $\lceil N/10 \rceil$ too small")]
SITE = Path(__file__).resolve().parents[2] / "site" / "assets" / "figures" / A.name
BUCKETS = ["2-10", "11-25", "26-100", "101-500"]
BUCKET_COL = [SEQ_BLUE[1], SEQ_BLUE[3], SEQ_BLUE[5], SEQ_BLUE[6]]


def wilson(k, n):
    p = k / n
    c = (p + Z * Z / (2 * n)) / (1 + Z * Z / n)
    h = Z / (1 + Z * Z / n) * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n))
    return c - h, c + h


def main():
    cases = json.load(open(RES / "cases.json"))
    planted = list(csv.DictReader(open(RES / "sim_planted.tsv"), delimiter="\t"))
    fig = new_figure(height_mm=70)

    # A: attainable values
    ax = mm_axes(fig, 11, 10, 38, 52)
    style_axes(ax)
    for n in range(2, 13):
        lo, hi = 100 / n, 100 * (n - 1) / n
        ax.add_patch(plt_rect(n - 0.38, 0, 0.76, lo))
        ax.add_patch(plt_rect(n - 0.38, hi, 0.76, 100 - hi))
        v = [x * 100 for x in km_support(n)] + [0.0]
        ax.scatter([n] * len(v), v, s=2.2, color=PAL["blue_dark"], linewidths=0, zorder=3)
    ax.set_xlim(1.4, 12.6)
    ax.set_ylim(-3, 103)
    ax.set_xticks(range(2, 13))
    ax.set_xlabel("Patients in the group (N)")
    ax.set_ylabel("Attainable Kaplan–Meier estimate (%)")
    panel_letter(fig, ax, "A", dx_mm=-9)

    # B: CheckMate 066
    ax = mm_axes(fig, 61, 10, 37, 52)
    style_axes(ax)
    cm = cases["checkmate066"]
    ax.axvspan(5, 13, color=PAL["faint"], lw=0, zorder=0)
    for g, col, name in (("OG000", PAL["blue"], "Nivolumab"), ("OG001", PAL["magenta"], "Dacarbazine")):
        ext = sorted((int(k.split()[0]), float(v[0])) for k, v in cm["os_extended"].items() if k.endswith(g))
        pfs = sorted((int(k.split()[1]), float(v[0])) for k, v in cm["pfs"].items() if k.endswith(g))
        ax.plot([t for t, _ in ext], [v for _, v in ext], color=col, lw=1.0, marker="o", ms=2.6, label=f"{name}, OS")
        ax.plot([t for t, _ in pfs], [v for _, v in pfs], color=col, lw=0.8, ls=(0, (2.5, 1.5)), label=f"{name}, PFS")
        os6 = sorted((int(k.split()[1]), float(v[0])) for k, v in cm["os"].items() if k.endswith(g))
        ax.scatter([t for t, _ in os6], [v for _, v in os6], s=9, facecolor="white", edgecolor=col, lw=0.8, zorder=4,
                   label=f"{name}, OS (measure 6)")
    ax.set_xlim(0, 88)
    ax.set_ylim(0, 100)
    ax.set_xticks([0, 12, 24, 36, 48, 60, 72, 84])
    ax.set_xlabel("Months")
    ax.set_ylabel("Printed rate (%)")
    ax.legend(loc="upper right", ncol=1, fontsize=5, frameon=False, bbox_to_anchor=(1.06, 1.05))
    panel_letter(fig, ax, "B", dx_mm=-9)

    # C: planted errors
    ax = mm_axes(fig, 135, 10, 34, 46)
    style_axes(ax)
    rows = {(r["error"], r["arm_size"]): r for r in planted}
    ys = list(range(len(ERR_LABEL)))[::-1]
    for y, (err, lab) in zip(ys, ERR_LABEL):
        for j, b in enumerate(BUCKETS):
            r = rows[(err, b)]
            n = int(r["planted"])
            k = int(r["detected_impossible_or_inconsistent"] if err.startswith("copy") else r["detected_impossible"])
            lo, hi = wilson(k, n)
            yy = y + (1.5 - j) * 0.17
            ax.plot([lo, hi], [yy, yy], color=BUCKET_COL[j], lw=0.6)
            ax.scatter([k / n], [yy], s=6, color=BUCKET_COL[j], linewidths=0, zorder=3,
                       label=(b.replace("-", "–") if y == ys[0] else None))
    ax.set_yticks(ys)
    ax.set_yticklabels([lab for _, lab in ERR_LABEL])
    ax.set_xlim(-0.03, 1.03)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "50", "100"])
    ax.set_ylim(-0.6, len(ERR_LABEL) - 0.4)
    ax.set_xlabel("Flagged (%)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.1, 1.0), ncol=2, fontsize=5.5, frameon=False, handletextpad=0.1,
              columnspacing=0.8, title="Patients in the affected arm", title_fontsize=5.5)
    panel_letter(fig, ax, "C", dx_mm=-36, dy_mm=7.5)
    audit_text(fig)
    save(fig, str(A / "figures" / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(A / "figures" / "fig1.png", SITE / "fig1.png")


def plt_rect(x, y, w, h):
    from matplotlib.patches import Rectangle
    return Rectangle((x, y), w, h, color=PAL["light"], lw=0, zorder=1)


if __name__ == "__main__":
    main()
