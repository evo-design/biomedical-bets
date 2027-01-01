"""Figure 1: in three muscle cohorts metformin did not raise INSR exon 11 inclusion, although clinical exposure is
micromolar and the effective cell doses are millimolar.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import numpy as np

from common import AN, REPO, SLUG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
N = json.load(open(AN / "numbers.json"))
mi, ma, gs, ex = N["miles"], N["masters"], N["gse224900"], N["exposure"]
HIT, ADI = PAL["magenta"], PAL["sage"]  # (A) muscle, adipose
CLIN, CELL = PAL["violet"], PAL["ink2"]  # (B) in vivo plasma levels, cell concentrations (grey, like the cell line in A)


def e(d):
    return d["est"], d["lo"], d["hi"]


m1 = ma["INSR_ex11_raw_den20"]
g1 = gs["wk2_den10"]
rows = [  # label, (est, lo, hi), filled (primary test) or open (exploratory, sensitivity, secondary), colour
    ("MILES muscle, primary test", e(mi["INSR_ex11_muscle_all"]), True, HIT),
    ("MILES muscle, library filter", e(mi["INSR_ex11_muscle_library_filter"]), False, HIT),
    ("MILES muscle, run filter", e(mi["INSR_ex11_muscle_run_filter"]), False, HIT),
    ("MASTERS muscle, primary test", e(m1), True, HIT),
    ("MASTERS muscle, distinct read sequences", e(ma["INSR_ex11_uniq_seq_den20"]), False, HIT),
    ("GSE224900 muscle, primary test", e(g1), True, HIT),
    ("GSE224900 muscle, after bed rest", e(gs["post_den10"]), False, HIT),
    ("MILES adipose, secondary tissue", e(mi["INSR_ex11_adipose_all"]), False, ADI),
]

fig = new_figure(109)
ax = mm_axes(fig, 62, 47, 106, 55)
style_axes(ax)
ny = len(rows)
for i, (lab, (est, lo, hi), filled, col) in enumerate(rows):
    y = ny - 1 - i
    ax.plot([lo, hi], [y, y], color=col, lw=1.1, solid_capstyle="butt")
    ax.plot([est], [y], "o", ms=4.2, mfc=col if filled else "white", mec=col, mew=1.0, zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.7, zorder=0)
for v, name, side in ((ex["assumed_shift"], "threshold\n+0.10", "right"), (ex["cells_shift_25mm"], "cells,\n25 mM\n+0.16", "left")):
    ax.axvline(v, color=PAL["ink2"], lw=0.9, ls=(0, (6, 4)), zorder=1)
    ax.annotate(name, (v, 1.0), xycoords=("data", "axes fraction"), xytext=(-2 if side == "right" else 2, 0),
                textcoords="offset points", ha=side, va="top", fontsize=6)
ax.set_yticks(range(ny))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.set_ylim(-0.6, ny - 0.4)
ax.set_xlim(-0.33, 0.25)
ax.set_xticks([-0.3, -0.2, -0.1, 0, 0.1, 0.2])
ax.set_xticklabels(["\u22120.3", "\u22120.2", "\u22120.1", "0", "+0.1", "+0.2"])
ax.set_xlabel(f"Change in {gene('INSR')} exon 11 inclusion (PSI), metformin minus control (95% CI)")
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "A", dx_mm=-60)

lab_lo, lab_hi = ex["label_peak_um_range"]
expo = [
    ("Label, extended-release peak plasma (500\u20132,000 mg)", lab_lo, lab_hi, CLIN),
    ("MILES, plasma 165 min after a dose", ex["miles_plasma_um"][0], ex["miles_plasma_um"][1], CLIN),
    ("SCA8 mice with partial splicing rescue", ex["sca8_mouse_um"], ex["sca8_mouse_um"], CLIN),
    ("Cells, \u2018slight effect\u2019 (10 mM)", ex["cells_mm"][0] * 1000, ex["cells_mm"][0] * 1000, CELL),
    (f"Cells, {gene('INSR')} exon 11 18% to 34% (25 mM)", ex["cells_mm"][1] * 1000, ex["cells_mm"][1] * 1000, CELL),
]
bx = mm_axes(fig, 62, 9, 106, 22)
style_axes(bx)
for j, (lab, lo, hi, col) in enumerate(expo):
    y = len(expo) - 1 - j
    if hi > lo:
        bx.plot([lo, hi], [y, y], color=col, lw=2.2, solid_capstyle="butt")
    else:
        bx.plot([lo], [y], "o", ms=4.2, color=col)
bx.set_xscale("log")
bx.set_xlim(1, 1e5)
bx.set_xticks([1, 10, 100, 1000, 1e4, 1e5])
bx.set_xticklabels(["1 \u00b5M", "10 \u00b5M", "100 \u00b5M", "1 mM", "10 mM", "100 mM"])
bx.minorticks_off()
bx.set_yticks(range(len(expo)))
bx.set_yticklabels([x[0] for x in expo][::-1])
bx.set_ylim(-0.6, len(expo) - 0.4)
bx.tick_params(axis="y", length=0)
bx.set_xlabel("Metformin concentration (log scale)")
panel_letter(fig, bx, "B", dx_mm=-60)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
