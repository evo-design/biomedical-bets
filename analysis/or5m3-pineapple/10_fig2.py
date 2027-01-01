"""Figure 2: what separates the two OR5M3 sub-haplotypes, and what favors OR5M3 over its neighbors."""
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())
fig = new_figure(height_mm=62)
O = N["odors"]
order = ["pineapple", "coffee", "rose", "lemon", "leather", "orange", "cinnamon", "banana", "peppermint", "fish",
         "cloves", "liquorice", "SCORE"]
label = {o: {"SCORE": "total score", "liquorice": "licorice"}.get(o, o) for o in order}

# ---------------- A: z of the lead, 84F, and 3S across the 12 odors and the total score
ax = mm_axes(fig, 17, 9, 34, 48)
style_axes(ax)
y = np.arange(len(order))[::-1]
for k, (key, m, c, dy) in enumerate([("z_lead", "o", PAL["ink2"], 0.22), ("z_84F", "o", PAL["blue"], 0.0),
                                     ("z_3S", "o", PAL["magenta"], -0.22)]):
    ax.plot([O[o][key] for o in order], y + dy, marker=m, ms=2.6, mfc=c, mec="none", ls="none", zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
for v in (-1.96, 1.96):
    ax.axvline(v, color=PAL["light"], lw=0.4, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(y, [label[o] for o in order], fontsize=5.5)
ax.set_ylim(-0.6, len(order) - 0.4); ax.set_xlim(-12.5, 3)
ax.set_xlabel("Identification z")
leg = [Line2D([], [], marker="o", ls="none", ms=2.6, mfc=c, mec="none", label=l)
       for l, c in [("lead", PAL["ink2"]), ("84F", PAL["blue"]), ("3S", PAL["magenta"])]]
ax.legend(handles=leg, loc="lower left", fontsize=5.5, borderaxespad=0.1)
panel_letter(fig, ax, "A", dx_mm=-15)

# ---------------- B: 3S conditional on the lead (effects carried by sub-haplotype B beyond the shared one)
ax = mm_axes(fig, 72, 9, 26, 48)
style_axes(ax)
rowsB = [("pineapple ID", O["pineapple"]["z_3S_given_lead"]), ("coffee ID", O["coffee"]["z_3S_given_lead"]),
         ("rose ID", O["rose"]["z_3S_given_lead"]), ("total score", O["SCORE"]["z_3S_given_lead"]),
         ("strawberry liking", N["strawberry"]["3S_given_lead_z"])]
for j, (lab, v) in enumerate(rowsB):
    yy = len(rowsB) - 1 - j
    ax.barh(yy, v, 0.6, color=PAL["magenta_light"] if abs(v) < 1.96 else PAL["magenta"])
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(rowsB))[::-1], [r[0] for r in rowsB], fontsize=5.5)
ax.set_xlim(-5, 1); ax.set_xticks([-4, -2, 0])
ax.set_xlabel("3S z given the lead")
panel_letter(fig, ax, "B", dx_mm=-20)

# ---------------- C: UK Biobank coffee intake, observed and predicted z of 3S
ax = mm_axes(fig, 118, 9, 20, 48)
style_axes(ax)
C, CM = N["coffee"], N["coffee_models"]
rowsC = [("lead", C["lead"], "obs"), ("84F", C["84F"], "obs"), ("3S", C["3S"], "obs"),
         ("3S, 84F + 3S model", CM["pred_3S_union"], "pred"), ("3S, 84F-only model", CM["pred_3S_84F_only"], "pred")]
for j, (lab, v, kind) in enumerate(rowsC):
    yy = len(rowsC) - 1 - j
    ax.plot([0, v], [yy, yy], color=PAL["light"], lw=1.0, zorder=1)
    if kind == "obs":
        ax.plot([v], [yy], marker="o", ms=3.6, mfc=PAL["sage"], mec=INK, mew=0.3, ls="none", zorder=3)
    else:
        ax.plot([v], [yy], marker="D", ms=3.2, mfc="white", mec=INK, mew=0.5, ls="none", zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_yticks(range(len(rowsC))[::-1], [r[0] for r in rowsC], fontsize=5.5)
ax.set_ylim(-0.6, len(rowsC) - 0.4); ax.set_xlim(-6, 1.5)
ax.set_xlabel("Coffee intake z")
panel_letter(fig, ax, "C", dx_mm=-19)

# ---------------- D: added chi-square when the OR5M3 pair joins a neighbor pair, and the reverse
ax = mm_axes(fig, 146, 9, 23, 48)
style_axes(ax)
M = N["models"]
vals = [("pineapple ID", M["pineapple: add [OR5M3 84F + 3S] to [OR5M10 I313T + fs116]"]["chi2_2dp"],
         M["pineapple: add [OR5M10 I313T + fs116] to [OR5M3 84F + 3S]"]["chi2_2dp"]),
        ("coffee intake", CM["delta_add_OR5M3_to_OR5M10_pair"], CM["delta_add_OR5M10_pair_to_OR5M3"])]
x = np.array([0, 1])
ax.bar(x[0] - 0.2, vals[0][1], 0.38, color=PAL["blue"])
ax.bar(x[0] + 0.2, vals[0][2], 0.38, color=PAL["mid2"])
ax.bar(x[1] - 0.2, vals[1][1], 0.38, color=PAL["blue"])
ax.bar(x[1] + 0.2, vals[1][2], 0.38, color=PAL["mid2"])
ax.set_xticks(x, ["pineapple\nID", "coffee\nintake"], fontsize=5.5)
ax.set_ylabel("Added χ² (2 df)")
ax.set_ylim(0, 16)
leg = [Line2D([], [], marker="s", ls="none", ms=3.5, mfc=PAL["blue"], mec="none", label=r"$\mathcal{OR5M3}$ pair added"),
       Line2D([], [], marker="s", ls="none", ms=3.5, mfc=PAL["mid2"], mec="none", label=r"$\mathcal{OR5M10}$ pair added")]
ax.legend(handles=leg, loc="upper right", fontsize=5.5, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "or5m3-pineapple"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
