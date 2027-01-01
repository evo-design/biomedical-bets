"""Figure 1: what happens to the partner of a ClinVar submission that leaves uncertain significance.
Reads numbers.json; writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys

import numpy as np
from matplotlib.patches import FancyBboxPatch

from common import A

REPO = A.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

N = json.load(open(A / "numbers.json"))
CP, CB = PAL["magenta"], PAL["blue"]
C_FOL, C_STILL, C_UNAV, C_OPP = PAL["sage"], PAL["light"], PAL["mid"], PAL["red"]

fig = new_figure(height_mm=98)
top_y, bot_y, h = 58, 8, 32

# (A) schematic of one trajectory
ax = mm_axes(fig, 2, top_y - 3, 62, h + 7)
ax.set_xlim(0, 10)
ax.set_ylim(0, 6.6)
ax.axis("off")
X1, X2, X3 = 2.05, 4.65, 7.25
for x, lab in ((X1, "First release"), (X2, "Middle release"), (X3, "End release")):
    ax.text(x, 6.5, lab, ha="center", va="top", fontsize=6)


def box(x, y, text, fc):
    ax.add_patch(FancyBboxPatch((x - 0.95, y - 0.38), 1.9, 0.76, boxstyle="round,pad=0.02,rounding_size=0.2",
                                facecolor=fc, edgecolor="none"))
    ax.text(x, y, text, ha="center", va="center", fontsize=5.5)


def arrow(x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=PAL["ink2"], lw=0.5, mutation_scale=5, shrinkA=0, shrinkB=0))


ax.text(0.0, 4.75, "Lab 1", ha="left", va="center", fontsize=6)
ax.text(0.0, 3.35, "Lab 2", ha="left", va="center", fontsize=6)
box(X1, 4.75, "Uncertain", PAL["light"])
box(X1, 3.35, "Uncertain", PAL["light"])
box(X2, 4.75, "Pathogenic", PAL["magenta_light"])
box(X2, 3.35, "Uncertain", PAL["light"])
ends = [(5.05, "Pathogenic", PAL["magenta_light"], "Follows"), (3.85, "Uncertain", PAL["light"], "Stays"),
        (2.65, "Benign", PAL["blue_light"], "Opposite")]
for y, t, fc, lab in ends:
    box(X3, y, t, fc)
    arrow(X2 + 1.0, 3.35, X3 - 1.0, y)
    ax.text(X3 + 1.1, y, lab, ha="left", va="center", fontsize=5.5)
for y in (4.75, 3.35):
    arrow(X1 + 1.0, y, X2 - 1.0, y)
ax.text(X1, 2.25, "Aggregate\nuncertain", ha="center", va="center", fontsize=5.5)
ax.text(X2, 2.25, "Aggregate\nconflicting", ha="center", va="center", fontsize=5.5)
ax.text(4.65, 0.9, "Or the mirror image, with lab 1 moving to benign", ha="center", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=0.5)

# (B) partner outcomes by the first mover's direction, as shares
ax = mm_axes(fig, 86, top_y, 32, h)
style_axes(ax)
rows = [("Pathogenic", N["lead_P_total"], N["followed_P"], N["opposite_P"]),
        ("Benign", N["lead_B_total"], N["followed_B"], N["opposite_B"])]
early_late = {"Pathogenic": ("P",), "Benign": ("B",)}
y = np.array([1, 0])
for yy, (lab, tot, fol, opp) in zip(y, rows):
    segs = [(fol, C_FOL), (opp, C_OPP)]   # followed, then opposite; the rest is still uncertain or unavailable
    left = 0
    for v, c in segs:
        ax.barh(yy, 100 * v / tot, left=left, height=0.55, color=c, lw=0)
        left += 100 * v / tot
    ax.barh(yy, 100 - left, left=left, height=0.55, color=C_STILL, lw=0)
    ax.text(100 * (fol + opp) / tot + 2, yy, f"{fol} of {tot:,}", fontsize=5.5, ha="left", va="center")
ax.set_yticks(y)
ax.set_yticklabels(["First mover to\npathogenic", "First mover to\nbenign"])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 100)
ax.set_ylim(-0.45, 1.9)
ax.set_xlabel("Partners (%)")
ax.barh([0], [0], color=C_FOL, label="Followed")
if N["opposite_P"] + N["opposite_B"]:
    ax.barh([0], [0], color=C_OPP, label="Opposite")
ax.barh([0], [0], color=C_STILL, label="Still uncertain or unavailable")
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.08), fontsize=5.5, ncol=1)
panel_letter(fig, ax, "B", dx_mm=-17)

# (C) direction of moves: share going to pathogenic
ax = mm_axes(fig, 135, top_y, 33, h)
style_axes(ax, grid=True)
# partner moves to pathogenic: followed after a first move to pathogenic, opposite after a first move to benign
mv_P, n_P = N["followed_P"], N["followed_P"] + N["opposite_P"]
mv_B, n_B = N["opposite_B"], N["followed_B"] + N["opposite_B"]
bars = [("Controls\n2020–25", N["control_P_share"]["early"], PAL["mid"]),
        ("Controls\n2022–26", N["control_P_share"]["late"], PAL["mid"]),
        ("After\npathogenic", 100 * mv_P / n_P, CP),
        ("After\nbenign", 100 * mv_B / n_B, CB)]
x = np.arange(len(bars))
for i, (lab, v, c) in enumerate(bars):
    ax.bar(i, v, 0.62, color=c, lw=0, zorder=2)
labs = [f"{N['control_P_share']['early']:.1f}%", f"{N['control_P_share']['late']:.1f}%",
        f"{mv_P}/{n_P}", f"{mv_B}/{n_B}"]
for i, (b, t) in enumerate(zip(bars, labs)):
    ax.text(i, b[1] + 2.5, t, ha="center", va="bottom", fontsize=5.5)
ax.set_xticks(x)
ax.set_xticklabels([b[0] for b in bars], fontsize=5)
ax.tick_params(axis="x", length=0)
ax.set_ylim(0, 112)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel("Moves to pathogenic (%)")
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) move rate in the first mover's direction against matched controls
ax = mm_axes(fig, 16, bot_y + 3, 46, h - 3)
style_axes(ax)
items = [("2020–25", "early_P"), ("2022–26", "late_P"), ("2020–25", "early_B"), ("2022–26", "late_B")]
for i, (lab, k) in enumerate(items):
    m = N["matched"][k]
    c = CP if k.endswith("P") else CB
    ax.plot([i, i], [m["control_pct"], m["case_pct"]], color=PAL["light"], lw=1.0, zorder=1)
    ax.scatter([i], [m["case_pct"]], s=16, color=c, lw=0, zorder=3)
    ax.scatter([i], [m["control_pct"]], s=16, facecolor="white", edgecolor=c, lw=0.8, zorder=3)
ax.set_yscale("log")
ax.set_ylim(0.2, 40)
ax.set_yticks([0.3, 1, 3, 10, 30])
ax.set_yticklabels(["0.3", "1", "3", "10", "30"])
ax.set_xticks(range(len(items)))
ax.set_xticklabels([i[0] for i in items], fontsize=5.5)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.5, len(items) - 0.5)
ax.text(0.5, -0.13, "To pathogenic", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.text(2.5, -0.13, "To benign", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.set_ylabel("Moves in that direction (%)")
ax.scatter([], [], s=14, color=PAL["ink2"], lw=0, label="After a first move")
ax.scatter([], [], s=14, facecolor="white", edgecolor=PAL["ink2"], lw=0.8, label="Matched pairs, both uncertain")
ax.legend(loc="upper right", fontsize=5.5, bbox_to_anchor=(1.03, 1.06))
panel_letter(fig, ax, "D", dx_mm=-12)

# (E) broader test: share of later moves in the existing direction, with and without the corporate group
ax = mm_axes(fig, 84, bot_y + 3, 34, h - 3)
style_axes(ax, grid=True)
pts = [("2022–2025", "y2022_2025"), ("2025–2026", "y2025_2026")]
for i, (lab, k) in enumerate(pts):
    b = N["broad"][k]
    for dx, v, ci, c, fc in ((-0.13, b["same_pct"], b["same_ci"], PAL["violet"], PAL["violet"]),
                             (0.13, b["excl_same_pct"], b["excl_ci"], PAL["violet"], "white")):
        ax.plot([i + dx, i + dx], ci, color=c, lw=0.8, zorder=2)
        ax.scatter([i + dx], [v], s=16, facecolor=fc, edgecolor=c, lw=0.8, zorder=3)
ax.set_xticks(range(len(pts)))
ax.set_xticklabels([p[0] for p in pts])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(92, 100.6)
ax.set_ylabel("Moves in the existing direction (%)")
ax.scatter([], [], s=14, color=PAL["violet"], lw=0, label="All variants")
ax.scatter([], [], s=14, facecolor="white", edgecolor=PAL["violet"], lw=0.8, label="Without the group")
ax.legend(loc="lower right", fontsize=5.5)
panel_letter(fig, ax, "E", dx_mm=-12)

# (F) agreement hidden under the flag, and the corporate group's role in the moves
ax = mm_axes(fig, 135, bot_y + 5, 33, h - 7)
style_axes(ax)
bars = [
    ("Pairs ending\nin agreement", [(N["agreeing_still_flagged"], PAL["wheat"], "Still flagged"),
                                    (N["agreeing_pairs"] - N["agreeing_still_flagged"], PAL["sage_light"], "Not flagged")]),
    ("Moves by\ngroup role", [(N["group_roles"]["lead_only"], PAL["violet_mid"], "First mover"),
                              (N["group_roles"]["follow_only"], PAL["lavender"], "Partner"),
                              (N["group_roles"]["both"], PAL["violet_light"], ""),
                              (N["group_roles"]["neither"], PAL["mid"], "")]),
]
for yy, (lab, segs) in zip([1, 0], bars):
    tot = sum(s[0] for s in segs)
    left = 0
    for v, c, t in segs:
        ax.barh(yy, 100 * v / tot, left=left, height=0.55, color=c, lw=0)
        if t:
            ax.text(left + 50 * v / tot, yy, f"{t}\n{v}", ha="center", va="center", fontsize=5)
        left += 100 * v / tot
ax.text(100, -0.42, f"Both {N['group_roles']['both']}, neither {N['group_roles']['neither']}", ha="right",
        va="top", fontsize=5)
ax.set_yticks([1, 0])
ax.set_yticklabels([b[0] for b in bars])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 100)
ax.set_ylim(-0.9, 1.4)
ax.set_xlabel("Share (%)")
panel_letter(fig, ax, "F", dx_mm=-17, dy_mm=4.5)

audit_text(fig)
out = A / "figures"
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "clinvar-vus-partners"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
