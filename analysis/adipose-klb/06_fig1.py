#!/usr/bin/env python3
"""Figure 1: adipose KLB dips during active weight loss and recovers at stable weight. Reads results/ and
numbers.json only; writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/adipose-klb/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import A, RES, REPO  # noqa: E402

NUM = json.load(open(A / "numbers.json"))
B = NUM["bulk"]
SUB = NUM["subsets"]
P = pd.read_csv(RES / "person_changes.tsv", sep="\t", dtype={"person": str})
KLB = gene("KLB")
FGFR1 = gene("FGFR1")

fig = new_figure(height_mm=116)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 4, 73, 40, 38)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
t = np.linspace(0, 10, 200)
wt = np.where(t < 5, 8.6 - 0.36 * t, 6.8)
klb = 3.4 - 1.6 * np.exp(-((t - 4.6) / 1.5) ** 2)
ax.plot(t, wt, color=PAL["ink2"], lw=1.0)
ax.plot(t, klb, color=PAL["magenta"], lw=1.4)
for x, lab in [(0.4, "start"), (4.6, "active\nloss"), (9.2, "stable\nweight")]:
    ax.plot([x, x], [0.9, 9.4], color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
    ax.text(x, 0.55, lab, ha="center", va="top", fontsize=6)
ax.text(9.9, 7.25, "body weight", ha="right", va="bottom", fontsize=6)
ax.text(9.9, 3.75, "adipose " + KLB, ha="right", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-3)


# ------------------------------------------------------------------ B, C: trajectories
def traj(ax, cohort, contrast, loss, stable, end, groups=None, ylim=(-2.2, 1.6)):
    q = P[(P.cohort == cohort) & (P.contrast == contrast)]
    w1 = q[q.phase == loss].set_index("person")["value"]
    w3 = q[q.phase == end].set_index("person")["value"]
    people = sorted(set(w1.index) & set(w3.index))
    M = np.column_stack([np.zeros(len(people)), w1.loc[people].values, w3.loc[people].values])
    for row in M:
        ax.plot([0, 1, 2], row, color=PAL["mid2"], lw=0.35, zorder=1)
    if groups:
        for (lab, members, col) in groups:
            sel = [i for i, p in enumerate(people) if p in members]
            ax.plot([0, 1, 2], np.median(M[sel], axis=0), color=col, lw=1.4, marker="o", ms=2.8, zorder=3,
                    label=lab)
    else:
        ax.plot([0, 1, 2], np.median(M, axis=0), color=PAL["magenta"], lw=1.4, marker="o", ms=2.8, zorder=3)
    ax.axhline(0, color=INK, lw=0.4, zorder=2)
    ax.set_xlim(-0.25, 2.25)
    ax.set_ylim(*ylim)
    style_axes(ax)
    return len(people)


ax = mm_axes(fig, 62, 73, 44, 38)
vl = set(P[(P.cohort == "GSE77962 VLCD") & (P.contrast == "KLB-FGFR1") & (P.phase == "weight loss")].person)
lc = set(P[(P.cohort == "GSE77962 LCD") & (P.contrast == "KLB-FGFR1") & (P.phase == "weight loss")].person)
traj(ax, "GSE77962", "KLB-FGFR1", "weight loss", "weight stable", "start to end",
     groups=[("5-week very-low-calorie diet", vl, PAL["magenta"]), ("12-week low-calorie diet", lc, PAL["blue"])])
ax.set_xticks([0, 1, 2], ["start", "after\nloss", "after 4 weeks\nstable"])
ax.set_ylabel(f"{KLB} − {FGFR1}, change from start (log2)")
ax.legend(loc="upper left", fontsize=6, handlelength=1.2, bbox_to_anchor=(0.0, 1.04))
panel_letter(fig, ax, "B", dx_mm=-12)

ax = mm_axes(fig, 124, 73, 44, 38)
traj(ax, "GSE60946", "KLB", "restriction", "maintenance", "start to end", ylim=(-4.4, 3.3))
ax.set_xticks([0, 1, 2], ["start", "after 8 weeks\nrestriction", "after 26 weeks\nmaintenance"])
ax.set_ylabel(f"{KLB}, change from start (log2)")
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: forest over cohorts and phases
rows = [("GSE65540", "3 months", "Surgery, 3 months"),
        ("GSE77962", "weight loss", "Yoyo, diet"),
        ("GSE11975", "restriction", "Prague, diet"),
        ("GSE60946", "restriction", "DiOGenes, diet"),
        None,
        ("GSE77962", "weight stable", "Yoyo, 4 weeks stable"),
        ("GSE11975", "stabilisation", "Prague, stabilization"),
        ("GSE60946", "maintenance", "DiOGenes, maintenance")]
ypos = {}
y = 0
for r in rows:
    if r is None:
        y += 0.8
        continue
    ypos[(r[0], r[1])] = y
    y += 1
ax = mm_axes(fig, 36, 12, 46, 40)
style_axes(ax)
marks = [("KLB-FGFR1", "o", PAL["magenta"], -0.22, f"{KLB} − {FGFR1}"),
         ("KLB-STRUCT", "s", PAL["blue"], 0.0, f"{KLB} − structural genes"),
         ("KLB-LIPO", "D", PAL["peach"], 0.22, f"{KLB} − lipogenic genes")]
for r in rows:
    if r is None:
        continue
    c, ph, lab = r
    yy = ypos[(c, ph)]
    for key, mk, col, dy, _ in marks:
        k = key
        hollow = False
        if c == "GSE60946" and key == "KLB-FGFR1":
            k, hollow = "KLB", True
        if k not in B[c][ph]:
            continue
        v = B[c][ph][k]
        ax.plot(v["ci"], [yy + dy] * 2, color=col, lw=0.8, alpha=0.6, solid_capstyle="butt")
        ax.plot(v["median"], yy + dy, mk, ms=3.2 if mk != "D" else 2.8, mfc="white" if hollow else col, mec=col,
                mew=0.8, zorder=3)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks([ypos[(r[0], r[1])] for r in rows if r], [r[2] for r in rows if r])
ax.set_ylim(y - 0.4, -0.6)
ax.set_xlim(-1.35, 1.05)
ax.set_xlabel("Paired median change (log2)")
ax.tick_params(axis="y", length=0)
for key, mk, col, dy, lab in marks:
    ax.plot([], [], mk, color=col, ms=3, label=lab)
ax.legend(loc="lower left", bbox_to_anchor=(-0.62, 1.01), ncol=3, fontsize=6, handletextpad=0.3, columnspacing=1.6)
panel_letter(fig, ax, "D", dx_mm=-33, dy_mm=7)

# ------------------------------------------------------------------ E: all subsets of structural genes
ax = mm_axes(fig, 86, 12, 30, 40)
style_axes(ax)
for r in rows:
    if r is None:
        continue
    c, ph, _ = r
    if c not in SUB or ph not in SUB[c]:
        continue
    s = SUB[c][ph]
    yy = ypos[(c, ph)]
    ax.plot([s["min"], s["max"]], [yy, yy], color=PAL["blue_light"], lw=3.2, solid_capstyle="butt")
    ax.plot(s["median"], yy, "s", color=PAL["blue"], ms=3)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks([ypos[(r[0], r[1])] for r in rows if r], [""] * 7)
ax.tick_params(axis="y", length=0)
ax.set_ylim(y - 0.4, -0.6)
ax.set_xlim(-1.6, 1.0)
ax.set_xlabel(f"{KLB} − subset mean (log2)")
panel_letter(fig, ax, "E", dx_mm=-4, dy_mm=7)

# ------------------------------------------------------------------ F: dip against weight loss (Yoyo)
ax = mm_axes(fig, 132, 12, 36, 40)
style_axes(ax)
q = P[(P.cohort == "GSE77962") & (P.phase == "weight loss")]
w = q[q.contrast == "weight_pct"].set_index("person")["value"]
k_ = q[q.contrast == "KLB-FGFR1"].set_index("person")["value"]
for members, col in [(vl, PAL["magenta"]), (lc, PAL["blue"])]:
    pp = sorted(members & set(w.index))
    ax.scatter(w.loc[pp], k_.loc[pp], s=7, color=col, lw=0, alpha=0.85)
ax.axhline(0, color=INK, lw=0.4)
ax.set_xlabel("Weight change in loss phase (%)")
ax.set_ylabel(f"{KLB} − {FGFR1} change (log2)")
panel_letter(fig, ax, "F", dx_mm=-12, dy_mm=7)

audit_text(fig)
out = A / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "adipose-klb"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("fig1 written")
