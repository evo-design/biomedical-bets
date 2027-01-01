#!/usr/bin/env python3
"""Figure 2: the terminations came in programme-wide waves after results, and pooling all amyloid agents dilutes them.

    python3 analysis/amyloid-trial-terminations/07_fig2.py

Reads results/ tables and numbers.json only (the review's Table 1 values are taken from 06_numbers.py, which lists
them in cited_numbers.tsv). Writes figures/fig2.{pdf,png} and copies fig2.png to
site/assets/figures/amyloid-trial-terminations/.
(A) every antibody and secretase inhibitor trial by programme and completion year, terminated or completed;
(B) stated reasons for termination; (C) terminated share by mechanism class in a 2026 review against the split used
here.
"""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import A, FIG, RES, SLUG  # noqa: E402
from paths import REPO  # noqa: E402

sys.path.insert(0, str(HERE))
import importlib  # noqa: E402

GUTH = importlib.import_module("06_numbers").GUTH
N = json.load(open(A / "numbers.json"))
FR = pd.read_csv(RES / "frame.tsv", sep="\t", keep_default_na=False, na_values=[""])
CR = pd.read_csv(RES / "class_rates.tsv", sep="\t")
C_MAB, C_SEC = PAL["magenta"], PAL["blue"]
C_OTHER, C_COMP = PAL["violet_mid"], PAL["mid"]
GREY = PAL["ink2"]


def nice(p):
    return p.replace("ly", "LY").replace("evp-", "EVP-").replace("abbv-", "ABBV-")


fig = new_figure(height_mm=66)
y0, h = 11, 50

# ---------------------------------------------------------------- (A) timeline
ax = mm_axes(fig, 19, y0, 50, h)
style_axes(ax)
F = FR[FR.in_frame.astype(bool) & (FR.AS == 1)].copy()
if int(F.stop_year.isna().sum()) != N["data"]["n_two_class_no_year"]:
    raise RuntimeError("class trials without a completion year do not match numbers.json")
F = F[F.stop_year.notna()]  # not shown (stated in the caption)
order = (F.groupby("programme").agg(t=("term", "sum"), y=("stop_year", "min"))
         .reset_index().sort_values(["t", "y", "programme"], ascending=[True, False, True]))
ypos = {p: i for i, p in enumerate(order.programme)}
for p, g in F.groupby("programme"):
    g = g.sort_values(["stop_year", "nct_id"])
    col = C_MAB if g.cls.iloc[0] == "AB_mAb" else C_SEC
    mk = "o" if g.cls.iloc[0] == "AB_mAb" else "s"
    seen = {}
    for r in g.itertuples():
        k = seen.get(r.stop_year, 0)
        seen[r.stop_year] = k + 1
        x = r.stop_year + (k - 0.0) * 0.0
        yy = ypos[p] + (k * 0.16 if k < 4 else 0.64) - 0.0
        if r.term == 1:
            ax.scatter(x + 0.12 * k, ypos[p], s=9, marker=mk, color=col, lw=0, zorder=3)
        else:
            ax.scatter(x + 0.12 * k, ypos[p], s=9, marker=mk, facecolor="white", edgecolor=GREY, lw=0.5, zorder=2)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([nice(p) for p in order.programme], fontsize=5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.7, len(order) - 0.3)
ax.set_xlim(2005.4, 2026.8)  # the latest completion year is 2026; markers of one year are offset to the right
ax.set_xticks([2006, 2010, 2014, 2018, 2022, 2026])
ax.set_xlabel("Completion year")
for yy in range(len(order)):
    ax.axhline(yy, color=PAL["faint"], lw=0.4, zorder=0)
h1 = ax.scatter([], [], s=9, marker="o", color=C_MAB, lw=0, label="Terminated")
h2 = ax.scatter([], [], s=9, marker="o", facecolor="white", edgecolor=GREY, lw=0.5, label="Completed")
ax.legend(handles=[h1, h2], loc="lower left", bbox_to_anchor=(0.0, 0.0), fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-17)

# ---------------------------------------------------------------- (B) stated reasons
ax = mm_axes(fig, 93, y0 + 22, 30, h - 22)
style_axes(ax)
R = N["reasons"]
# reason colours avoid the magenta and blue that mark the two drug classes in (A) and in Figure 1
cats = [("efficacy", "Efficacy or futility", PAL["sage"]),
        ("other_trial", "Another trial or program", PAL["sage_light"]),
        ("safety", "Safety", PAL["red"]),
        ("business", "Business or sponsor", PAL["peach"]),
        ("enrollment", "Enrollment or operations", PAL["taupe"]),
        ("other", "Other", PAL["mid"]),
        ("not_stated", "Not stated", PAL["light"])]
groups = [("two_classes", "Antibody and\nsecretase inhibitor"), ("comparator_ad", "Other\nAlzheimer's trials")]
for i, (g, lab) in enumerate(groups):
    y = len(groups) - 1 - i
    left = 0.0
    for k, _, col in cats:
        w = 100 * R[g][k] / R[g]["n"]
        ax.barh(y, w, left=left, height=0.62, color=col, lw=0)
        left += w
    ax.text(101.5, y, f"{R[g]['n']}", va="center", ha="left", fontsize=5.5)
ax.set_yticks(range(len(groups)))
ax.set_yticklabels([g[1] for g in groups][::-1], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_xlabel("Share of terminations (%)")
ax.set_ylim(-0.5, len(groups) - 0.5)
handles = [mpatches.Patch(color=c, lw=0, label=l) for _, l, c in cats]
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.6, -0.45), ncol=2, fontsize=5.2,
          columnspacing=0.8, handlelength=0.9)
panel_letter(fig, ax, "B", dx_mm=-23)

# ---------------------------------------------------------------- (C) review classes against this split
ax = mm_axes(fig, 150, y0, 17, h)
style_axes(ax)
c = CR[CR.frame == "registry"].set_index("cls")
rev = [(k, n, r) for k, (n, r) in GUTH.items() if n > 1]
rev = sorted(rev, key=lambda t: (-t[2], t[0]))
pooled = N["ours_pooled_abeta"]
ours = [("Aβ-directed, pooled", 100 * pooled["k"] / pooled["n"], pooled["n"], C_OTHER),
        ("BACE/γ-secretase inhibitors", 100 * c.loc["AB_secretase", "share"], int(c.loc["AB_secretase", "n"]), C_SEC),
        ("Aβ antibodies", 100 * c.loc["AB_mAb", "share"], int(c.loc["AB_mAb", "n"]), C_MAB),
        ("Aβ vaccines", 100 * c.loc["AB_vaccine", "share"], int(c.loc["AB_vaccine", "n"]), PAL["lavender"]),
        ("Other Aβ-directed", 100 * c.loc["AB_other", "share"], int(c.loc["AB_other", "n"]), PAL["lavender"])]
labels, y = [], 0
rows = []
for lab, v, n, col in ours[::-1]:
    rows.append((y, lab, v, n, col))
    y += 1
y += 0.8
gap_y = y - 0.9
for k, n, r in rev[::-1]:
    col = C_OTHER if k == "Amyloid-beta" else C_COMP
    lab = "Amyloid-β, all agents" if k == "Amyloid-beta" else k
    rows.append((y, lab, 100 * r, n, col))
    y += 1
for yy, lab, v, n, col in rows:
    ax.barh(yy, v, height=0.62, color=col, lw=0)
    ax.text(v + 2, yy, f"{n}", va="center", ha="left", fontsize=5)
ax.set_yticks([r[0] for r in rows])
ax.set_yticklabels([r[1] for r in rows], fontsize=5)
ax.tick_params(axis="y", length=0)
ax.axhline(gap_y + 0.5, color=GREY, lw=0.4)
ax.text(78, gap_y + 0.65, "Review", ha="right", va="bottom", fontsize=5.5)
ax.text(78, gap_y + 0.35, "This analysis", ha="right", va="top", fontsize=5.5)
ax.set_xlim(0, 80)
ax.set_xticks([0, 40, 80])
ax.set_ylim(-0.6, y - 0.4)
ax.set_xlabel("Terminated (%)")
panel_letter(fig, ax, "C", dx_mm=-31)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", site / "fig2.png")
print("wrote", FIG / "fig2.png")
