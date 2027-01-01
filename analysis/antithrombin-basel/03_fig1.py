#!/usr/bin/env python3
"""Figure 1 for antithrombin-basel: Basel carriers show no excess of stroke or myocardial infarction in biobanks.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

HERE = Path(__file__).resolve().parent
N = json.load(open(HERE / "numbers.json"))
tab = pd.read_csv(HERE / "results" / "lookups.tsv", sep="\t")
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "antithrombin-basel" / "fig1.png"

COH = {"FinnGen": (PAL["magenta"], "o"), "UK Biobank": (PAL["blue"], "s"), "MVP (European)": (PAL["violet"], "D")}
LIT = (3.47, 5.9)          # literature estimates drawn for scale (young-stroke meta-analysis; clinic cohort), cited


def get(var, cohort, ep):
    r = tab[(tab.variant == var) & (tab.cohort == cohort) & (tab.endpoint == ep)]
    return None if r.empty else r.iloc[0]


def forest(ax, rows, xlim, ticks):
    """rows: list of (label, variant, endpoint) from top to bottom; None for a gap."""
    style_axes(ax)
    ax.axvline(1, color=INK, lw=0.5, zorder=1)
    y = len(rows)
    yt, yl = [], []
    for item in rows:
        y -= 1
        if item is None:
            continue
        label, var, ep = item
        yt.append(y)
        yl.append(label)
        present = [c for c in COH if get(var, c, ep) is not None]
        offs = np.linspace(0.22, -0.22, len(present)) if len(present) > 1 else [0.0]
        for c, dy in zip(present, offs):
            r = get(var, c, ep)
            col, mk = COH[c]
            ax.plot([r.OR_lo, r.OR_hi], [y + dy, y + dy], color=col, lw=0.8, zorder=2)
            ax.scatter([r.OR], [y + dy], s=10, marker=mk, color=col, edgecolor="none", zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_yticks(yt)
    ax.set_yticklabels(yl)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Odds ratio (95% CI)")


fig = new_figure(height_mm=116)

# ------------------------------------------------------------------ A: arterial endpoints, Basel carriers
axA = mm_axes(fig, 37, 66, 66, 42)
arterial = [("Stroke (excluding SAH)", "Basel", "I9_STR"), ("Any stroke or TIA", "Basel", "C_STROKE"),
            ("Transient ischemic attack", "Basel", "I9_TIA"), ("Myocardial infarction", "Basel", "I9_MI_STRICT"),
            ("Coronary heart disease", "Basel", "I9_CHD"), ("Ischemic heart disease", "Basel", "I9_IHD")]
forest(axA, arterial, (0.3, 8), [0.5, 1, 2, 4, 8])
for v in LIT:
    axA.axvline(v, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axA.text(LIT[0], 5.75, "3.47", ha="center", va="bottom", fontsize=5.5)
axA.text(LIT[1], 5.75, "5.9", ha="center", va="bottom", fontsize=5.5)
axA.legend(handles=[Line2D([], [], marker=m, ls="-", lw=0.8, color=c, markersize=3, label=k) for k, (c, m) in COH.items()],
           loc="lower right", bbox_to_anchor=(1.02, 0.03), fontsize=6, frameon=True, facecolor="white",
           edgecolor="none", framealpha=1).set_zorder(5)
panel_letter(fig, axA, "A", dx_mm=-35)

# ------------------------------------------------------------------ B: venous endpoints, Basel and Dublin
axB = mm_axes(fig, 135, 66, 34, 42)
venous = [("VTE", "Basel", "I9_VTE"), ("Pulmonary embolism", "Basel", "I9_PULMEMB"),
          ("Leg DVT", "Basel", "I9_PHLETHROMBDVTLOW"), None,
          ("VTE, Dublin", "Dublin", "I9_VTE"), ("Pulmonary embolism, Dublin", "Dublin", "I9_PULMEMB")]
forest(axB, venous, (0.4, 3), [0.5, 1, 2])
panel_letter(fig, axB, "B", dx_mm=-31)

# ------------------------------------------------------------------ C: absolute excess risk compatible with the data
axC = mm_axes(fig, 37, 11, 76, 36)
style_axes(axC)
eps = [("Stroke (excluding SAH)", "I9_STR"), ("Any stroke or TIA", "C_STROKE"), ("Transient ischemic attack", "I9_TIA"),
       ("Myocardial infarction", "I9_MI_STRICT"), ("Coronary heart disease", "I9_CHD")]
ys = np.arange(len(eps))[::-1]
for y, (lab, ep) in zip(ys, eps):
    r = get("Basel", "FinnGen", ep)
    axC.barh(y, 100 * r.max_abs_excess, height=0.55, color=PAL["magenta_light"], edgecolor=PAL["magenta"], lw=0.5,
             zorder=2)
    axC.scatter([100 * r.abs_excess_if_OR2], [y], s=14, marker="|", color=INK, linewidths=1.0, zorder=3)
axC.set_yticks(ys)
axC.set_yticklabels([e[0] for e in eps])
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_xlim(0, 14)
axC.set_xticks(range(0, 15, 2))
axC.set_xlabel("Excess risk in carriers (percentage points)")
axC.legend(handles=[Line2D([], [], marker="s", ls="", markerfacecolor=PAL["magenta_light"], markeredgecolor=PAL["magenta"],
                           markersize=4, label="Largest excess the data allow"),
                    Line2D([], [], marker="|", ls="", color=INK, markersize=5, label="Excess if odds ratio were 2")],
           loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=6)
panel_letter(fig, axC, "C", dx_mm=-35, dy_mm=5.5)

# ------------------------------------------------------------------ D: antithrombin activity in health records
axD = mm_axes(fig, 140, 11, 29, 40)
style_axes(axD)
act = N["antithrombin_activity"]
for x, var, col in ((0, "Basel", PAL["magenta"]), (1, "Dublin", PAL["ink2"])):
    a = act[var]
    axD.plot([x, x], [a["lo"], a["hi"]], color=col, lw=0.8, zorder=2)
    axD.scatter([x], [a["beta"]], s=14, color=col, edgecolor="none", zorder=3)
axD.axhline(0, color=INK, lw=0.5, zorder=1)
axD.set_xlim(-0.6, 1.6)
axD.set_xticks([0, 1])
axD.set_xticklabels(["Basel", "Dublin"])
axD.set_ylim(-0.7, 0.5)
axD.set_ylabel("Antithrombin activity (SD)")
panel_letter(fig, axD, "D", dx_mm=-12)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("fig1 written")
