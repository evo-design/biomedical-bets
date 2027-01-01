#!/usr/bin/env python3
"""Figure 2: a full-registry scan for participant counts posted under a percentage unit.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies the PNG to
site/assets/figures/counts-as-percentages/fig2.png."""
import csv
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
S = num["scan"]
CONF, FPC = PAL["blue"], PAL["mid"]

fig = new_figure(height_mm=104)
TOP_Y, TOP_H = 62, 36
BOT_Y, BOT_H = 9, 38

# ---------------------------------------------------------------- A: funnel
ax = mm_axes(fig, 33, TOP_Y, 40, TOP_H)
style_axes(ax)
steps = [("Studies with results", S["studies"]), ("Outcome measures", S["outcome_measures"]),
         ("Unit: % of participants", S["pct_participant_measures"]), ("Two or more categories", S["scanned_measures"]),
         ("Flagged", S["flagged_measures"]), ("Confirmed on reading", S["confirmed_records"])]
for i, (lab, v) in enumerate(steps):
    y = len(steps) - 1 - i
    ax.barh(y, v, height=0.62, color=CONF if i == len(steps) - 1 else PAL["blue_light"], lw=0, zorder=2)
    ax.text(v * 1.25, y, f"{v:,}", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(steps)))
ax.set_yticklabels([s[0] for s in steps][::-1])
ax.set_xscale("log")
ax.set_xlim(1, 3e7)
ax.set_xticks([1, 1e2, 1e4, 1e6])
ax.set_xticklabels(["1", r"$10^2$", r"$10^4$", r"$10^6$"])
ax.minorticks_off()
ax.set_ylim(-0.6, len(steps) - 0.4)
ax.set_xlabel("Number (log scale)")
panel_letter(fig, ax, "A", dx_mm=-31)

# ---------------------------------------------------------------- B: the signature in count and percentage blocks
ax = mm_axes(fig, 101, TOP_Y, 24, TOP_H)
style_axes(ax)
bars = [("Counts,\nsum = N", S["count_blocks_sum_N_pct"], PAL["sage"], f'{S["count_blocks_sum_N_pct"]:.1f}'),
        ("Percent,\nsum = N", S["pct_blocks_sum_N_pct"], CONF, f'{S["pct_blocks_sum_N_pct"]:.2f}'),
        ("Percent,\nsum ≈ 100", S["pct_blocks_sum_100_pct"], PAL["blue_light"], f'{S["pct_blocks_sum_100_pct"]:.1f}')]
for i, (lab, v, c, txt) in enumerate(bars):
    y = len(bars) - 1 - i
    ax.barh(y, v, height=0.6, color=c, lw=0, zorder=2)
    ax.text(v + 2, y, txt, va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(bars)))
ax.set_yticklabels([b[0] for b in bars][::-1])
ax.set_xlim(0, 80)
ax.set_xticks([0, 20, 40, 60, 80])
ax.set_ylim(-0.6, len(bars) - 0.4)
ax.set_xlabel("Blocks (%)")
panel_letter(fig, ax, "B", dx_mm=-17)

# ---------------------------------------------------------------- C: decoy N
ax = mm_axes(fig, 141, TOP_Y, 29, TOP_H)
style_axes(ax, grid=True)
offs = [-3, -2, -1, 0, 1, 2, 3]
for k in offs:
    v = S["flagged_measures"] if k == 0 else S["decoy_flags"][str(k)]
    ax.bar(k, v, width=0.66, color=CONF if k == 0 else FPC, lw=0, zorder=2)
ax.axhline(S["decoy_mean"], color=PAL["ink2"], lw=0.6, ls=(0, (2.5, 1.5)), zorder=3)
ax.set_xticks(offs)
ax.set_xticklabels(["−3", "−2", "−1", "N", "+1", "+2", "+3"])
ax.set_ylim(0, 16)
ax.set_yticks([0, 4, 8, 12, 16])
ax.set_xlabel("Denominator used")
ax.set_ylabel("Flagged measures")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: reading of the flags by stratum
ax = mm_axes(fig, 33, BOT_Y, 45, BOT_H)
style_axes(ax)
strata = [("Best-response title", "bor"), ("Other title", "other"), ("Three or more categories", "ncat3"),
          ("Two categories", "ncat2")]
for i, (lab, k) in enumerate(strata):
    y = len(strata) - 1 - i
    c, f = S[f"{k}_confirmed"], S[f"{k}_flags"]
    ax.barh(y, c, height=0.6, color=CONF, lw=0, zorder=2)
    if f > c:
        ax.barh(y, f - c - 0.12, left=c + 0.12, height=0.6, color=FPC, lw=0, zorder=2)   # small gap, ends at f
ax.set_yticks(range(len(strata)))
ax.set_yticklabels([s[0] for s in strata][::-1])
ax.set_xlim(0, 10)
ax.set_xticks([0, 2, 4, 6, 8, 10])
ax.set_ylim(-0.6, len(strata) - 0.4)
ax.set_xlabel("Flagged measures")
ax.legend(handles=[Patch(color=CONF, lw=0, label="Confirmed"), Patch(color=FPC, lw=0, label="False positive")],
          loc="upper right", bbox_to_anchor=(1.02, 1.04))
panel_letter(fig, ax, "D", dx_mm=-31)

# ---------------------------------------------------------------- E: how long confirmed errors have been public
ax = mm_axes(fig, 106, BOT_Y, 64, BOT_H)
style_axes(ax)
recs = sorted(csv.DictReader(open(RES / "confirmed_records.tsv"), delimiter="\t"), key=lambda r: float(r["years_public"]))
for i, r in enumerate(recs):
    yv = float(r["years_public"])
    idx = r["nct"] == "NCT04607668"
    col = PAL["magenta"] if idx else CONF
    upd = r["updated_after_results"] == "1"
    ax.plot([0, yv], [i, i], color=PAL["light"], lw=0.8, zorder=1)
    ax.scatter(yv, i, s=16, facecolor=col if upd else "white", edgecolor=col, lw=0.8, zorder=3)
ax.set_yticks(range(len(recs)))
ax.set_yticklabels([r["nct"] for r in recs])
ax.set_xlim(0, 18)
ax.set_xticks([0, 3, 6, 9, 12, 15, 18])
ax.set_ylim(-0.7, len(recs) - 0.3)
ax.set_xlabel("Years since results were posted")
ax.legend(handles=[Line2D([], [], marker="o", ls="", markersize=3.6, markerfacecolor=CONF, markeredgecolor=CONF,
                          label="Updated later"),
                   Line2D([], [], marker="o", ls="", markersize=3.6, markerfacecolor="white", markeredgecolor=CONF,
                          markeredgewidth=0.8, label="Never updated"),
                   Line2D([], [], marker="o", ls="", markersize=3.6, markerfacecolor="white",
                          markeredgecolor=PAL["magenta"], markeredgewidth=0.8, label="PRESERVE 1")],
          loc="lower right", bbox_to_anchor=(1.02, -0.02))
panel_letter(fig, ax, "E", dx_mm=-19)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "counts-as-percentages"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
