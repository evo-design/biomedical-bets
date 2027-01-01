#!/usr/bin/env python3
"""Figure 2: most of the gap comes from MSI-high models that keep TTC37 (exploratory). Reads results/ and numbers.json."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
dm = N["depmap (02_depmap.py)"]
M = pd.read_csv(R / "depmap_models.tsv", sep="\t", index_col=0)

C_NEI, C_FOC, C_MSI = PAL["mid"], PAL["magenta"], PAL["blue"]
C_LOST, C_INT = PAL["violet"], PAL["blue_light"]
rng = np.random.default_rng(11)


def strip(ax, x, y, color, size=5, width=0.2, ec="none"):
    y = np.asarray(y, dtype=float)
    jit = rng.uniform(-width, width, len(y))
    q1, med, q3 = np.percentile(y, [25, 50, 75])
    ax.add_patch(FancyBboxPatch((x - 0.32, q1), 0.64, q3 - q1, boxstyle="square,pad=0", fc="none", ec=INK, lw=0.5,
                                zorder=4))
    ax.plot([x - 0.32, x + 0.32], [med, med], color=INK, lw=0.9, zorder=5)
    ax.scatter(x + jit, y, s=size, color=color, lw=0.3 if ec != "none" else 0, edgecolors=ec, alpha=0.95, zorder=3)


fig = new_figure(height_mm=56)
Y0, HAX = 11, 40

# ---------------------------------------------------------------- A: TTC37 poly-T length in MSI-high models
ax = mm_axes(fig, 11, Y0, 28, HAX)
style_axes(ax)
msi = M[M.route == "MSI_only"]
lost = msi[msi.group == "MSI_SKIdef"]
kept = msi[msi.group == "MSI_SKIintact"]
xj = rng.uniform(-0.06, 0.06, len(msi))
ax.scatter(kept.TTC37_polyT + xj[:len(kept)], kept.PELO, s=7, color=C_INT, lw=0.3, edgecolors=C_MSI, zorder=3)
ax.scatter(lost.TTC37_polyT + xj[len(kept):], lost.PELO, s=7, color=C_LOST, lw=0, zorder=3)
foc_med = M.loc[M.route == "FOCAD_only", "PELO"].median()
nei_med = M.loc[M.route == "neither", "PELO"].median()
ax.axhline(foc_med, color=C_FOC, lw=0.7, ls=(0, (3, 2)), zorder=1)
ax.axhline(nei_med, color=PAL["mid"], lw=0.7, ls=(0, (3, 2)), zorder=1)
ax.axvline(9.0, color=PAL["mid2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xlabel(f"{gene('TTC37')} intron poly-T (repeats)")
ax.set_ylabel(f"{gene('PELO')} gene effect (Chronos)")
ax.set_xlim(7.3, 11.6)
ax.set_xticks([8, 9, 10, 11])
ax.text(11.55, foc_med - 0.08, "FOCAD deleted", ha="right", va="top", fontsize=6)
ax.text(7.4, nei_med + 0.06, "Neither", ha="left", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- B: four groups
ax = mm_axes(fig, 50, Y0, 30, HAX)
style_axes(ax)
groups = [("neither", C_NEI, 1.6, "none"), ("FOCAD_only", C_FOC, 5, "none"), ("MSI_SKIdef", C_LOST, 5, "none"),
          ("MSI_SKIintact", C_INT, 6, C_MSI)]
for i, (g, c, s, ec) in enumerate(groups):
    strip(ax, i, M.loc[M.group == g, "PELO"], c, size=s, width=0.22 if g == "neither" else 0.17, ec=ec)
ax.set_xticks(range(4))
ax.set_xticklabels(["Neither", "FOCAD\ndeleted", "TTC37\nlost", "TTC37\nintact"])
ax.set_xlim(-0.55, 3.55)
# bracket under the two MSI-high groups
tr = ax.get_xaxis_transform()
ax.plot([1.7, 1.7, 3.3, 3.3], [-0.17, -0.19, -0.19, -0.17], color=INK, lw=0.5, transform=tr, clip_on=False)
ax.text(2.5, -0.21, "MSI-high", ha="center", va="top", fontsize=6, transform=tr)
ax.set_ylabel(f"{gene('PELO')} gene effect (Chronos)")
ax.axhline(0, color=PAL["mid2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: share of models with a strong PELO effect
ax = mm_axes(fig, 97, Y0, 21, HAX)
style_axes(ax)
bars = [("Neither", dm["means_all_route_neither"]["pct_below_m1"], C_NEI, "none"),
        ("FOCAD deleted", dm["means_all_route_FOCAD_only"]["pct_below_m1"], C_FOC, "none"),
        ("MSI-high, all", dm["means_all_route_MSI_only"]["pct_below_m1"], C_MSI, "none"),
        ("TTC37 lost", dm["means_all_group_MSI_SKIdef"]["pct_below_m1"], C_LOST, "none"),
        ("TTC37 intact", dm["means_all_group_MSI_SKIintact"]["pct_below_m1"], C_INT, C_MSI)]
ys = np.arange(len(bars))[::-1]
for y, (lab, v, c, ec) in zip(ys, bars):
    ax.barh(y, v, height=0.62, color=c, edgecolor=ec if ec != "none" else c, lw=0.4, zorder=2)
    ax.text(v + 2, y, f"{v:.0f}", ha="left", va="center", fontsize=6)
ax.set_yticks(ys)
ax.set_yticklabels([b[0] for b in bars])
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_xlabel(f"Models with {gene('PELO')} effect < −1 (%)")
ax.set_ylim(-0.6, len(bars) - 0.4)
panel_letter(fig, ax, "C", dx_mm=-19)

# ---------------------------------------------------------------- D: route gap and residual by definition
ax = mm_axes(fig, 147, Y0, 23, HAX)
style_axes(ax)
rows = [("Route gap, all", dm["all_route"], PAL["ink2"]),
        ("Route gap, held-out", dm["heldout_route"], PAL["ink2"]),
        ("Main definition", dm["ttc37_FOCAD_minus_SKIdef"], C_LOST),
        ("Poly-T ≤ 9 only", dm["resid_polyT9_only"], C_LOST),
        ("Poly-T ≤ 10 or coding", dm["resid_polyT10_or_coding"], C_LOST),
        ("Held-out", dm["resid_held_out"], C_LOST),
        ("Shared lineages", dm["resid_shared_lineages_ski"], C_LOST)]
ys = np.arange(len(rows))[::-1].astype(float)
ys[:2] += 0.5
for y, (lab, f, c) in zip(ys, rows):
    ax.plot([f["lo95"], f["hi95"]], [y, y], color=c, lw=1.0, solid_capstyle="butt", zorder=2)
    ax.scatter([f["estimate"]], [y], s=11, color=c, lw=0, zorder=3)
ax.axvline(0, color=PAL["mid2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-0.7, len(rows) + 0.2)
ax.set_xlim(-1.25, 0.45)
ax.set_xticks([-1.0, -0.5, 0])
ax.set_xticklabels(["−1", "−0.5", "0"])
ax.set_xlabel("Difference (Chronos)")
panel_letter(fig, ax, "D", dx_mm=-24)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "pelo-focad-msi"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
