#!/usr/bin/env python3
"""Figure 2: what the protein-low call measures, and how far the scan result can be trusted.

Reads results/ (step 02) only. Writes figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/gpi-complex-i/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "gpi-complex-i"
LOW = PAL["magenta"]
GREY = PAL["mid"]
GEN = PAL["dusty"]

lines = pd.read_csv(RES / "lines_gpi.tsv", sep="\t", index_col=0)
for c in ("unit_low", "nuclear_nduf_loss", "mtnd_loss"):
    lines[c] = lines[c].astype(bool)
perm = pd.read_csv(RES / "permutation_min_t.tsv", sep="\t")
rob = pd.read_csv(RES / "robustness.tsv", sep="\t")
N = json.loads((RES / "numbers_02.json").read_text())

fig = new_figure(height_mm=59)
rng = np.random.default_rng(0)


# ---------------------------------------------------------------- (A, B) other complex I subunits by call
def strip(ax, ds):
    v = lines[np.isfinite(lines[f"ndufz_other_{ds}"])]
    other = ~(v.unit_low | v.nuclear_nduf_loss | v.mtnd_loss)
    groups = [("Other", other, GREY, 1.5), ("Protein\nlow", v.unit_low, LOW, 6),
              ("NDUF\nloss", v.nuclear_nduf_loss, GEN, 6), ("MT-ND\nloss", v.mtnd_loss, GEN, 6)]
    for i, (lab, sel, col, s) in enumerate(groups):
        y = v.loc[sel, f"ndufz_other_{ds}"].values
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(y)), y, s=s, color=col, lw=0, zorder=2)
        ax.plot([i - 0.33, i + 0.33], [np.median(y)] * 2, color=INK, lw=1.0, zorder=3)
    ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=1)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], fontsize=6, linespacing=1.0)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylim(-3.2, 2.1)


ax = mm_axes(fig, 13, 14, 27, 40)
style_axes(ax)
strip(ax, "ccle")
ax.set_ylabel("Other complex I subunits, mean z")
ax.text(0.98, 0.98, "CCLE", transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
panel_letter(fig, ax, "A", dx_mm=-12)
ax = mm_axes(fig, 44, 14, 27, 40)
style_axes(ax)
strip(ax, "procan")
ax.set_yticklabels([])
ax.text(0.98, 0.98, "ProCan", transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
panel_letter(fig, ax, "B", dx_mm=-3)

# ---------------------------------------------------------------- (C) continuous score, CCLE, called lines marked
ax = mm_axes(fig, 85, 14, 25, 40)
style_axes(ax)
v = lines[np.isfinite(lines["ndufz_ccle"])]
ax.scatter(v.loc[~v.unit_low, "ndufz_ccle"], v.loc[~v.unit_low, "GPI_lineage_centered"], s=2.5, color=GREY, lw=0, zorder=2)
ax.scatter(v.loc[v.unit_low, "ndufz_ccle"], v.loc[v.unit_low, "GPI_lineage_centered"], s=7, color=LOW, lw=0, zorder=3)
w = v[~v.unit_low]
b = np.polyfit(w["ndufz_ccle"], w["GPI_lineage_centered"], 1)
xx = np.array([w["ndufz_ccle"].min(), w["ndufz_ccle"].max()])
ax.plot(xx, np.polyval(b, xx), color=INK, lw=0.7, zorder=4)
ax.set_xlabel("Complex I protein score (CCLE)")
ax.set_ylabel(f"{gene('GPI')} gene effect, lineage centered")
panel_letter(fig, ax, "C", dx_mm=-12)

# ---------------------------------------------------------------- (D) scan-wide permutation null
ax = mm_axes(fig, 123, 14, 14, 40)
style_axes(ax)
bins = np.arange(-9.0, -2.99, 0.25)
ax.hist(perm["min_t"].clip(lower=-9.0), bins=bins, color=GREY, lw=0, orientation="horizontal")
ax.axhline(N["gpi_t_scan_unit"], color=LOW, lw=1.0)
ax.text(ax.get_xlim()[1] * 0.97, N["gpi_t_scan_unit"] - 0.15, gene("GPI"), ha="right", va="top", fontsize=6.5)
ax.set_ylim(-9.0, -3.0)
ax.set_xlabel("Permutations")
ax.set_ylabel("Most negative t of all genes")
panel_letter(fig, ax, "D", dx_mm=-12)

# ---------------------------------------------------------------- (E) leave one lineage out
lo = rob[rob.group == "leave_one_lineage_out"].copy()
lo["lineage"] = lo["analysis"].str.replace("drop_", "", regex=False)
lo = lo.sort_values("t")
ax = mm_axes(fig, 142, 14, 11, 40)
style_axes(ax)
yy = np.arange(len(lo))[::-1]
ax.scatter(lo["t"], yy, s=8, color=LOW, lw=0, zorder=3)
ax.axvline(N["gpi_t"], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_yticks(yy)
ax.set_yticklabels(lo["lineage"].str.replace("Esophagus/Stomach", "Esophagogastric").str.replace("CNS/Brain", "CNS")
                   .str.replace("Head and Neck", "Head and neck"),
                   fontsize=5.5)
ax.yaxis.tick_right()
ax.spines["left"].set_visible(False)
ax.spines["right"].set_visible(True)
ax.set_xlim(-6.8, -3)
ax.set_xticks([-6, -4])
ax.set_xlabel(f"{gene('GPI')} t, one\nlineage left out", linespacing=1.1)
panel_letter(fig, ax, "E", dx_mm=-3)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig2.png")
print("wrote", out)
