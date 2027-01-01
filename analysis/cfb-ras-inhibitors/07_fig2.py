#!/usr/bin/env python3
"""Figure 2: outside Tahoe-100M, RAS-pathway inhibitors raise CFB RNA in KRAS-mutant lines, but so does palbociclib.

Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site folder.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
SITE = A.parents[1] / "site" / "assets" / "figures" / "cfb-ras-inhibitors"
N = json.load(open(A / "numbers.json"))

fig = new_figure(height_mm=62)
ARM = [("Vehicle", PAL["mid"]), ("Trametinib", PAL["magenta"]), ("Palbociclib", PAL["blue"])]

# ---------------------------------------------------------------- A: GSE110397, 8 days
ax = mm_axes(fig, 13, 15, 52, 41)
style_axes(ax, grid=True)
lg = pd.read_csv(RES / "geo_gse110397_long.tsv", sep="\t")
lg = lg[lg["gene"] == "CFB"]
order = [("pancreas", "PU-8988T"), ("pancreas", "PANC-1"), ("pancreas", "MiaPaca2"),
         ("lung", "A549"), ("lung", "H2030"), ("lung", "H460")]
labels = {"MiaPaca2": "MIA PaCa-2", "H2030": "NCI-H2030", "H460": "NCI-H460"}
for i, (tis, line) in enumerate(order):
    for j, (arm, c) in enumerate(ARM):
        v = lg[(lg["line"] == line) & (lg["trt"] == arm)]["fpkm"].to_numpy() + 0.1
        xpos = i + (j - 1) * 0.26
        # the bar runs from the axis floor (0.05) up to the geometric mean, so its top sits at the plotted value
        ax.bar([xpos], [np.exp(np.mean(np.log(v))) - 0.05], width=0.23, color=c, lw=0, bottom=0.05, zorder=2)
        ax.scatter([xpos] * len(v), v, s=4, color=INK, lw=0, zorder=3)
ax.set_yscale("log")
ax.set_ylim(0.05, 600)
ax.set_xticks(range(len(order)))
ax.set_xticklabels([labels.get(l, l) for _, l in order], rotation=35, ha="right", rotation_mode="anchor")
ax.axvline(2.5, color=PAL["mid2"], lw=0.5, ls=(0, (2, 1.5)))
ax.text(1.0, 400, "Pancreas", ha="center", va="center", fontsize=6)
ax.text(4.0, 400, "Lung", ha="center", va="center", fontsize=6)
ax.set_ylabel(f"{gene('CFB')} (FPKM + 0.1)")
ax.legend(handles=[Patch(color=c, label=a) for a, c in ARM], loc="upper right", bbox_to_anchor=(1.0, 0.93), fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------------------------------------------------------- B: GSE201412 (24 h) and GSE303051 (2 weeks)
ax = mm_axes(fig, 85, 15, 26, 41)
style_axes(ax)
b = pd.read_csv(RES / "geo_gse201412_invitro.tsv", sep="\t").sort_values("lfc_24h")
c = pd.read_csv(RES / "geo_gse303051_cfb.tsv", sep="\t").sort_values("lfc")
panc_b = {"AsPC-1"}
rows = [(r["line"], r["lfc_24h"], r["line"] in panc_b) for _, r in b.iterrows()]
rows2 = [({"MIA Paca-2": "MIA PaCa-2"}.get(r["line"], r["line"]), r["lfc"], True) for _, r in c.iterrows()]
y = 0
yt, yl = [], []
for grp in (rows, rows2):
    for name, v, pc in grp:
        ax.barh([y], [v], height=0.7, color=PAL["magenta"] if pc else PAL["mid"], lw=0)
        yt.append(y)
        yl.append(name)
        y += 1
    y += 0.9
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(yt)
ax.set_yticklabels(yl)
ax.tick_params(axis="y", length=0)
ax.set_xlabel(f"{gene('CFB')} change (log2)")
ax.set_ylim(-0.7, y - 0.6)
ax.text(ax.get_xlim()[1], 4.6, "24 h", ha="right", va="bottom", fontsize=5.5)
ax.text(ax.get_xlim()[1], 10.5, "2 weeks", ha="right", va="bottom", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-17)

# ---------------------------------------------------------------- C: MIX-Seq lines with CFB reads
ax = mm_axes(fig, 120, 15, 20, 41)
style_axes(ax, grid=True)
S = pd.read_csv(RES / "mixseq_summary.tsv", sep="\t").set_index("comparison")
comps = [("tram_expt3", "Tram. 3"), ("tram_expt1", "Tram. 1"), ("tram_expt10", "Tram. 10"), ("dab_expt3", "Dab. 3")]
for i, (k, lab) in enumerate(comps):
    up, nz = S.loc[k, "lines_up"], S.loc[k, "lines_with_reads"]
    ax.bar([i], [up / nz], width=0.7, color=PAL["magenta"] if k.startswith("tram") else PAL["mid"], lw=0)
ax.axhline(0.5, color=INK, lw=0.5, ls=(0, (2, 1.5)))
ax.set_ylim(0, 1)
ax.set_xticks(range(len(comps)))
ax.set_xticklabels([l for _, l in comps], rotation=35, ha="right", rotation_mode="anchor")
ax.set_ylabel("Share of lines with a rise")
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: MIX-Seq count test, experiment 3
ax = mm_axes(fig, 151, 15, 18, 41)
style_axes(ax, grid=True)
r = pd.read_csv(RES / "mixseq_counts_TvsD.tsv", sep="\t")
tot = r["cfb_drug"] + r["cfb_ctrl"]
pc = r["line"].str.contains("PANCREAS")
ax.scatter(r["expected_share"], r["observed_share"], s=3 + 1.2 * tot, color=np.where(pc, PAL["magenta"], PAL["blue"]),
           lw=0.4, edgecolor="white", zorder=3)
ax.plot([0, 1], [0, 1], color=INK, lw=0.5, ls=(0, (2, 1.5)))
ax.set_xlim(0.15, 0.5)
ax.set_ylim(0, 1.05)
ax.set_xlabel("Expected share")
ax.set_ylabel(f"Trametinib share of {gene('CFB')} UMIs")
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
(A / "figures").mkdir(exist_ok=True)
save(fig, str(A / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
