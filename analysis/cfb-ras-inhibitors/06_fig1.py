#!/usr/bin/env python3
"""Figure 1: RAS-MAPK pathway inhibitors raise CFB RNA in most Tahoe-100M cancer cell lines.

Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site folder.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
SITE = A.parents[1] / "site" / "assets" / "figures" / "cfb-ras-inhibitors"
N = json.load(open(A / "numbers.json"))
T = N["tahoe"]

per = pd.read_csv(RES / "tahoe_plate8_perline.tsv", sep="\t", index_col=0)
foc = pd.read_csv(RES / "tahoe_focus_drugs.tsv", sep="\t")
null = pd.read_csv(RES / "tahoe_dmso_null.tsv", sep="\t")

fig = new_figure(height_mm=120)
wells = pd.read_csv(RES / "tahoe_wells.tsv", sep="\t")

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 3, 66, 30, 48)
ax.set_xlim(0, 30)
ax.set_ylim(0, 48)
ax.axis("off")
nodes = [("RAS", 42), ("RAF", 33), ("MEK", 24), ("ERK", 15)]
for name, y in nodes:
    ax.add_patch(FancyBboxPatch((3, y - 2.6), 11, 5.2, boxstyle="round,pad=0.2,rounding_size=1.2",
                                fc=PAL["light"], ec=PAL["ink2"], lw=0.5))
    ax.text(8.5, y, name, ha="center", va="center", fontsize=6)
for (_, y1), (_, y2) in zip(nodes[:-1], nodes[1:]):
    ax.add_patch(FancyArrowPatch((8.5, y1 - 3.0), (8.5, y2 + 3.0), arrowstyle="-|>", mutation_scale=5,
                                 lw=0.6, color=PAL["ink2"]))
# drugs (T-bars) acting on RAS (SOS1, pan-RAS, G12C) and MEK
for y, lab in [(42, "pan-RAS, SOS1,\nKRAS-G12C"), (24, "MEK")]:
    ax.plot([15.2, 18.2], [y, y], color=PAL["magenta"], lw=1.0)
    ax.plot([15.2, 15.2], [y - 1.6, y + 1.6], color=PAL["magenta"], lw=1.0)
    ax.text(18.8, y, lab, ha="left", va="center", fontsize=5.5)
# ERK output and CFB
ax.add_patch(FancyArrowPatch((8.5, 12.0), (8.5, 6.4), arrowstyle="-|>", mutation_scale=5, lw=0.6, color=PAL["ink2"]))
ax.text(8.5, 4.6, f"{gene('DUSP6')} down", ha="center", va="center", fontsize=5.5)
ax.add_patch(FancyArrowPatch((15.0, 15.0), (19.5, 6.4), arrowstyle="-|>", mutation_scale=5, lw=0.6,
                             color=PAL["magenta"], linestyle=(0, (2, 1.5))))
ax.text(22.5, 4.6, f"{gene('CFB')} up", ha="center", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=2.0)

# ---------------------------------------------------------------- B: plate-8 waterfall
ax = mm_axes(fig, 47, 71, 74, 43)
style_axes(ax, grid=True)
t = per.dropna(subset=["trametinib_CFB"]).sort_values("trametinib_CFB", ascending=False)
is_panc = (t["Organ"] == "Pancreas") & (t["cell_name"] != "hTERT-HPNE")
is_kras = (t["kras"].fillna("") != "") & ~is_panc
col = np.where(is_panc, PAL["magenta"], np.where(is_kras, PAL["blue"], PAL["mid"]))
x = np.arange(len(t))
ax.bar(x, t["trametinib_CFB"], width=0.78, color=col, lw=0)
hp = np.where(t["cell_name"].to_numpy() == "hTERT-HPNE")[0]
for i in hp:
    ax.bar([i], [t["trametinib_CFB"].iloc[i]], width=0.78, color="white", ec=PAL["magenta"], lw=0.6)
    ax.annotate("hTERT-HPNE", (i, t["trametinib_CFB"].iloc[i]), xytext=(i + 2, t["trametinib_CFB"].iloc[i] + 1.1),
                fontsize=5.5, ha="left", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
ax.axhline(0, color=INK, lw=0.5)
ax.axhline(T["p8_trametinib_cfb_median"], color=PAL["ink2"], lw=0.6, ls=(0, (2, 1.5)))
ax.set_xlim(-0.8, len(t) - 0.2)
ax.set_xticks([])
ax.set_xlabel(f"Cell lines ({len(t)}), ranked")
ax.set_ylabel(f"{gene('CFB')} change with trametinib (log2)")
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(color=PAL["magenta"], label="Pancreatic cancer"), Patch(color=PAL["blue"], label="Other KRAS-mutant"),
                   Patch(color=PAL["mid"], label="KRAS wild type")], loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "B")

# ---------------------------------------------------------------- C: class-wide doses
ax = mm_axes(fig, 134, 71, 35, 43)
style_axes(ax, grid=True)
doses = [0.05, 0.5, 5.0]
series = [("Trametinib", (1, 2, 3)), ("Trametinib", (10, 11, 12)), ("Trametinib (DMSO_TF solvate)", (7, 8, 9)),
          ("Cobimetinib", (7, 8, 9)), ("Binimetinib", (1, 2, 3)), ("Binimetinib", (10, 11, 12)),
          ("RMC-6236", (1, 2, 3)), ("BI-3406", (1, 2, 3))]
foc["plate_n"] = foc["plate"].str.replace("plate", "").astype(int)


def dose_series(drug, plates):
    s = foc[(foc["drug"] == drug) & foc["plate_n"].isin(plates)].sort_values("dose_uM")
    return s["dose_uM"].to_numpy(), s["CFB_median"].to_numpy()


for drug in ["Dabrafenib", "Encorafenib", "Vemurafenib"]:
    xx, yy = dose_series(drug, (1, 2, 3))
    ax.plot(xx, yy, color=PAL["mid"], lw=0.7, marker="o", ms=2.2, zorder=2)
xx, yy = dose_series("palbociclib", (1, 2, 3))
ax.plot(xx, yy, color=PAL["blue"], lw=0.9, marker="s", ms=2.4, zorder=3)
for drug, plates in series:
    xx, yy = dose_series(drug, plates)
    ax.plot(xx, yy, color=PAL["magenta"], lw=0.8, marker="o", ms=2.2, zorder=4, alpha=0.9)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xscale("log")
ax.set_xticks(doses)
ax.set_xticklabels(["0.05", "0.5", "5"])
ax.minorticks_off()
ax.set_xlim(0.035, 7)
ax.set_ylim(-0.3, 2.55)
ax.set_xlabel("Dose (µM)")
ax.set_ylabel(f"Median {gene('CFB')} change (log2)")
from matplotlib.lines import Line2D  # noqa: E402
ax.legend(handles=[Line2D([], [], color=PAL["magenta"], marker="o", ms=2.2, lw=0.8, label="MEK, pan-RAS, SOS1"),
                   Line2D([], [], color=PAL["mid"], marker="o", ms=2.2, lw=0.7, label="RAF"),
                   Line2D([], [], color=PAL["blue"], marker="s", ms=2.4, lw=0.9, label="Palbociclib")],
          loc="upper left", fontsize=5.5)
panel_letter(fig, ax, "C")

# ---------------------------------------------------------------- D: adagrasib in KRAS-G12C lines
ax = mm_axes(fig, 14, 12, 24, 43)
style_axes(ax, grid=True)
d = per.dropna(subset=["adagrasib_0.5_CFB"])
g12 = d[d["kras"] == "p.G12C"]["adagrasib_0.5_CFB"].to_numpy()
oth = d[d["kras"] != "p.G12C"]["adagrasib_0.5_CFB"].to_numpy()
rng = np.random.default_rng(1)
for i, (v, c) in enumerate([(oth, PAL["mid"]), (g12, PAL["magenta"])]):
    jx = i + rng.uniform(-0.18, 0.18, len(v))
    ax.scatter(jx, v, s=7, color=c, lw=0, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=0.8, zorder=4)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Other", "KRAS\nG12C"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylabel(f"{gene('CFB')} change with adagrasib (log2)")
panel_letter(fig, ax, "D")

# ---------------------------------------------------------------- E, F: every drug well
mk = wells["mapk_class"].fillna("")
core = mk.isin(["MEK", "pan-RAS(ON)", "SOS1"])
cdk = wells["cdk46"].astype(str) == "True"
other = ~core & ~cdk
for letter, xcol, xlab, x0 in [("E", "DUSP6_median", f"Median {gene('DUSP6')} change (log2)", 54),
                               ("F", "PROLIF_median", "Median proliferation-gene change (log2)", 117)]:
    ax = mm_axes(fig, x0, 12, 52, 43)
    style_axes(ax, grid=True)
    ax.scatter(wells.loc[other, xcol], wells.loc[other, "CFB_median"], s=3, color=PAL["mid"], lw=0, alpha=0.7, zorder=2)
    ax.scatter(wells.loc[cdk, xcol], wells.loc[cdk, "CFB_median"], s=9, color=PAL["blue"], marker="s", lw=0, zorder=3)
    ax.scatter(wells.loc[core, xcol], wells.loc[core, "CFB_median"], s=9, color=PAL["magenta"], lw=0, zorder=4)
    ax.axhline(0, color=INK, lw=0.5)
    ax.axvline(0, color=INK, lw=0.5)
    if letter == "E":
        ax.axvline(-1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)))
    ax.set_xlabel(xlab)
    ax.set_ylabel(f"Median {gene('CFB')} change (log2)")
    ax.set_ylim(-1.6, 2.2)
    if letter == "E":
        from matplotlib.lines import Line2D as _L
        ax.legend(handles=[_L([], [], color=PAL["magenta"], marker="o", ls="", ms=3, label="MEK, pan-RAS, SOS1"),
                           _L([], [], color=PAL["blue"], marker="s", ls="", ms=3, label="CDK4/6"),
                           _L([], [], color=PAL["mid"], marker="o", ls="", ms=3, label="Other drugs")],
                  loc="lower left", fontsize=5.5)
    panel_letter(fig, ax, letter, dx_mm=-9)

audit_text(fig)
(A / "figures").mkdir(exist_ok=True)
save(fig, str(A / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
