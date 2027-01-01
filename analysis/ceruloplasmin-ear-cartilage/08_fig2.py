"""Figure 2: the spiny-mouse RNA evidence is mixed. Reads results/ and numbers.json only."""
import json
import shutil

import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SITE
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

N = json.load(open(HERE / "numbers.json"))
MUS, ACO = PAL["blue"], PAL["violet"]
fig = new_figure(height_mm=52)
W, Y, H = 27, 11, 34

# A: bulk ear RNA (Gawriluk)
ax = mm_axes(fig, 12, Y, W, H)
style_axes(ax)
g = N["gawriluk"]["CP"]
days = [0, 5, 10, 15, 20]
for sp, col, lab in [("acomys", ACO, "Spiny mouse"), ("mus", MUS, "Laboratory mouse")]:
    ax.plot(days, [0] + [g[f"{sp}_d{d}"] for d in days[1:]], color=col, marker="o", ms=2.5, lw=0.9, label=lab)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks(days)
ax.set_xlabel("Day after injury")
ax.set_ylabel(f"{gene('CP')} change from day 0 (log2)")
ax.set_ylim(-2.2, 2.2)
ax.legend(loc="upper right", bbox_to_anchor=(1.02, 1.08))
panel_letter(fig, ax, "A", dx_mm=-10)

# B, C: second single-cell series, whole tissue (CP, then MMP3 as injury control)
lib = pd.read_csv(RES / "gse182141_libraries.tsv", sep="\t")
for k, (col_name, label, letter) in enumerate([("cp_cpm_all", "CP", "B"), ("mmp3_cpm_all", "MMP3", "C")]):
    ax = mm_axes(fig, 12 + (W + 13) * (k + 1), Y, W, H)
    style_axes(ax)
    for sp, col in [("Aco", ACO), ("Mus", MUS)]:
        d = lib[lib.species == sp].sort_values("day")
        v = np.log2(d[col_name].to_numpy() + 5)
        ax.plot(d.day, v - v[0], color=col, marker="o", ms=2.5, lw=0.9)
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.set_xticks([0, 3, 5, 10, 15])
    ax.set_xlabel("Day after injury")
    ax.set_ylabel(f"{gene(label)} change from day 0 (log2)")
    if label == "CP":
        ax.set_ylim(-2.2, 2.2)
    panel_letter(fig, ax, letter, dx_mm=-10)

# D: day-15 healing ear, depositors' cell types
ax = mm_axes(fig, 12 + (W + 13) * 3, Y, W + 6, H)
style_axes(ax)
d15 = N["gse224433"]
cts = [("Chondrocytes", "Chondro-\ncytes"), ("Fibroblasts", "Fibro-\nblasts"), ("Endothelium", "Endo-\nthelium"),
       ("all", "All cells")]
x = np.arange(len(cts))
ax.bar(x - 0.19, [d15[f"Aco_control_{c}"]["cp_cpm"] for c, _ in cts], 0.36, color=ACO)
ax.bar(x + 0.19, [d15[f"Mus_control_{c}"]["cp_cpm"] for c, _ in cts], 0.36, color=MUS)
ax.set_xticks(x, [l for _, l in cts])
ax.set_ylabel(f"{gene('CP')} at day 15 (CPM)")
panel_letter(fig, ax, "D", dx_mm=-10)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
