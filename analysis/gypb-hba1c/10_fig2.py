#!/usr/bin/env python3
"""Figure 2: type 2 diabetes codes per SD of HbA1c for the GYPB-region allele against red-cell and glycaemic variants,
in MVP, FinnGen and UK Biobank. Reads results/lookups.tsv and results/tests.json only."""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
L = pd.read_csv(RES / "lookups.tsv", sep="\t")
T = json.loads((RES / "tests.json").read_text())
GYPB, LEAD = "rs7679687", "rs13134327"
CLS_COL = {"test": PAL["magenta"], "comparison": PAL["ink2"], "red cell": PAL["blue"], "glycaemic": PAL["sage"]}
ORDER = [(GYPB, "rs7679687"), (LEAD, "rs13134327"), ("rs113373052", gene("FN3K")), ("pooled", "Red-cell pooled"),
         ("rs17476364", gene("HK1")), ("rs857691", gene("SPTA1")), ("rs4737009", gene("ANK1")),
         ("rs4607517", gene("GCK")), ("rs10830963", gene("MTNR1B")), ("rs7903146", gene("TCF7L2"))]

fig = new_figure(height_mm=50)
BOT, H = 11, 34
for j, (name, x0) in enumerate((("MVP", 22), ("FinnGen", 80), ("UK Biobank", 138))):
    P = T["t2d_per_sd_hba1c"][name]
    ax = mm_axes(fig, x0, BOT, 32, H)
    for i, (v, lab) in enumerate(ORDER):
        if v == "pooled":
            m = P["red_cell_pooled"]
            r, se, col, mk, mfc = m["ratio"], m["se"], PAL["blue_dark"], "D", PAL["blue_dark"]
        else:
            m = P["variants"][v]
            cls = L[L.variant == v].cls.iloc[0]
            r, se, col = m["ratio"], m["se"], CLS_COL[cls]
            mk, mfc = ("s", "white") if v == LEAD else ("o", col)
        ax.plot([r - 1.959964 * se, r + 1.959964 * se], [-i, -i], color=col, lw=0.8)
        ax.plot(r, -i, mk, ms=2.8, color=col, mfc=mfc, mew=0.7)
    ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
    ax.set_yticks([-i for i in range(len(ORDER))])
    ax.set_yticklabels([lab for _, lab in ORDER] if j == 0 else [])
    ax.set_ylim(-len(ORDER) + 0.4, 0.6)
    ax.set_xlim(-0.8, 3.6)
    ax.set_xticks([0, 1, 2, 3])
    ax.set_xlabel("T2D log OR per SD HbA1c")
    ax.set_title(name, fontsize=7, pad=3)
    style_axes(ax)
    panel_letter(fig, ax, "ABC"[j], dx_mm=-20 if j == 0 else -5)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig2"))
site = REPO / "site" / "assets" / "figures" / "gypb-hba1c"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig2.png", site / "fig2.png")
print("wrote", out / "fig2.png")
