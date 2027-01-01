#!/usr/bin/env python3
"""Figure 2: the ZNF638-NCOA5 partnership recurs in HAP1 genetic interactions and in proteomics, but the death-receptor
pattern does not appear in HAP1; in proteomics both proteins vary against caspase-8. Reads results/ only."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

c = json.load(open(RES / "compute.json"))
NM = pd.read_csv(RES / "depmap_named.tsv", sep="\t")
GREY = PAL["mid"]
COL = {"NCOA5": PAL["violet"], "PPHLN1": PAL["dusty"], "TASOR": PAL["blue"], "CFLAR": PAL["sage"],
       "TNFRSF10B": PAL["magenta"], "CASP8": PAL["magenta"]}

fig = new_figure(height_mm=58)

# ------------------------------------------------------------------ A: HAP1 profile of ZNF638
t = pd.read_csv(RES / "hap1_profile_ZNF638.tsv", sep="\t").sort_values("rank_pos")
ax = mm_axes(fig, 13, 11, 44, 40)
ax.plot(t.rank_pos, t.r, color=GREY, lw=1.2, zorder=1)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
tt = t.set_index("gene")
for name, tx, ty in [("NCOA5", 2600, 0.52), ("PPHLN1", 2600, 0.43), ("TASOR", 2600, 0.34), ("CASP8", 4200, 0.22),
                     ("TNFRSF10B", 6200, 0.14), ("CFLAR", 7500, 0.06)]:
    x, y = tt.loc[name, "rank_pos"], tt.loc[name, "r"]
    ax.scatter([x], [y], s=14, color=COL[name], zorder=3, lw=0)
    ax.annotate(gene(name), xy=(x, y), xytext=(tx, ty), fontsize=6.5, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ax.set_xlim(-700, len(t) + 700)
ax.set_ylim(min(-0.32, t.r.min() - 0.03), 0.58)   # lower limit from the data: the most negative r is about -0.42
ax.set_xticks([1, 5000, 10000, 15000])
ax.set_xticklabels(["1", "5,000", "10,000", "15,000"])
ax.set_xlabel("Library genes, ranked")
ax.set_ylabel(f"Profile correlation with {gene('ZNF638')}")
ax.set_title("HAP1 genetic interactions", fontsize=7, pad=3)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-11)

# ------------------------------------------------------------------ B, C: the same partners across data sets
DS = [("DepMap, all lines", PAL["violet"]), ("DepMap, CNS lines", PAL["lavender"]), ("HAP1", PAL["dusty"]),
      ("Proteomics", PAL["peach"])]
PARTNERS = ["partner", "CFLAR", "TNFRSF10B", "CASP8"]
LAB = {"CFLAR": "c-FLIP", "TNFRSF10B": "DR5", "CASP8": "Caspase-8"}


def values(q, other):
    rows = {}
    for p in PARTNERS:
        g = other if p == "partner" else p
        v_all = NM[(NM.subset == "all") & (NM["query"] == q) & (NM.partner == g)].r.iloc[0]
        v_cns = NM[(NM.subset == "cns") & (NM["query"] == q) & (NM.partner == g)].r.iloc[0]
        if q == "ZNF638":
            v_hap = c[f"hap1_ZNF638_{g}_r"]
        else:
            v_hap = c["hap1_ZNF638_NCOA5_r"] if g == "ZNF638" else c[f"hap1_NCOA5_{g}_r"]
        a, b = ("ZNF638", "NCOA5") if g in ("ZNF638", "NCOA5") else (q, g)
        v_prot = c[f"prot_{a}_{b}_r"] if c[f"prot_{a}_{b}_n"] >= 100 else np.nan   # c-FLIP: too few samples
        rows[p] = [v_all, v_cns, v_hap, v_prot]
    return rows


def dots(ax, q, other):
    V = values(q, other)
    for i, p in enumerate(PARTNERS):
        for k, (lab, col) in enumerate(DS):
            v = V[p][k]
            if np.isnan(v):
                continue
            x = i + (k - 1.5) * 0.17
            ax.plot([x, x], [0, v], color=col, lw=1.4, solid_capstyle="butt")
            ax.scatter([x], [v], s=9, color=col, lw=0, zorder=3, label=lab if i == 0 else None)
    ax.axhline(0, color=PAL["ink2"], lw=0.5)
    ax.set_xticks(range(len(PARTNERS)))
    ax.set_xticklabels([gene(other)] + [LAB[p] for p in PARTNERS[1:]])
    ax.set_ylim(-0.55, 0.7)
    ax.set_yticks([-0.4, -0.2, 0, 0.2, 0.4, 0.6])
    ax.tick_params(axis="x", length=0)
    ax.set_title(gene(q), fontsize=7, pad=3)
    style_axes(ax)


axB = mm_axes(fig, 77, 11, 38, 40)
dots(axB, "ZNF638", "NCOA5")
axB.set_ylabel("Correlation")
panel_letter(fig, axB, "B", dx_mm=-11)
axC = mm_axes(fig, 122, 11, 38, 40)
dots(axC, "NCOA5", "ZNF638")
axC.set_yticklabels([])
axC.legend(loc="upper right", fontsize=6, bbox_to_anchor=(1.12, 1.02), handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, axC, "C", dx_mm=-4)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", site / "fig2.png")
print("04_fig2: done")
