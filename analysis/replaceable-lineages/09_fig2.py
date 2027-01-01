"""Figure 2: why the strict-rule census failed its calibration, and why CUZD1 does not count for pancreas.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from common import REPO, HERE, RES, FIG, SITE, CONTROLS_POS, CONTROLS_NEG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import (PAL, INK, SEQ_BLUE, new_figure, mm_axes, style_axes, panel_letter, gene, audit_text,  # noqa
                      save)

N = json.load(open(HERE / "numbers.json"))
CAL = N["calibration"]
MAG, BLUE, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(62)

# ------------------------------------------------------------------ (A) controls: vital maximum against lineage maximum
ax = mm_axes(fig, 12, 11, 40, 46)
style_axes(ax)
ctl = pd.read_csv(RES / "control_genes.tsv", sep="\t")
ctl = ctl[ctl.gene.isin(list(CONTROLS_POS) + CONTROLS_NEG) & (ctl.stomach_replaceable == False)]  # noqa: E712
lo, hi = 1, 20000
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(lo, hi)
ax.set_ylim(lo, hi)
x = np.array([lo, hi])
from matplotlib.patches import Polygon  # noqa: E402
ax.add_patch(Polygon([(lo, 10), (2, 10), (20, 100), (20, hi), (lo, hi)], closed=True, fc=PAL["faint"], ec="none",
                     zorder=0))   # qualifying region: vital <= 20, lineage >= 10 and >= 5 x vital
ax.plot(x, 5 * x, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.axvline(20, color=PAL["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
offs = {"CD19": (1.0, 0.62, "center"), "MS4A1": (0.85, 1.55, "right"), "TNFRSF17": (1.3, 0.66, "left"),
        "GPRC5D": (1.0, 0.62, "center"), "KLK2": (1.0, 1.55, "center"), "ERBB2": (1.25, 0.8, "left"),
        "MSLN": (1.2, 1.35, "left"), "FOLR1": (1.15, 0.7, "left"), "FOLH1": (1.2, 1.15, "left"),
        "CA9": (0.8, 0.7, "right"), "GUCY2C": (1.2, 0.8, "left"), "EPCAM": (1.0, 0.62, "center")}
for r in ctl.itertuples():
    pos = r.control == "positive"
    col = MAG if pos else GREY
    xv = max(r.vital_sc_max, lo * 1.05)
    if pos:   # open marker: the bulk-tissue maximum that the strict rule also checked
        xb = max(r.vital_bulk_max, lo * 1.05)
        ax.plot([xv, xb], [r.lineage_max, r.lineage_max], color=col, lw=0.5, zorder=2)
        ax.scatter([xb], [r.lineage_max], s=12, facecolor="white", edgecolor=col, lw=0.7, zorder=3)
    ax.scatter([xv], [r.lineage_max], s=12, color=col, lw=0, zorder=4)
    fx, fy, ha = offs[r.gene]
    ax.text(xv * fx, r.lineage_max * fy, gene(r.gene), fontsize=5, ha=ha, va="center")
ax.set_xlabel("Highest in a vital cell type (nCPM)")
ax.set_ylabel("Highest in its own lineage (nCPM)")
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.5, mfc=MAG, mec=MAG, label="Clinical lineage antigen"),
                   Line2D([], [], ls="", marker="o", ms=3.5, mfc="white", mec=MAG, mew=0.7,
                          label="Same, bulk tissue (nTPM)"),
                   Line2D([], [], ls="", marker="o", ms=3.5, mfc=GREY, mec=GREY, label="Shared with vital tissue")],
          loc="lower right", bbox_to_anchor=(1.02, 0.0), fontsize=5)
panel_letter(fig, ax, "A", dx_mm=-11)

# ------------------------------------------------------------------ (B) CUZD1 tracks acinar tissue in pancreatic tumours
pa = pd.read_csv(RES / "paad_tumours.tsv", sep="\t")
ax = mm_axes(fig, 66, 11, 30, 46)
style_axes(ax)
has = pa.purity.notna()
cmap_cols = SEQ_BLUE[1:]
bins = [0, 0.2, 0.35, 0.5, 0.65, 0.8, 1.01]
k = np.clip(np.digitize(pa.purity.fillna(-1), bins) - 1, 0, len(cmap_cols) - 1)
ax.scatter(pa.PRSS1[~has], pa.CUZD1[~has], s=5, facecolor="white", edgecolor=GREY, lw=0.4, zorder=2)
ax.scatter(pa.PRSS1[has], pa.CUZD1[has], s=6, c=[cmap_cols[i] for i in k[has.values]], lw=0, zorder=3)
ax.axhline(8, color=PAL["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
ax.set_xlabel(f"{gene('PRSS1')}, log2 expression")
ax.set_ylabel(f"{gene('CUZD1')}, log2 expression")
ax.set_xlim(left=min(0, pa.PRSS1.min()) - 0.5)
ax.set_ylim(-0.5, max(pa.CUZD1.max(), 12) + 0.5)
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3, mfc=cmap_cols[0], mec=cmap_cols[0], label="Purity < 0.2"),
                   Line2D([], [], ls="", marker="o", ms=3, mfc=cmap_cols[-1], mec=cmap_cols[-1],
                          label="Purity ≥ 0.8")], loc="upper left", fontsize=5, bbox_to_anchor=(0.0, 1.04))
panel_letter(fig, ax, "B", dx_mm=-9)

# ------------------------------------------------------------------ (C) correlation with acinar genes
ph = pd.read_csv(RES / "tumor_intrinsic.tsv", sep="\t", dtype={"code": str})
pp = ph[ph.cohort == "PAAD"].set_index("gene")
genes = ["CUZD1", "KISS1R", "CLDN18", "PTPRC"]
ax = mm_axes(fig, 110, 11, 24, 46)
style_axes(ax)
yy = np.arange(len(genes))[::-1]
mk = {"PRSS1": "o", "CPA1": "s", "CELA3A": "D"}
for yi, g in zip(yy, genes):
    vals = [pp.loc[g, "spearman_vs_" + a] for a in mk]
    ax.plot([min(vals), max(vals)], [yi, yi], color=GREY, lw=0.6, zorder=1)
    for a, v in zip(mk, vals):
        ax.scatter([v], [yi], s=9, marker=mk[a], color=MAG if g == "CUZD1" else BLUE, lw=0, zorder=3)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks(yy)
ax.set_yticklabels([gene(g) for g in genes])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.3, 1.0)
ax.set_ylim(-0.6, len(genes) - 0.4)
ax.set_xlabel("Spearman ρ with acinar genes")
ax.legend(handles=[Line2D([], [], ls="", marker=m, ms=3, mfc=INK, mec=INK, label=gene(a)) for a, m in mk.items()],
          loc="lower right", fontsize=5, bbox_to_anchor=(1.02, 0.1))
panel_letter(fig, ax, "C", dx_mm=-11)

# ------------------------------------------------------------------ (D) positive fraction in all and in purer tumours
ax = mm_axes(fig, 146, 11, 22, 46)
style_axes(ax)
for g, col in [("CUZD1", MAG), ("CLDN18", BLUE), ("KISS1R", BLUE)]:
    a, b = pp.loc[g, "frac_pos"] * 100, pp.loc[g, "frac_pos_purity_ge0_5"] * 100
    ax.plot([0, 1], [a, b], color=col, lw=0.8, zorder=2)
    ax.scatter([0, 1], [a, b], s=10, color=col, lw=0, zorder=3)
    ax.text(1.12, b, gene(g), fontsize=5.5, va="center", ha="left")
ax.set_xticks([0, 1])
ax.set_xticklabels(["All", "Purity\n≥ 0.5"])
ax.set_xlim(-0.25, 1.6)
ax.set_ylim(0, 100)
ax.set_ylabel("Pancreatic tumors positive (%)")
panel_letter(fig, ax, "D", dx_mm=-11)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
