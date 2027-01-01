"""Figure 1: ASGR1 and ASGR2 in human and mouse blood cells, with liver controls.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
L = pd.read_csv(RES / "expression_long.tsv", sep="\t")
R = pd.read_csv(RES / "classical_monocyte_ranks.tsv", sep="\t")
M = pd.read_csv(RES / "mouse_myeloid.tsv", sep="\t")
Q = pd.read_csv(RES / "rank_pairs_onek1k_immgen.tsv", sep="\t")
MOUSE, HUMAN = PAL["blue"], PAL["magenta"]
MOUSE_L, HUMAN_L = PAL["blue_light"], PAL["magenta_light"]
val = lambda ds, ct, g, col="value": float(L[(L.dataset == ds) & (L.celltype == ct) & (L.gene == g)][col].iloc[0])

fig = new_figure(height_mm=108)

# ------------------------------------------------------------------ A, B: one human and one mouse atlas
rows = [("Classical monocytes", "classical monocyte", "classical monocyte"),
        ("Non-classical monocytes", "non-classical monocyte", "non-classical monocyte"),
        ("Dendritic cells", "myeloid DC", "cDC2"), ("Plasmacytoid DCs", "pDC", "pDC"),
        ("Neutrophils", "neutrophil", "neutrophil"), ("Naive CD4 T cells", "naive CD4 T", "naive CD4 T"),
        ("Naive B cells", "naive B", "naive B"), ("NK cells", "NK", "NK")]
y = np.arange(len(rows))[::-1]
h = 0.36
for k, (ds, species, x0, unit, xmax) in enumerate([("HPA", "human", 30, "nTPM", 130),
                                                  ("ImmGen RNA-seq", "mouse", 72, "CPM", 130)]):
    ax = mm_axes(fig, x0, 62, 34, 40)
    style_axes(ax)
    c1, c2 = (HUMAN, HUMAN_L) if species == "human" else (MOUSE, MOUSE_L)
    for yi, (lab, cth, ctm) in zip(y, rows):
        ct = cth if species == "human" else ctm
        ax.barh(yi + h / 2, val(ds, ct, "ASGR1"), h, color=c1, ec=INK, lw=0.3)
        ax.barh(yi - h / 2, val(ds, ct, "ASGR2"), h, color=c2, ec=INK, lw=0.3)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows] if k == 0 else [])
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlim(0, xmax)
    ax.set_xlabel(f"{'Human' if k == 0 else 'Mouse'} level ({unit})")
    ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=c1, ec=INK, lw=0.3, label=gene("ASGR1" if k == 0 else "Asgr1")),
                       Rectangle((0, 0), 1, 1, fc=c2, ec=INK, lw=0.3, label=gene("ASGR2" if k == 0 else "Asgr2"))],
              loc="lower right", bbox_to_anchor=(1.02, 0.0))
    panel_letter(fig, ax, "A" if k == 0 else "B", dx_mm=-29 if k == 0 else -4)

# ------------------------------------------------------------------ C: ASGR1 rank against ASGR2 rank
ax = mm_axes(fig, 126, 62, 40, 40)
style_axes(ax)
ax.scatter(M.Asgr2_rank, M.Asgr1_rank, s=6, fc=MOUSE_L, ec=MOUSE, lw=0.3, zorder=2)
markers = {"HPA": "o", "Monaco": "s", "Schmiedel": "D", "Haemopedia (human)": "^", "GSE60424": "v", "AIDA": "P",
           "OneK1K": "X", "Hao": "h", "ImmGen RNA-seq": "o", "ImmGen array": "s", "Haemopedia (mouse)": "^",
           "Cortada (mouse)": "D"}
for _, q in R.iterrows():
    ax.scatter(q.ASGR2_rank, q.ASGR1_rank, s=13, marker=markers[q.dataset], fc=HUMAN if q.species == "human" else MOUSE,
               ec=INK, lw=0.35, zorder=3)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_yticks([0, 0.5, 1])
ax.set_xlabel(f"Percentile rank of {gene('ASGR2')}")
ax.set_ylabel(f"Percentile rank of {gene('ASGR1')}")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.2, mfc=HUMAN, mec=INK, mew=0.3,
                          label="Human classical monocytes"),
                   Line2D([], [], marker="o", ls="", ms=3.2, mfc=MOUSE, mec=INK, mew=0.3,
                          label="Mouse classical monocytes"),
                   Line2D([], [], marker="o", ls="", ms=2.6, mfc=MOUSE_L, mec=MOUSE, mew=0.3,
                          label="Mouse myeloid populations")],
          loc="upper left", bbox_to_anchor=(0.0, 1.02), handletextpad=0.2, labelspacing=0.25)
panel_letter(fig, ax, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: shared orthologs, human against mouse monocytes
ax = mm_axes(fig, 30, 11, 36, 36)
style_axes(ax)
ax.scatter(Q.human_rank, Q.mouse_rank, s=0.6, fc=PAL["mid"], ec="none", rasterized=True, zorder=1)
ax.plot([0, 1], [0, 1], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=2)
for g in ["ASGR1", "ASGR2"]:
    s = Q[Q.hsym == g].iloc[0]
    ax.scatter([s.human_rank], [s.mouse_rank], s=16, fc=HUMAN, ec=INK, lw=0.4, zorder=3)
    ax.text(s.human_rank - 0.04, s.mouse_rank, gene(g), ha="right", va="center", fontsize=6, zorder=4,
            bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_yticks([0, 0.5, 1])
ax.set_xlabel("Rank in human CD14 monocytes (OneK1K)")
ax.set_ylabel("Rank in mouse Ly6C-high monocytes\n(ImmGen)")
panel_letter(fig, ax, "D", dx_mm=-14)

# ------------------------------------------------------------------ E: liver controls
ax = mm_axes(fig, 100, 11, 66, 36)
style_axes(ax)
floor = 0.05
bars = [("Human hepatocytes", N["hpa_hep_asgr1"], N["hpa_hep_asgr2"], HUMAN, HUMAN_L),
        ("Human monocytes", N["hpa_scmono_asgr1"], N["hpa_scmono_asgr2"], HUMAN, HUMAN_L),
        ("Mouse hepatocytes", N["cortada_hep_asgr1"], N["cortada_hep_asgr2"], MOUSE, MOUSE_L),
        ("Mouse blood monocytes", val("Cortada (mouse)", "classical monocyte", "ASGR1"),
         val("Cortada (mouse)", "classical monocyte", "ASGR2"), MOUSE, MOUSE_L)]
yy = np.arange(len(bars))[::-1]
for yi, (lab, a1, a2, c1, c2) in zip(yy, bars):
    for off, a, c in [(h / 2, a1, c1), (-h / 2, a2, c2)]:
        if a > 0:
            assert a > floor, f"{lab}: value {a} lies below the axis floor {floor}"
            ax.barh(yi + off, a - floor, h, left=floor, color=c, ec=INK, lw=0.3)   # bar spans floor to a
        else:
            ax.scatter([floor * 1.25], [yi + off], s=9, fc="white", ec=c1, lw=0.6, zorder=3)
ax.set_xscale("log")
ax.set_xlim(floor, 3000)
ax.set_xticks([0.1, 1, 10, 100, 1000])
ax.set_xticklabels(["0.1", "1", "10", "100", "1000"])
ax.set_yticks(yy)
ax.set_yticklabels([b[0] for b in bars])
ax.set_ylim(-0.7, len(bars) - 0.3)
ax.set_xlabel("Level (human nCPM, HPA single cell; mouse CPM, one atlas)")
ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=PAL["mid"], ec=INK, lw=0.3, label=gene("ASGR1")),
                   Rectangle((0, 0), 1, 1, fc=PAL["light"], ec=INK, lw=0.3, label=gene("ASGR2")),
                   Line2D([], [], marker="o", ls="", ms=3, mfc="white", mec=MOUSE, mew=0.6, label="Zero counts")],
          loc="lower right", bbox_to_anchor=(1.02, 0.0))
panel_letter(fig, ax, "E", dx_mm=-30)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = REPO / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
print("wrote figures/fig1.png")
