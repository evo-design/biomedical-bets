"""Figure 1: CD38 RNA in alveolar type 2 cells and vascular endothelium of human and mouse lungs.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
HUMAN, MOUSE = PAL["magenta"], PAL["blue"]
FLOOR = 0.3


def fl(v):
    return max(v, FLOOR)


def logx(ax, top=1000):
    ax.set_xscale("log")
    ax.set_xlim(FLOOR / 1.6, top * 1.6)
    ticks = [FLOOR, 1, 10, 100, 1000]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["0", "1", "10", "100", "1,000"])
    ax.minorticks_off()


fig = new_figure(height_mm=92)

# ------------------------------------------------------------------ A: human cell groups
CATS = ["AT2", "AT1", "Blood vessel endothelium", "Lymphatic endothelium", "B or plasma cells"]
ax = mm_axes(fig, 40, 52, 38, 33)
style_axes(ax)
hu = N["human"]
series = [("GSE136831", {"AT2": "ATII", "AT1": "ATI", "Blood vessel endothelium": "VE_all",
                         "Lymphatic endothelium": "Lymphatic", "B or plasma cells": "B_Plasma"}, -0.13, "o"),
          ("GSE135893", {"AT2": "AT2", "AT1": "AT1", "Blood vessel endothelium": "Endothelial Cells",
                         "Lymphatic endothelium": "Lymphatic Endothelial Cells", "B or plasma cells": "Plasma Cells"},
           0.13, "s")]
for study, m, dy, mk in series:
    for i, c in enumerate(CATS):
        for cond, fc in [("Control", HUMAN), ("IPF", "white")]:
            k = f"{study}|{m[c]}|{cond}"
            if k in hu:
                ax.scatter([fl(hu[k]["cpm"])], [i + dy], s=11, marker=mk, fc=fc, ec=HUMAN, lw=0.6, zorder=3)
logx(ax)
ax.set_yticks(range(len(CATS)))
ax.set_yticklabels(CATS)
ax.set_ylim(len(CATS) - 0.5, -0.5)
ax.set_xlabel(f"Human {gene('CD38')} (CPM)")
ax.scatter([], [], s=11, marker="o", fc=HUMAN, ec=HUMAN, label="Adams et al.")
ax.scatter([], [], s=11, marker="s", fc=HUMAN, ec=HUMAN, label="Habermann et al.")
ax.scatter([], [], s=11, marker="o", fc="white", ec=HUMAN, label="IPF (open)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, columnspacing=0.6, handletextpad=0.1)
panel_letter(fig, ax, "A", dx_mm=-38)

# ------------------------------------------------------------------ B: mouse cell groups
MC = ["AT2", "Blood vessel endothelium", "B cells"]
ax = mm_axes(fig, 128, 52, 38, 33)
style_axes(ax)
mo = N["mouse"]
mseries = [("Tabula Muris FACS", "adult", "o", -0.24), ("Tabula Muris droplet", "adult", "s", -0.08),
           ("Strunz WholeLung", "PBS", "^", 0.08), ("Angelidis", "3m", "D", 0.24)]
mm = {"AT2": "AT2", "Blood vessel endothelium": "endothelium", "B cells": "B cells"}
inj = {"Strunz WholeLung": "bleomycin", "Angelidis": "24m"}
for study, cond, mk, dy in mseries:
    for i, c in enumerate(MC):
        k = f"{study}|{mm[c]}|{cond}"
        ax.scatter([fl(mo[k]["cpm"])], [i + dy], s=10, marker=mk, fc=MOUSE, ec=MOUSE, lw=0.6, zorder=3)
        if study in inj:
            k2 = f"{study}|{mm[c]}|{inj[study]}"
            ax.scatter([fl(mo[k2]["cpm"])], [i + dy], s=10, marker=mk, fc="white", ec=MOUSE, lw=0.6, zorder=3)
logx(ax)
ax.set_yticks(range(len(MC)))
ax.set_yticklabels(MC)
ax.set_ylim(len(MC) - 0.5, -0.5)
ax.set_xlabel(f"Mouse {gene('Cd38')} (CPM)")
for lab, mk in [("TM Smart-seq2", "o"), ("TM 10x", "s"), ("Strunz", "^"), ("Angelidis", "D")]:
    ax.scatter([], [], s=10, marker=mk, fc=MOUSE, ec=MOUSE, label=lab)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, columnspacing=0.8, handletextpad=0.05)
panel_letter(fig, ax, "B", dx_mm=-36)

# ------------------------------------------------------------------ C: human donors, AT2 vs vascular endothelium
ax = mm_axes(fig, 14, 9, 74, 30)
style_axes(ax)
d = pd.read_csv(RES / "human_donors.tsv", sep="\t")
d = d[d.n_cells >= 10]
groups = [("GSE136831", "Control", "Adams\ncontrol"), ("GSE136831", "IPF", "Adams\nIPF"),
          ("GSE135893", "Control", "Habermann\ncontrol"), ("GSE135893", "IPF", "Habermann\nIPF")]
for x0, (study, cond, _) in enumerate(groups):
    q = d[(d.study == study) & (d.condition == cond)].pivot(index="donor", columns="group", values="cpm").dropna()
    for _, r_ in q.iterrows():
        ax.plot([x0 - 0.17, x0 + 0.17], [fl(r_.ATII), fl(r_.VE_all)], color=PAL["mid"], lw=0.5, zorder=2)
    ax.scatter(np.full(len(q), x0 - 0.17), q.ATII.clip(lower=FLOOR), s=6, marker="o", fc=HUMAN, ec=HUMAN, lw=0.4,
               zorder=3)
    ax.scatter(np.full(len(q), x0 + 0.17), q.VE_all.clip(lower=FLOOR), s=6, marker="s", fc="white", ec=HUMAN,
               lw=0.6, zorder=3)
ax.set_yscale("log")
ax.set_ylim(FLOOR / 1.6, 1600)
ax.set_yticks([FLOOR, 1, 10, 100, 1000])
ax.set_yticklabels(["0", "1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[2] for g in groups])
ax.set_xlim(-0.55, len(groups) - 0.45)
ax.set_ylabel(f"{gene('CD38')} per donor (CPM)")
ax.scatter([], [], s=6, marker="o", fc=HUMAN, ec=HUMAN, label="AT2")
ax.scatter([], [], s=6, marker="s", fc="white", ec=HUMAN, label="Vascular endothelium")
ax.legend(loc="upper right", ncol=2, columnspacing=0.8, handletextpad=0.1)
panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: reciprocal pattern over orthologs
ax = mm_axes(fig, 116, 9, 50, 30)
style_axes(ax)
g = pd.read_csv(RES / "background_genes.tsv", sep="\t")
g = g[g.h_at2 >= 50]
hx = np.log2((g.h_ve + 1) / (g.h_at2 + 1))
m_at2 = (g.m_FACS_at2 + g.m_droplet_at2) / 2
m_en = (g.m_FACS_endo + g.m_droplet_endo) / 2
my = np.log2((m_en + 1) / (m_at2 + 1))
ax.scatter(hx, my, s=1.2, c=PAL["mid"], lw=0, rasterized=True, zorder=2)
c = g.human == "CD38"
ax.scatter(hx[c], my[c], s=14, fc=HUMAN, ec=INK, lw=0.4, zorder=4)
ax.annotate(gene("CD38"), (float(hx[c].iloc[0]), float(my[c].iloc[0])), xytext=(4, 0), textcoords="offset points",
            va="center")
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xlabel("Human vascular endothelium / AT2 (log2)")
ax.set_ylabel("Mouse endothelium / AT2 (log2)")
lim = 12
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ax.set_xticks([-10, -5, 0, 5, 10])
ax.set_yticks([-10, -5, 0, 5, 10])
panel_letter(fig, ax, "D", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / "cd38-lung-endothelium"
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig1.png")
print("wrote", out)
