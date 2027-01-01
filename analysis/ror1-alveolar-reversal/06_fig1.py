"""Figure 1: ROR1 in human and mouse alveolar type 1 and type 2 cells.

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


def logaxis(ax, which, floor, top, ticks, labels):
    getattr(ax, f"set_{which}scale")("log")
    getattr(ax, f"set_{which}lim")(floor / 1.5, top)
    getattr(ax, f"set_{which}ticks")(ticks)
    getattr(ax, f"set_{which}ticklabels")(labels)
    ax.minorticks_off()


fig = new_figure(height_mm=100)

# ------------------------------------------------------------------ A: GSE136831 donors, AT2 vs AT1
ax = mm_axes(fig, 14, 59, 48, 34)
style_axes(ax)
d = pd.read_csv(RES / "gse136831_donors.tsv", sep="\t")
d = d[(d.n_at1 >= 10) & (d.n_at2 >= 10)]
FA = 3
for x0, dz in enumerate(["Control", "COPD", "IPF"]):
    q = d[d.disease == dz]
    for _, r_ in q.iterrows():
        a1, a2 = max(r_.ROR1_at1, FA), max(r_.ROR1_at2, FA)
        ax.plot([x0 - 0.17, x0 + 0.17], [a2, a1], color=PAL["mid"], lw=0.5, zorder=2)
    ax.scatter(np.full(len(q), x0 - 0.17), q.ROR1_at2.clip(lower=FA), s=7, marker="s", fc="white", ec=HUMAN, lw=0.6,
               zorder=3)
    ax.scatter(np.full(len(q), x0 + 0.17), q.ROR1_at1.clip(lower=FA), s=7, marker="o", fc=HUMAN, ec=HUMAN, lw=0.4,
               zorder=3)
# no donor value lies below the floor (the lowest is about 37 CPM), so the axis carries no zero tick
if min(d.ROR1_at1.min(), d.ROR1_at2.min()) < FA:
    raise SystemExit("panel A: a donor value lies below the axis floor")
logaxis(ax, "y", FA, 3000, [10, 100, 1000], ["10", "100", "1,000"])
ax.set_xticks([0, 1, 2])
ax.set_xticklabels([f"{dz}\n(AT2, AT1)" for dz in ["Control", "COPD", "IPF"]])
ax.set_xlim(-0.55, 2.55)
ax.set_ylabel(f"{gene('ROR1')} per donor (CPM)")
panel_letter(fig, ax, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: other human datasets, per donor group
ax = mm_axes(fig, 76, 59, 34, 34)
style_axes(ax)
h = pd.read_csv(RES / "census_human_donors.tsv", sep="\t")
h = h[h.counted]                      # each donor once (see 04_tables.py)
FB = 1
for susp, mk, fc, lab in [("cell", "o", HUMAN, "Cells"), ("nucleus", "^", "white", "Nuclei")]:
    q = h[h.suspension == susp]
    ax.scatter(q.ROR1_at2.clip(lower=FB), q.ROR1_at1.clip(lower=FB), s=7, marker=mk, fc=fc, ec=HUMAN, lw=0.5,
               zorder=3, label=lab)
ax.plot([FB / 1.5, 1e4], [FB / 1.5, 1e4], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
# no donor value lies below 1 CPM, so the lowest tick is 1, not a zero floor
if min(h.ROR1_at1.min(), h.ROR1_at2.min()) < FB:
    raise SystemExit("panel B: a donor value lies below the axis floor")
logaxis(ax, "x", FB, 1e4, [FB, 10, 100, 1000], ["1", "10", "100", "1,000"])
logaxis(ax, "y", FB, 1e4, [FB, 10, 100, 1000], ["1", "10", "100", "1,000"])
ax.set_xlabel(f"AT2 {gene('ROR1')} (CPM)")
ax.set_ylabel(f"AT1 {gene('ROR1')} (CPM)")
ax.legend(loc="upper left", handletextpad=0.1)
panel_letter(fig, ax, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: mouse pooled groups
ax = mm_axes(fig, 137, 59, 33, 34)
style_axes(ax)
m = N["census_mouse"]
rows = [("Post-flu, uninjured", "postflu_normal_adult"), ("Post-flu, infected", "postflu_influenza_adult"),
        ("LungMAP, adult", "lungmap_normal_adult"), ("LungMAP, young", "lungmap_normal_young"),
        ("Mouse embryos", "embryo_normal_young")]
FC = 0.3
for i, (lab, key) in enumerate(rows):
    e = m[key]
    a1, a2 = max(e["at1"]["cpm"], FC), max(e["at2"]["cpm"], FC)
    ax.plot([a2, a1], [i, i], color=PAL["mid"], lw=0.6, zorder=2)
    ax.scatter([a1], [i], s=12, marker="o", fc=MOUSE, ec=MOUSE, lw=0.6, zorder=3)
    ax.scatter([a2], [i], s=12, marker="s", fc="white", ec=MOUSE, lw=0.7, zorder=3)
logaxis(ax, "x", FC, 2000, [FC, 1, 10, 100, 1000], ["0", "1", "10", "100", "1,000"])
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_xlabel(f"{gene('Ror1')} (CPM)")
ax.scatter([], [], s=12, marker="o", fc=MOUSE, ec=MOUSE, label="AT1")
ax.scatter([], [], s=12, marker="s", fc="white", ec=MOUSE, label="AT2")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
panel_letter(fig, ax, "C", dx_mm=-26)

# ------------------------------------------------------------------ D: mouse animals or stage groups
ax = mm_axes(fig, 14, 10, 40, 34)
style_axes(ax)
an = pd.read_csv(RES / "census_mouse_animals.tsv", sep="\t")
FD = 0.3
for ds, mk, lab in [("Mouse Post-Flu Time Series", "o", "Post-flu"),
                    ("Developmental single-cell atlas of the murine lung", "s", "LungMAP"),
                    ("Whole dataset: Raw counts only", "^", "Embryos")]:
    q = an[an.dataset == ds]
    ax.scatter(q.Ror1_at2.clip(lower=FD), q.Ror1_at1.clip(lower=FD), s=8, marker=mk, fc="white", ec=MOUSE, lw=0.6,
               zorder=3, label=lab)
ax.plot([FD / 1.5, 3000], [FD / 1.5, 3000], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
logaxis(ax, "x", FD, 3000, [FD, 1, 10, 100, 1000], ["0", "1", "10", "100", "1,000"])
logaxis(ax, "y", FD, 3000, [FD, 1, 10, 100, 1000], ["0", "1", "10", "100", "1,000"])
ax.set_xlabel(f"AT2 {gene('Ror1')} (CPM)")
ax.set_ylabel(f"AT1 {gene('Ror1')} (CPM)")
ax.legend(loc="upper left", handletextpad=0.1)
panel_letter(fig, ax, "D", dx_mm=-11)

# ------------------------------------------------------------------ E: sorted mouse cells (GSE148487)
ax = mm_axes(fig, 76, 10, 34, 34)
style_axes(ax)
s = pd.read_csv(RES / "gse148487_sorted.tsv", sep="\t")
stages = ["e15.5", "e18.5", "P4", "adult"]
for i, st in enumerate(stages):
    for srt, dx, mk, fc in [("Hopx", 0.12, "o", MOUSE), ("Sftpc", -0.12, "s", "white")]:
        v = s[(s.stage == st) & (s["sort"] == srt)].Ror1.values
        ax.scatter(np.full(len(v), i + dx), v, s=10, marker=mk, fc=fc, ec=MOUSE, lw=0.6, zorder=3)
ax.set_xticks(range(len(stages)))
ax.set_xticklabels(["E15.5", "E18.5", "P4", "Adult"])
ax.set_xlim(-0.5, len(stages) - 0.5)
ax.set_ylabel(f"{gene('Ror1')} (log2, as deposited)")
ax.scatter([], [], s=10, marker="o", fc=MOUSE, ec=MOUSE, label="AT1 sort")
ax.scatter([], [], s=10, marker="s", fc="white", ec=MOUSE, label="AT2 sort")
ax.legend(loc="lower left", handletextpad=0.1)
panel_letter(fig, ax, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: background over orthologs
ax = mm_axes(fig, 137, 10, 33, 34)
style_axes(ax)
b = pd.read_csv(RES / "background_genes.tsv", sep="\t")
b = b[b.expr_5]
mx = (b.m_postflu_log2 + b.m_lungmap_log2) / 2
ax.scatter(b.h_log2, mx, s=1.2, c=PAL["mid"], lw=0, rasterized=True, zorder=2)
x = b[b.human == "ROR1"]
if len(x):
    xv, yv = float(x.h_log2.iloc[0]), float(((x.m_postflu_log2 + x.m_lungmap_log2) / 2).iloc[0])
    ax.scatter([xv], [yv], s=14, fc=HUMAN, ec=INK, lw=0.4, zorder=4)
    ax.annotate(gene("ROR1"), (xv, yv), xytext=(4, 0), textcoords="offset points", va="center")
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xticks([-5, 0, 5])
ax.set_yticks([-5, 0, 5])
ax.set_xlabel("Human AT1 / AT2 (log2)")
ax.set_ylabel("Mouse AT2 / AT1 (log2)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / "ror1-alveolar-reversal"
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig1.png")
print("wrote", out)
