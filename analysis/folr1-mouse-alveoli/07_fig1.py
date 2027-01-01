"""Figure 1: FOLR1 in lung and kidney of three species, and in human and mouse alveolar cells.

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
HUMAN, MOUSE, RAT = PAL["magenta"], PAL["blue"], PAL["violet_mid"]
rng = np.random.default_rng(1)


def jitter(n, w=0.13):
    return rng.uniform(-w, w, n)


fig = new_figure(height_mm=100)

# ------------------------------------------------------------------ A: whole organs, lung relative to kidney
ax = mm_axes(fig, 14, 59, 48, 34)
style_axes(ax)
s = pd.read_csv(RES / "bulk_samples.tsv", sep="\t")
pos = {("mouse", "lung"): 0, ("mouse", "kidney"): 1, ("rat", "lung"): 2.6, ("rat", "kidney"): 3.6,
       ("human", "lung"): 5.2, ("human", "kidney"): 6.2}
col = {"mouse": MOUSE, "rat": RAT, "human": HUMAN}
floor = 1e-4
for (sp_, organ), x in pos.items():
    v = s[(s.species == sp_) & (s.organ == organ)].value.values
    ref = s[(s.species == sp_) & (s.organ == "kidney")].value.median()
    y = np.maximum(v / ref, floor)
    ax.scatter(x + jitter(len(y)), y, s=3, fc=col[sp_] if organ == "lung" else "white", ec=col[sp_], lw=0.4,
               alpha=0.8, zorder=3)
    ax.plot([x - 0.3, x + 0.3], [np.median(v) / ref] * 2, color=INK, lw=0.9, zorder=4)
ax.set_yscale("log")
ax.set_ylim(floor / 1.6, 20)
ax.set_yticks([1e-4, 1e-3, 1e-2, 1e-1, 1, 10])
ax.set_yticklabels(["0", "0.001", "0.01", "0.1", "1", "10"])
ax.axhline(1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xticks(list(pos.values()))
ax.set_xticklabels(["Lung", "Kidney"] * 3)
for x, lab in [(0.5, "Mouse"), (3.1, "Rat"), (5.7, "Human")]:
    ax.text(x, 1.04, lab, transform=ax.get_xaxis_transform(), ha="center", va="bottom")
ax.set_xlim(-0.6, 6.8)
ax.set_ylabel(f"{gene('FOLR1')} relative to\nmedian kidney")
panel_letter(fig, ax, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: background over orthologs
ax = mm_axes(fig, 76, 59, 34, 34)
style_axes(ax)
o = pd.read_csv(RES / "background_orthologs.tsv", sep="\t")
# ratios beyond the plotted range are drawn at its edges (stated in the caption)
x, y = np.log2(o.h_ratio.clip(1 / 512, 512)), np.log2(o.m_ratio.clip(1 / 2048, 512))
ax.scatter(x, y, s=1.2, c=PAL["mid"], lw=0, rasterized=True, zorder=2)
f = o[o.human == "FOLR1"].iloc[0]
ax.scatter([np.log2(f.h_ratio)], [np.log2(f.m_ratio)], s=14, fc=HUMAN, ec=INK, lw=0.4, zorder=4)
ax.annotate(gene("FOLR1"), (np.log2(f.h_ratio), np.log2(f.m_ratio)), xytext=(4, 1), textcoords="offset points",
            va="center")
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.axhline(np.log2(1 / 50), color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xlim(-9.3, 9.3)
ax.set_ylim(-11.3, 9.3)
ax.set_xticks([-8, -4, 0, 4, 8])
ax.set_yticks([-8, -4, 0, 4, 8])
ax.set_xlabel("Human lung / kidney (log2)")
ax.set_ylabel("Mouse lung / kidney (log2)")
panel_letter(fig, ax, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: mouse alveolar cells, pooled CPM
ax = mm_axes(fig, 137, 59, 33, 34)
style_axes(ax)
g = N["mouse"]["census"]
rows = [("Post-flu, uninjured", "postflu_normal_adult"), ("Post-flu, infected", "postflu_influenza_adult"),
        ("LungMAP, adult", "lungmap_normal_adult"), ("LungMAP, young", "lungmap_normal_young"),
        ("Mouse embryos", "embryo_normal_young")]
floor_c = 0.05
for i, (lab, key) in enumerate(rows):
    for typ, dx, mk in [("at1", -0.12, "o"), ("at2", 0.12, "s")]:
        k = f"{key}_{typ}"
        if k not in g:
            continue
        v = max(g[k]["cpm"], floor_c)
        ax.scatter([v], [i + dx], s=12, marker=mk, fc=MOUSE if typ == "at1" else "white", ec=MOUSE, lw=0.7, zorder=3)
for typ, mk, key in [("AT1", "o", "at1_control_cpm"), ("AT2", "s", "at2_control_cpm")]:
    ax.axvline(N["human_ref"][key], color=HUMAN, lw=0.7, ls="-" if typ == "AT1" else (0, (2, 1.5)), zorder=1)
ax.set_xscale("log")
ax.set_xlim(floor_c / 1.5, 3000)
ax.set_xticks([floor_c, 1, 10, 100, 1000])
ax.set_xticklabels(["0", "1", "10", "100", "1,000"])
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_xlabel(f"{gene('Folr1')} (CPM)")
ax.scatter([], [], s=12, marker="o", fc=MOUSE, ec=MOUSE, label="Mouse AT1")
ax.scatter([], [], s=12, marker="s", fc="white", ec=MOUSE, label="Mouse AT2")
ax.plot([], [], color=HUMAN, lw=0.7, label="Human AT1")
ax.plot([], [], color=HUMAN, lw=0.7, ls=(0, (2, 1.5)), label="Human AT2")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, columnspacing=0.8)
panel_letter(fig, ax, "C", dx_mm=-26)

# ------------------------------------------------------------------ D: GSE136831 donors, AT1 vs AT2
ax = mm_axes(fig, 14, 10, 48, 34)
style_axes(ax)
d = pd.read_csv(RES / "gse136831_donors.tsv", sep="\t")
d = d[(d.n_at1 >= 10) & (d.n_at2 >= 10)]
groups = [("Control", 0), ("COPD", 1), ("IPF", 2)]
floor_d = 3
for dz, x0 in groups:
    q = d[d.disease == dz]
    for _, r_ in q.iterrows():
        a1, a2 = max(r_.FOLR1_at1, floor_d), max(r_.FOLR1_at2, floor_d)
        ax.plot([x0 - 0.17, x0 + 0.17], [a2, a1], color=PAL["mid"], lw=0.5, zorder=2)
        ax.scatter([x0 - 0.17], [a2], s=7, marker="s", fc="white", ec=HUMAN, lw=0.6, zorder=3)
        ax.scatter([x0 + 0.17], [a1], s=7, marker="o", fc=HUMAN, ec=HUMAN, lw=0.4, zorder=3)
ax.set_yscale("log")
ax.set_ylim(floor_d / 1.4, 3000)
ax.set_yticks([floor_d, 10, 100, 1000])
ax.set_yticklabels(["0", "10", "100", "1,000"])
ax.set_xticks([x for _, x in groups])
ax.set_xticklabels([f"{dz}\n(AT2, AT1)" for dz, _ in groups])
ax.set_xlim(-0.55, 2.55)
ax.set_ylabel(f"{gene('FOLR1')} per donor (CPM)")
panel_letter(fig, ax, "D", dx_mm=-12)

# ------------------------------------------------------------------ E: other human datasets, one group per donor
ax = mm_axes(fig, 76, 10, 34, 34)
style_axes(ax)
h = pd.read_csv(RES / "census_human_donors.tsv", sep="\t")
h = h[h.counted]
fl = 0.03   # zeros are drawn here, below the smallest nonzero value
if ((h.FOLR1_at2 > 0) & (h.FOLR1_at2 < fl)).any() or ((h.FOLR1_at1 > 0) & (h.FOLR1_at1 < fl)).any():
    raise SystemExit("panel E: nonzero values below the zero floor")
for susp, mk, fc in [("cell", "o", HUMAN), ("nucleus", "^", "white")]:
    q = h[h.suspension == susp]
    ax.scatter(np.maximum(q.FOLR1_at2, fl), np.maximum(q.FOLR1_at1, fl), s=7, marker=mk, fc=fc, ec=HUMAN, lw=0.5,
               zorder=3, label="Cells" if susp == "cell" else "Nuclei")
ax.plot([fl, 1e4], [fl, 1e4], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(fl / 1.5, 1e4)
ax.set_ylim(fl / 1.5, 1e4)
ax.set_xticks([fl, 1, 100, 1e4])
ax.set_xticklabels(["0", "1", "100", "10,000"])
ax.set_yticks([fl, 1, 100, 1e4])
ax.set_yticklabels(["0", "1", "100", "10,000"])
ax.set_xlabel(f"AT2 {gene('FOLR1')} (CPM)")
ax.set_ylabel(f"AT1 {gene('FOLR1')} (CPM)")
ax.legend(loc="upper left", handletextpad=0.1)
panel_letter(fig, ax, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: Tabula Muris lung cell types
ax = mm_axes(fig, 137, 10, 33, 34)
style_axes(ax)
tm = pd.read_csv(RES / "tm_lung_by_type.tsv", sep="\t")
show = [("type II pneumocyte", "AT2"), ("endothelial cell", "Endothelial"), ("stromal cell", "Stromal"),
        ("mesothelial cell", "Mesothelial")]
TM_MIN_CELLS = 10   # same rule and cell types as numbers.json "tm_panel_f" (06_numbers.py)
for i, (ct, lab) in enumerate(show):
    for assay, dx, mk in [("FACS", -0.12, "o"), ("droplet", 0.12, "s")]:
        q = tm[(tm.assay == assay) & (tm.cell_type == ct)]
        if q.empty or q.n_cells.iloc[0] < TM_MIN_CELLS:   # too few cells for a detection rate (Smart-seq2 mesothelial: 2)
            continue
        frac = 100 * q.Folr1_pos.iloc[0] / q.n_cells.iloc[0]
        ax.scatter([frac], [i + dx], s=12, marker=mk, fc=MOUSE if assay == "FACS" else "white", ec=MOUSE, lw=0.7,
                   zorder=3)
ax.set_yticks(range(len(show)))
ax.set_yticklabels([lab for _, lab in show])
ax.set_ylim(len(show) - 0.5, -0.5)
ax.set_xlim(-2, 40)
ax.set_xlabel(f"Cells with {gene('Folr1')} (%)")
ax.scatter([], [], s=12, marker="o", fc=MOUSE, ec=MOUSE, label="Smart-seq2")
ax.scatter([], [], s=12, marker="s", fc="white", ec=MOUSE, label="10x")
ax.legend(loc="upper right")
panel_letter(fig, ax, "F", dx_mm=-26)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / "folr1-mouse-alveoli"
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig1.png")
print("wrote", out)
