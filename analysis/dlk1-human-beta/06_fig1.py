#!/usr/bin/env python3
"""Figure 1: Adult human beta-cell DLK1 transcription across three human atlases, mouse states, and HPA v26.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as patches
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
HUMAN = PAL["magenta"]
HUMAN_LT = PAL["magenta_light"]
MOUSE = PAL["blue"]
MOUSE_LT = PAL["blue_light"]
rng = np.random.default_rng(1)

fig = new_figure(height_mm=106)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 4, 60, 54, 35)
ax.set_xlim(0, 104)
ax.set_ylim(0, 70)
ax.axis("off")

tumor = patches.Ellipse((23, 53), 34, 21, fc=MOUSE_LT, ec=MOUSE, lw=0.7)
ax.add_patch(tumor)
ax.text(23, 53, "DLK1+\ntumor cell", ha="center", va="center", fontsize=6)
ax.plot([40, 47], [56, 58], color=MOUSE, lw=0.9)
ax.plot([40, 47], [50, 48], color=MOUSE, lw=0.9)
ax.text(46, 60.5, "DLK1", ha="center", va="bottom", fontsize=5.8)
adc = patches.FancyBboxPatch((60, 46.5), 37, 13, boxstyle="round,pad=1.2,rounding_size=3",
                             fc=PAL["violet_light"], ec=PAL["violet"], lw=0.7)
ax.add_patch(adc)
ax.text(78.5, 53, "DLK1 ADC\n(PBD or MMAE)", ha="center", va="center", fontsize=5.8)
ax.annotate("", xy=(48.5, 53), xytext=(58.5, 53),
            arrowprops=dict(arrowstyle="->", color=INK, lw=0.7))

ax.plot([1, 102], [36, 36], color=PAL["light"], lw=0.6)

beta = patches.Ellipse((52, 20), 62, 20, fc=HUMAN_LT, ec=HUMAN, lw=0.7)
ax.add_patch(beta)
ax.text(52, 22.8, "Adult human beta cell", ha="center", va="center", fontsize=6)
lo_pct = min(N["baron"]["human_dlk1_by_type"]["beta"]["F"], N["tritschler"]["by_type"]["beta"]["F"], N["t2d48"]["F"])
hi_pct = max(N["baron"]["human_dlk1_by_type"]["beta"]["F"], N["tritschler"]["by_type"]["beta"]["F"], N["t2d48"]["F"])
ax.text(52, 16.0, f"{gene('DLK1')} RNA in {100 * lo_pct:.0f}–{100 * hi_pct:.0f}%", ha="center", va="center", fontsize=5.8)
ax.scatter([26, 29, 75, 78], [22, 17, 22, 17], s=4.5, fc=HUMAN, ec="none", zorder=4)
ax.text(52, 32.5, "?", ha="center", va="center", fontsize=8)
ax.text(52, 3.2, "Surface density unmeasured;\nno glucose endpoints in trials", ha="center", va="center", fontsize=5.5)

panel_letter(fig, ax, "A", dx_mm=-2.0, dy_mm=1.5)

# ------------------------------------------------------------------ B: 6-dataset species contrast
ax = mm_axes(fig, 83, 60, 39, 35)
style_axes(ax)
items = [
    ("T2D48 (human)", N["t2d48"]["pct"], HUMAN),
    ("Tritschler (human)", N["tritschler"]["by_type"]["beta"]["pct"], HUMAN),
    ("Baron (human)", N["baron"]["human_dlk1_by_type"]["beta"]["pct"], HUMAN),
    ("Qiu P60 (mouse)", N["qiu2017"]["beta_by_stage"]["P60"]["pct"], MOUSE),
    ("Baron (mouse)", N["baron"]["mouse_dlk1_by_type"]["beta"]["pct"], MOUSE),
    ("Hrovatin (mouse)", N["hrovatin"]["adult_healthy_beta_pct"], MOUSE),
]
y = np.arange(len(items))
for i, (lab, val, col) in enumerate(items):
    ax.barh(i, val, height=0.58, fc=col, ec="none", zorder=3)
    ax.text(val + 2.2, i, f"{val:.1f}%", va="center", ha="left", fontsize=6)
ax.set_yticks(y)
ax.set_yticklabels([x[0] for x in items])
ax.set_ylim(len(items) - 0.45, -0.55)
ax.set_xlim(0, 95)
ax.set_xticks([0, 25, 50, 75])
ax.set_xlabel(f"Beta cells with {gene('DLK1')} (%)")
panel_letter(fig, ax, "B", dx_mm=-22, dy_mm=1.5)

# ------------------------------------------------------------------ C: Islet cell-type specificity
ax = mm_axes(fig, 136, 60, 34, 35)
style_axes(ax, grid=True)
cts = [("Beta", "beta", "beta"), ("Alpha", "alpha", "alpha"), ("Delta", "delta", "delta"), ("PP", "gamma", "pp")]
x = np.arange(len(cts))
bh_v = [N["baron"]["human_dlk1_by_type"][c[1]]["pct"] for c in cts]
tr_v = [N["tritschler"]["by_type"][c[2]]["pct"] for c in cts]
bm_v = [N["baron"]["mouse_dlk1_by_type"][c[1]]["pct"] for c in cts]
hr_v = [N["hrovatin"]["adult_healthy_by_type"][c[2]]["pct"] for c in cts]

ax.scatter(x - 0.18, bh_v, s=18, marker="o", fc=HUMAN, ec=HUMAN, lw=0.5, label="Baron (human)", zorder=4)
ax.scatter(x - 0.06, tr_v, s=18, marker="s", fc="white", ec=HUMAN, lw=0.7, label="Tritschler (human)", zorder=4)
ax.scatter(x + 0.06, bm_v, s=18, marker="v", fc="white", ec=MOUSE, lw=0.7, label="Baron (mouse)", zorder=4)
ax.scatter(x + 0.18, hr_v, s=18, marker="^", fc=MOUSE, ec=MOUSE, lw=0.5, label="Hrovatin (mouse)", zorder=4)
ax.set_xticks(x)
ax.set_xticklabels([c[0] for c in cts])
ax.set_xlim(-0.5, 3.5)
ax.set_ylim(-3, 75)
ax.set_yticks([0, 25, 50, 75])
ax.set_ylabel(f"Cells with {gene('DLK1')} (%)")
ax.legend(loc="upper right", borderaxespad=0.2, fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-10, dy_mm=1.5)

# ------------------------------------------------------------------ D: 57 human donors
ax = mm_axes(fig, 12, 11, 51, 35)
style_axes(ax, grid=True)
bg = pd.read_csv(RES / "baron_genes.tsv", sep="\t")
tr = pd.read_csv(RES / "tritschler_genes.tsv", sep="\t")
t2 = pd.read_csv(RES / "t2d48_genes.tsv", sep="\t")

groups = [
    ("Baron\n(4)", 100 * bg[(bg["species"] == "human") & (bg["gene"] == "DLK1") & (bg["donor"] != "all") & (bg["cell_type"] == "beta")]["F"].to_numpy()),
    ("Tritschler\n(5)", 100 * tr[(tr["gene"] == "DLK1") & (tr["cell_type"] == "type B pancreatic cell")]["F"].to_numpy()),
    ("Normal\n(17)", 100 * t2[(t2["gene"] == "DLK1") & (t2["disease"] == "normal")]["F"].to_numpy()),
    ("Prediab.\n(14)", 100 * t2[(t2["gene"] == "DLK1") & (t2["disease"] == "prediabetes syndrome")]["F"].to_numpy()),
    ("T2D\n(17)", 100 * t2[(t2["gene"] == "DLK1") & (t2["disease"] == "type 2 diabetes mellitus")]["F"].to_numpy()),
]
for i, (lab, vals) in enumerate(groups):
    jit = rng.uniform(-0.18, 0.18, len(vals))
    ax.scatter(i + jit, vals, s=9, fc=HUMAN, ec="white", lw=0.3, alpha=0.85, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [np.median(vals)] * 2, color=INK, lw=1.0, zorder=4)
ax.plot([1.75, 4.25], [103.5, 103.5], color=PAL["ink2"], lw=0.5, clip_on=False)
ax.plot([1.75, 1.75], [101.5, 103.5], color=PAL["ink2"], lw=0.5, clip_on=False)
ax.plot([4.25, 4.25], [101.5, 103.5], color=PAL["ink2"], lw=0.5, clip_on=False)
ax.text(3.0, 105.5, "T2D48 (48 donors)", ha="center", va="bottom", fontsize=5.8)

ax.axhline(20, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[0] for g in groups], fontsize=5.8)
ax.set_xlim(-0.55, len(groups) - 0.45)
ax.set_ylim(0, 104)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel(f"Donor beta cells\nwith {gene('DLK1')} (%)")
panel_letter(fig, ax, "D", dx_mm=-10, dy_mm=1.5)

# ------------------------------------------------------------------ E: Mouse postnatal silencing & diabetes re-induction
ax = mm_axes(fig, 83, 11, 34, 35)
style_axes(ax)
st = N["hrovatin"]["beta_by_state"]
qst = N["qiu2017"]["beta_by_stage"]
e_rows = [
    ("Qiu E17.5", qst["E17.5"]["pct"], MOUSE),
    ("Qiu P3", qst["P3"]["pct"], MOUSE),
    ("Qiu P15", qst["P15"]["pct"], MOUSE),
    ("Qiu P60", qst["P60"]["pct"], MOUSE),
    ("Hrov. P16", st["p16"]["pct"], MOUSE),
    ("Hrov. 5w NOD", st["nod_5w_prediabetic"]["pct"], MOUSE),
    ("Hrov. mSTZ T2D", st["mstz_t2d"]["pct"], MOUSE),
    ("Hrov. db/db T2D", st["dbdb_t2d"]["pct"], MOUSE),
    ("Hrov. NOD T1D", st["nod_8_16w_t1d"]["pct"], MOUSE),
    ("Hrov. adult", st["adult_healthy"]["pct"], MOUSE),
    ("Hrov. aged", st["aged_20m"]["pct"], MOUSE),
]
ye = np.arange(len(e_rows))
for i, (lab, val, col) in enumerate(e_rows):
    ax.barh(i, val, height=0.62, fc=col, ec="none", zorder=3)
ax.axhline(3.5, color=PAL["light"], lw=0.6)
ax.axvline(N["t2d48"]["pct"], color=HUMAN, lw=0.6, ls=(0, (2, 1.5)), zorder=2)
ax.set_yticks(ye)
ax.set_yticklabels([r[0] for r in e_rows], fontsize=5.6)
ax.set_ylim(len(e_rows) - 0.4, -0.6)
ax.set_xlim(0, 108)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel(f"Mouse beta cells with {gene('Dlk1')} (%)")
panel_letter(fig, ax, "E", dx_mm=-19, dy_mm=1.5)

# ------------------------------------------------------------------ F: HPA v26 body-wide DLK1 ranking
ax = mm_axes(fig, 144, 11, 26, 35)
style_axes(ax)
hpa = pd.read_csv(RES / "hpa_sc_dlk1.tsv", sep="\t")
hrank = hpa.set_index("Cell type")["rank"].to_dict()
show_ct = [
    ("adrenal medulla cells", "Adrenal medulla", PAL["dusty"]),
    ("leydig cells", "Leydig (testis)", PAL["dusty"]),
    ("adrenal cortex cells", "Adrenal cortex", PAL["dusty"]),
    ("somatotrophs", "Somatotrophs (pit.)", PAL["dusty"]),
    ("pericytes", "Pericytes", PAL["mid"]),
    ("fibroblasts", "Fibroblasts", PAL["mid"]),
    ("thyrotrophs", "Thyrotrophs (pit.)", PAL["dusty"]),
    ("peritubular myoid cells", "Myoid cells (testis)", PAL["dusty"]),
    ("pituicytes/fscs", "Pituicytes (pit.)", PAL["dusty"]),
    ("pancreatic islet cells", f"Pancreatic islet (#{hrank['pancreatic islet cells']})", HUMAN),
    ("ovarian stromal cells", f"Ovarian stroma (#{hrank['ovarian stromal cells']})", PAL["dusty"]),
]
hmap = hpa.set_index("Cell type")["nCPM"].to_dict()
yf = np.arange(len(show_ct))
vals_f = [hmap[c[0]] for c in show_ct]
cols_f = [c[2] for c in show_ct]
ax.barh(yf, vals_f, height=0.62, fc=cols_f, ec="none", zorder=3)
ax.set_xscale("log")
ax.set_xlim(10, 4000)
ax.set_xticks([10, 100, 1000])
ax.set_xticklabels(["10", "100", "1,000"])
ax.set_yticks(yf)
ax.set_yticklabels([c[1] for c in show_ct], fontsize=5.5)
ax.set_ylim(len(show_ct) - 0.4, -0.6)
ax.set_xlabel(f"HPA {gene('DLK1')} (nCPM)")
panel_letter(fig, ax, "F", dx_mm=-24, dy_mm=1.5)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / "dlk1-human-beta"
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig1.png")
print("wrote", out)
