"""Figure 1. CACNA1A matches DLL3 in SCLC tumours, but its brain and nerve exposure relative to tumour is ~20x DLL3's.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter, NullFormatter

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from paths import REPO  # noqa: E402

SLUG = "lems-antigen-window"
HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
G = N["GTEx windows (03_gtex.py)"]
COL = {"CACNA1A": PAL["magenta"], "DLL3": PAL["blue"], "SEZ6": PAL["violet"]}
FLOOR = 0.1

T = pd.read_csv(RES / "tumours.tsv", sep="\t", index_col=0)
X = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t", index_col=0)

fig = new_figure(height_mm=64)
y0, h = 11, 47
fmt = FuncFormatter(lambda v, _: f"{v:g}")


def logfmt(ax, which="both"):
    for a in ([ax.xaxis, ax.yaxis] if which == "both" else [ax.xaxis] if which == "x" else [ax.yaxis]):
        a.set_major_formatter(fmt)
        a.set_minor_formatter(NullFormatter())


# A. Tumours: CACNA1A against DLL3
ax = mm_axes(fig, 11, y0, 37, h)
style_axes(ax)
nelow = (T["ASCL1"] < 1) & (T["NEUROD1"] < 1)
x = T["DLL3"].clip(lower=FLOOR)
y = T["CACNA1A"].clip(lower=FLOOR)
ax.plot([FLOOR, 300], [FLOOR, 300], ls="--", lw=0.5, color=PAL["ink2"], zorder=1)
ax.scatter(x[~nelow], y[~nelow], s=9, color=PAL["magenta"], edgecolor="white", linewidth=0.3, zorder=3)
ax.scatter(x[nelow], y[nelow], s=9, color=PAL["mid"], edgecolor="white", linewidth=0.3, zorder=3)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.07, 200)
ax.set_ylim(0.07, 200)
logfmt(ax)
ax.set_xlabel(f"{gene('DLL3')} (FPKM)")
ax.set_ylabel(f"{gene('CACNA1A')} (FPKM)")
ax.text(0.09, 140, "SCLC tumors", fontsize=6, color=INK, va="top")
panel_letter(fig, ax, "A", dx_mm=-9)

# B. Tissue / tumour ratio in selected tissues for three genes; C. CACNA1A's ratio over DLL3's in the same rows
rows = [("Highest brain region", None), ("Cerebellum", "Brain_Cerebellum"), ("Cortex", "Brain_Cortex"),
        ("Spinal cord", "Brain_Spinal_cord_cervical_c-1"), ("Tibial nerve", "Nerve_Tibial"),
        ("Pituitary", "Pituitary"), ("Lung", "Lung")]
ax = mm_axes(fig, 79, y0, 31, h)
style_axes(ax)
off = {"CACNA1A": 0.22, "DLL3": 0.0, "SEZ6": -0.22}
for i, (lab, tis) in enumerate(rows):
    yy = len(rows) - 1 - i
    for s in ("CACNA1A", "DLL3", "SEZ6"):
        v = G[s]["brain_max_over_tumour"] if tis is None else X.loc[tis, f"{s}_over_tumour"]
        ax.scatter([v], [yy + off[s]], s=11, color=COL[s], edgecolor="white", linewidth=0.3, zorder=3)
ax.axvline(1, ls="--", lw=0.5, color=PAL["ink2"], zorder=1)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.set_xscale("log")
ax.set_xlim(0.002, 100)
ax.set_xticks([0.01, 0.1, 1, 10, 100])
logfmt(ax, "x")
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Normal tissue / tumor")
for s in ("CACNA1A", "DLL3", "SEZ6"):
    ax.scatter([], [], s=11, color=COL[s], label=s)
leg = ax.legend(loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.1)
for t in leg.get_texts():
    t.set_fontstyle("italic")
panel_letter(fig, ax, "B", dx_mm=-26)

axc = mm_axes(fig, 114, y0, 17, h)
style_axes(axc)
win = {None: (G["window_brain"], G["window_brain_lo"], G["window_brain_hi"], G["window_brain_lines"]),
       "Nerve_Tibial": (G["window_nerve"], G["window_nerve_lo"], G["window_nerve_hi"], G["window_nerve_lines"])}
for i, (lab, tis) in enumerate(rows):
    yy = len(rows) - 1 - i
    if tis in win:
        v, lo, hi, vl = win[tis]
        axc.plot([lo, hi], [yy, yy], color=INK, lw=0.6, zorder=2)
        axc.scatter([vl], [yy - 0.3], s=9, marker="D", facecolor="white", edgecolor=INK, linewidth=0.5, zorder=4)
    else:
        v = X.loc[tis, "window_tumour"]
    axc.scatter([v], [yy], s=13, color=PAL["magenta"], edgecolor="white", linewidth=0.3, zorder=3)
axc.axvline(1, ls="--", lw=0.5, color=PAL["ink2"], zorder=1)
axc.set_xscale("log")
axc.set_xlim(0.3, 200)
axc.set_xticks([1, 10, 100])
logfmt(axc, "x")
axc.set_ylim(-0.6, len(rows) - 0.4)
axc.set_yticks(range(len(rows)))
axc.set_yticklabels([])
axc.set_xlabel("Ratio to DLL3's")
panel_letter(fig, axc, "C", dx_mm=-3)

# D. Every GTEx tissue: CACNA1A tissue/tumour against DLL3 tissue/tumour
ax = mm_axes(fig, 145, y0, 25, h)
style_axes(ax)
isb = X.index.str.startswith("Brain")
spec = X.index.isin(["Nerve_Tibial", "Pituitary"])
oth = ~isb & ~spec
ax.plot([1e-3, 100], [1e-3, 100], ls="--", lw=0.5, color=PAL["ink2"], zorder=1)
ax.scatter(X.loc[oth, "DLL3_over_tumour"], X.loc[oth, "CACNA1A_over_tumour"], s=7, color=PAL["mid"],
           edgecolor="white", linewidth=0.3, zorder=2)
ax.scatter(X.loc[isb, "DLL3_over_tumour"], X.loc[isb, "CACNA1A_over_tumour"], s=9, color=PAL["violet_mid"],
           edgecolor="white", linewidth=0.3, zorder=3)
ax.scatter(X.loc[spec, "DLL3_over_tumour"], X.loc[spec, "CACNA1A_over_tumour"], s=12,
           color=PAL["sage"], edgecolor="white", linewidth=0.3, zorder=4)
lab = {"Nerve_Tibial": ("Tibial nerve", (0.0013, 3.5)), "Brain_Cerebellum": ("Cerebellum", (0.012, 60)),
       "Pituitary": ("Pituitary", (2.5, 0.08)), "Lung": ("Lung", (0.06, 0.009))}
for tis, (txt, (tx, ty)) in lab.items():
    px, py = X.loc[tis, "DLL3_over_tumour"], X.loc[tis, "CACNA1A_over_tumour"]
    ax.annotate(txt, xy=(px, py), xytext=(tx, ty), fontsize=6, color=INK, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=1, shrinkB=2))
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(1e-3, 100)
ax.set_ylim(5e-3, 100)
ax.set_xticks([0.01, 1, 100])
ax.set_yticks([0.01, 0.1, 1, 10, 100])
logfmt(ax)
ax.set_xlabel(f"{gene('DLL3')} tissue / tumor")
ax.set_ylabel(f"{gene('CACNA1A')} tissue / tumor")
panel_letter(fig, ax, "D", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
