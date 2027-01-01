"""Figure 1: ACVR1C is among the two most adipocyte-selective surface genes body-wide, and the most selective within fat.
Reads results/ only; writes figures/fig1.{pdf,png} and site/assets/figures/alk7-adipocyte-address/fig1.png."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import CALIBRATORS, FIG, RES, SITE  # noqa: E402

C_ALK7, C_TOP, C_MARK = PAL["magenta"], PAL["mid"], PAL["blue"]
hpa = pd.read_csv(RES / "hpa_surface_ranking.tsv", sep="\t").set_index("gene")
emont = pd.read_csv(RES / "emont_surface_ranking.tsv", sep="\t").set_index("gene")
cl = pd.read_csv(RES / "hpa_acvr1c_clusters.tsv", sep="\t")
named = pd.read_csv(RES / "emont_named_type_means.tsv", sep="\t").set_index("gene")
ct = pd.read_csv(RES / "emont_cell_types.tsv", sep="\t").set_index("cell_type")
ps = pd.read_csv(RES / "emont_per_sample.tsv", sep="\t")
dep = pd.read_csv(RES / "emont_depots.tsv", sep="\t")
MARKERS = ["AQP7", "SLC7A10", "ADRB3", "CD36", "P2RX5", "SLC2A4"]   # earlier adipocyte surface markers on the scale
ALIAS = {"SLC7A10": "ASC-1", "SLC36A2": "PAT2"}

fig = new_figure(height_mm=118)


def rank_bars(ax, tab, genes_top, genes_mark, xlim):
    rows = [(g, "top") for g in genes_top] + [(None, "gap")] + [(g, "mark") for g in genes_mark]
    y = np.arange(len(rows))[::-1]
    labels = []
    for yy, (g, kind) in zip(y, rows):
        if g is None:
            labels.append("")
            continue
        s = tab.loc[g, "S"]
        col = C_ALK7 if g == "ACVR1C" else (C_MARK if kind == "mark" else C_TOP)
        open_bar = g == "TRARG1"
        ax.barh(yy, s, height=0.7, color="white" if open_bar else col, edgecolor=col if open_bar else "none",
                lw=0.7, zorder=2)
        extra = f" ({ALIAS[g]})" if g in ALIAS else ""
        labels.append(f"{gene(g)}{extra}  {int(tab.loc[g, 'rank'])}")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.tick_params(axis="y", length=0)
    ax.axvline(0, color=INK, lw=0.5)
    ax.set_xlim(*xlim)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.spines["left"].set_visible(False)


# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 62, 40, 46)
axA.set_xlim(0, 10)
axA.set_ylim(0, 11.5)
axA.axis("off")
# adipocyte with lipid droplet, ALK7 receptors on its surface and an antibody-payload conjugate approaching
axA.add_patch(Circle((4.6, 4.6), 3.3, facecolor=PAL["wheat"], edgecolor="none"))
axA.add_patch(Circle((4.6, 4.6), 2.55, facecolor="white", edgecolor="none"))
axA.text(4.6, 4.6, "lipid droplet", ha="center", va="center")
axA.text(4.6, 0.75, "adipocyte", ha="center", va="top")
for ang in np.deg2rad([35, 60, 85, 110]):
    x0, y0 = 4.6 + 3.3 * np.cos(ang), 4.6 + 3.3 * np.sin(ang)
    x1, y1 = 4.6 + 4.0 * np.cos(ang), 4.6 + 4.0 * np.sin(ang)
    axA.plot([x0, x1], [y0, y1], color=C_ALK7, lw=1.6, solid_capstyle="round")
    axA.plot([x1], [y1], marker="o", ms=2.6, color=C_ALK7)
axA.text(1.0, 8.9, "ALK7", ha="center", va="bottom")
axA.plot([1.45, 2.95], [8.85, 8.35], color=INK, lw=0.4)
# antibody (Y) carrying a payload
bx, by = 8.0, 9.9
axA.plot([bx, bx], [by - 0.9, by], color=PAL["blue"], lw=1.4, solid_capstyle="round")
axA.plot([bx, bx - 0.55], [by - 0.9, by - 1.5], color=PAL["blue"], lw=1.4, solid_capstyle="round")
axA.plot([bx, bx + 0.55], [by - 0.9, by - 1.5], color=PAL["blue"], lw=1.4, solid_capstyle="round")
axA.add_patch(FancyBboxPatch((bx - 0.35, by + 0.15), 0.7, 0.5, boxstyle="round,pad=0.05", facecolor=PAL["sage"],
                             edgecolor="none"))
axA.text(bx + 0.6, by + 0.4, "payload", ha="left", va="center")
axA.text(bx, by - 1.75, "binder", ha="center", va="top")
axA.annotate("", xy=(6.55, 7.75), xytext=(7.55, 8.65),
             arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.5, mutation_scale=6))
panel_letter(fig, axA, "A", dx_mm=0)

# ------------------------------------------------------------------ B: HPA body-wide ranking
axB = mm_axes(fig, 64, 64, 31, 44)
style_axes(axB)
rank_bars(axB, hpa, list(hpa.index[:10]), sorted(MARKERS, key=lambda g: hpa.loc[g, "rank"]), (-2.6, 2.6))
axB.set_xlabel("Body-wide margin, HPA (log2)")
panel_letter(fig, axB, "B", dx_mm=-26)

# ------------------------------------------------------------------ C: HPA ACVR1C per cluster
axC = mm_axes(fig, 132, 64, 37, 44)
style_axes(axC)
o = cl[~cl.adipocyte]
top_types = o.groupby("cell_type").ncpm.max().sort_values(ascending=False).head(8).index.tolist()
if "pancreatic islet cells" not in top_types:
    top_types.append("pancreatic islet cells")
groups = [("adipocytes", cl[cl.adipocyte])] + [(t, o[o.cell_type == t]) for t in top_types] + \
         [("all other clusters", o[~o.cell_type.isin(top_types)])]
rng = np.random.default_rng(0)
ys = np.arange(len(groups))[::-1]
nice = {"brain excitatory neurons": "brain excitatory neurons", "adrenal medulla cells": "adrenal medulla",
        "brain inhibitory neurons": "brain inhibitory neurons", "bergmann glia": "Bergmann glia",
        "leydig cells": "Leydig cells", "somatotrophs": "pituitary somatotrophs", "cdcs": "dendritic cells (cDC)",
        "vascular smooth muscle cells": "vascular smooth muscle", "pancreatic islet cells": "pancreatic islet cells"}
for yy, (name, g) in zip(ys, groups):
    col = C_ALK7 if name == "adipocytes" else (PAL["mid2"] if name == "all other clusters" else PAL["ink2"])
    jit = rng.uniform(-0.25, 0.25, len(g)) if name == "all other clusters" else np.zeros(len(g))
    axC.plot(g.ncpm, yy + jit, "o", ms=2.2 if name != "all other clusters" else 1.2, color=col, mec="none",
             alpha=1 if name != "all other clusters" else 0.6, zorder=3)
axC.axvline(cl[cl.adipocyte].ncpm.mean(), color=C_ALK7, lw=0.6, ls="--", zorder=1)
axC.set_yticks(ys)
axC.set_yticklabels([nice.get(n, n) for n, _ in groups])
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_xlim(-10, 620)
axC.set_xlabel(f"{gene('ACVR1C')} per HPA cluster (nCPM)")
panel_letter(fig, axC, "C", dx_mm=-33)

# ------------------------------------------------------------------ D: Emont within-fat ranking
axD = mm_axes(fig, 26, 9, 31, 44)
style_axes(axD)
rank_bars(axD, emont, list(emont.index[:10]),
          sorted([g for g in MARKERS if g not in emont.index[:10]], key=lambda g: emont.loc[g, "rank"]), (-3.6, 3.6))
axD.set_xlabel("Margin within white fat (log2)")
panel_letter(fig, axD, "D", dx_mm=-24)

# ------------------------------------------------------------------ E: Emont ACVR1C per cell type
axE = mm_axes(fig, 85, 9, 30, 44)
style_axes(axE)
lab = {"adipocyte": "adipocytes", "ASPC": "stem and progenitor", "LEC": "lymphatic endothelial",
       "SMC": "smooth muscle", "b_cell": "B cells", "dendritic_cell": "dendritic cells", "endometrium": "endometrium",
       "endothelial": "endothelial", "macrophage": "macrophages", "mast_cell": "mast cells", "mesothelium": "mesothelium",
       "monocyte": "monocytes", "neutrophil": "neutrophils", "nk_cell": "NK cells", "pericyte": "pericytes",
       "t_cell": "T cells"}
v = named.loc["ACVR1C"].sort_values(ascending=True)
y = np.arange(len(v))
axE.barh(y, v.to_numpy(), height=0.7, color=[C_ALK7 if t == "adipocyte" else C_TOP for t in v.index], zorder=2)
axE.set_yticks(y)
axE.set_yticklabels([lab[t] for t in v.index])
axE.tick_params(axis="y", length=0)
axE.spines["left"].set_visible(False)
axE.set_xlabel(f"{gene('ACVR1C')} (CP10K)")
axE.set_xlim(0, 5.8)
axE.set_ylim(-0.7, len(v) - 0.3)
panel_letter(fig, axE, "E", dx_mm=-25)

# ------------------------------------------------------------------ F: per-sample margins
axF = mm_axes(fig, 136, 9, 33, 44)
style_axes(axF, grid=True)
for i, d in enumerate(["SAT", "VAT"]):
    s = ps[ps.depot == d].sort_values("S")
    x = i + np.linspace(-0.22, 0.22, len(s))
    axF.plot(x, s.S, "o", ms=2.6, color=C_ALK7, mec="none", zorder=3)
    pooled = dep[(dep.depot == d) & (dep.gene == "ACVR1C")].S.iloc[0]
    axF.plot([i - 0.32, i + 0.32], [pooled, pooled], color=INK, lw=0.8, zorder=4)
axF.axhline(0, color=INK, lw=0.5)
axF.set_xticks([0, 1])
axF.set_xticklabels(["subcutaneous", "visceral"])
axF.set_xlim(-0.6, 1.6)
axF.set_ylim(-0.3, 5.2)
axF.set_ylabel(f"{gene('ACVR1C')} margin per sample (log2)")
panel_letter(fig, axF, "F", dx_mm=-9)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
