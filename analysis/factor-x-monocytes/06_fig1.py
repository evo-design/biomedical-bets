"""Figure 1: F10 in human and mouse monocytes and macrophages (single cell, bulk, lung tumors, kidney cancers) and in
human and mouse lung stroma.

Reads results/fig_groups.tsv, results/fig_donors.tsv, results/bulk_f10_samples.tsv, and results/rcc_classes.tsv. Writes
figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/factor-x-monocytes/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import figstyle as fs  # noqa: E402
from common import AN, REPO, RES, SLUG  # noqa: E402

HUM, MOU, BG = fs.PAL["magenta"], fs.PAL["blue"], fs.PAL["mid"]
HUM_CTL = fs.PAL["violet_mid"]
G = pd.read_csv(RES / "fig_groups.tsv", sep="\t")
G["fraction"] = G.n_f10 / G.n_cells  # exact shares (the stored column is rounded)
G = G.set_index("key")
D = pd.read_csv(RES / "fig_donors.tsv", sep="\t")
B = pd.read_csv(RES / "bulk_f10_samples.tsv", sep="\t")
R = pd.read_csv(RES / "rcc_classes.tsv", sep="\t")
rng = np.random.default_rng(0)
F10 = fs.gene("F10")


def pct_text(p):
    return f"{p:.2f}%" if p < 1 else f"{p:.1f}%"


def hbars(ax, rows, xmax, dx):
    """Horizontal bars (pooled share) with per-donor dots; rows = [(key, label, color)] top to bottom; None = gap."""
    ys, labels, y = [], [], 0
    for item in rows:
        if item is None:
            y -= 0.6
            continue
        key, label, col = item
        g = G.loc[key]
        ax.barh(y, 100 * g.fraction, height=0.68, color=col, alpha=0.6, lw=0, zorder=2)
        d = D[D.key == key]
        top = 100 * g.fraction
        if len(d):
            ax.scatter(100 * d.fraction, y + rng.uniform(-0.2, 0.2, len(d)), s=3, color=fs.INK, lw=0, zorder=3)
            top = max(top, 100 * d.fraction.max())
        ax.text(top + dx, y, pct_text(100 * g.fraction), va="center", ha="left", fontsize=5.5)
        ys.append(y)
        labels.append(label)
        y -= 1
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=5.5)
    ax.set_ylim(y + 0.4, 0.6)
    ax.set_xlim(0, xmax)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=fs.PAL["light"], lw=0.4, zorder=0)
    ax.set_axisbelow(True)


fig = fs.new_figure(132)

# ------------------------------------------------------------------ A: blood and lung monocytes, single cell
ax = fs.mm_axes(fig, 40, 86, 44, 40)
fs.style_axes(ax)
hbars(ax, [("hs_ts_blood_monocyte", "Blood (Tabula Sapiens)", HUM),
           ("hs_trav_blood_monocyte", "Blood (Travaglini)", HUM),
           ("hs_trav_lung_monocyte", "Lung (Travaglini)", HUM),
           ("hs_zil_blood_monocyte", "Blood (Zilionis)", HUM), None,
           ("mm_mi_blood_monocyte", "Blood (Cortada)", MOU),
           ("mm_mi_blood_tcell", "Blood T cells, background (Cortada)", BG)], 100, 2)
ax.set_xlabel(f"Cells with {F10} RNA (%)")
hs = [ax.scatter([], [], s=12, marker="s", color=HUM, alpha=0.6), ax.scatter([], [], s=12, marker="s", color=MOU, alpha=0.6),
      ax.scatter([], [], s=3, color=fs.INK)]
ax.legend(hs, ["Human", "Mouse", "Donor or mouse pool"], loc="center right", fontsize=5.5, bbox_to_anchor=(1.02, 0.66))
fs.panel_letter(fig, ax, "A", dx_mm=-38)

# ------------------------------------------------------------------ B: bulk sorted monocytes
ax = fs.mm_axes(fig, 110, 86, 58, 40)
fs.style_axes(ax, grid=True)
cols = [("Haemopedia", "human", "Mono", "Human, blood", HUM), ("Haemopedia", "mouse", "MonoPB", "Mouse, blood", MOU),
        ("Haemopedia", "mouse", "MonoBM", "Mouse, marrow", MOU), None,
        ("Monaco", "human", "C_mono", "Human, classical", HUM),
        ("ImmGen", "mouse", "Mo.6C+II-.Bl", "Mouse, Ly6C-high", MOU)]
xt, xl, x = [], [], 0
for c in cols:
    if c is None:
        x += 0.6
        continue
    src, sp, cell, lab, col = c
    s = B[(B.source == src) & (B.species == sp) & (B.cell == cell) & (B.gene == "F10")]
    y = np.maximum(s.value.values, 0.01)
    ax.scatter(x + rng.uniform(-0.15, 0.15, len(y)), y, s=7, color=col, lw=0, zorder=3)
    ax.plot([x - 0.3, x + 0.3], [max(np.median(s.value), 0.01)] * 2, color=fs.INK, lw=0.8, zorder=4)
    xt.append(x)
    xl.append(lab)
    x += 1
ax.set_yscale("log")
ax.set_ylim(0.007, 2000)
ax.set_xticks(xt)
ax.set_xticklabels(xl, fontsize=5.5, rotation=90)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, x - 0.4)
ax.set_ylabel(f"{F10} in sorted monocytes")
ax.text(1.0, 2300, "Haemopedia (CPM)", ha="center", va="bottom", fontsize=5.5)
ax.text(4.1, 2300, "Monaco (TPM), ImmGen (CPM)", ha="center", va="bottom", fontsize=5.5)
fs.panel_letter(fig, ax, "B", dx_mm=-12)

# ------------------------------------------------------------------ C: lung tumors, one laboratory, both species
ax = fs.mm_axes(fig, 37, 22, 27, 36)
fs.style_axes(ax)
hbars(ax, [("hs_zil_tumor_momacdc", "Human tumor myeloid cells", HUM),
           ("hs_zil_tumor_fibroblast", "Human tumor fibroblasts (control)", HUM_CTL),
           ("hs_zil_tumor_smc", "Human tumor smooth muscle (control)", HUM_CTL), None,
           ("mm_zil_tumor_momacdc", "Mouse lung myeloid, tumor-bearing", MOU),
           ("mm_zil_healthy_momacdc", "Mouse lung myeloid, healthy", MOU)], 20, 0.6)
ax.set_xlabel(f"Cells with {F10} RNA (%)")
fs.panel_letter(fig, ax, "C", dx_mm=-35)

# ------------------------------------------------------------------ D: kidney cancers
ax = fs.mm_axes(fig, 80, 22, 42, 36)
fs.style_axes(ax, grid=True)
MONO_C = fs.PAL["mauve"]
CLS = [("macrophage", "Macrophages", HUM), ("gate: CD68+ PTPRC+ (C1QA or CD163)+ COL1A2-", "Marker-gated macrophages", HUM),
       ("monocyte", "Monocytes", MONO_C), ("stroma", "Fibroblasts or tumor cells", HUM_CTL)]
for i, smp in enumerate(["pRCC", "ccRCC1", "ccRCC2"]):
    for j, (cls, lab, col) in enumerate(CLS):
        if cls == "stroma":
            cls = "fibroblast" if smp == "pRCC" else "epithelial/tumor"
        row = R[(R["sample"] == smp) & (R["class"] == cls)].iloc[0]
        v = 100 * row.n_F10 / row.n_cells
        xx = i * 5 + j
        ax.bar(xx, v, width=0.8, color=col, alpha=0.6 if j != 1 else 0.9, lw=0, zorder=2,
               hatch="////" if j == 1 else None, edgecolor="white" if j == 1 else None)
        ax.text(xx, v + 0.5, pct_text(v), ha="center", va="bottom", fontsize=4.8, rotation=90)
ax.set_xticks([1.5, 6.5, 11.5])
ax.set_xticklabels(["Papillary", "Clear cell 1", "Clear cell 2"])
ax.tick_params(axis="x", length=0)
ax.set_ylim(0, 50)
ax.set_xlim(-0.8, 14.8)
ax.set_ylabel(f"Cells with {F10} RNA (%)")
hs = [ax.bar([0], [0], color=HUM, alpha=0.6), ax.bar([0], [0], color=HUM, alpha=0.9, hatch="////", edgecolor="white"),
      ax.bar([0], [0], color=MONO_C, alpha=0.6), ax.bar([0], [0], color=HUM_CTL, alpha=0.6)]
ax.legend(hs, ["Macrophages (clusters)", "Macrophages (marker gate)", "Monocytes (clusters)",
               "Fibroblasts (papillary) or tumor cells (clear cell)"], loc="upper left", fontsize=5,
          bbox_to_anchor=(0.0, 1.03))
fs.panel_letter(fig, ax, "D", dx_mm=-10)

# ------------------------------------------------------------------ E: lung stroma, human and mouse
ax = fs.mm_axes(fig, 136, 22, 32, 36)
fs.style_axes(ax, grid=True)
EK = [("hs_trav_macrophage", "Macrophages", HUM), ("hs_trav_fibroblast", "Fibroblasts", HUM),
      ("hs_trav_smc_pericyte", "Smooth muscle,\npericytes", HUM), None,
      ("mm_lung_fibroblast", "Fibroblasts", MOU), ("mm_lung_smc", "Smooth muscle", MOU)]
xt, xl, x = [], [], 0
for item in EK:
    if item is None:
        x += 0.5
        continue
    key, lab, col = item
    g = G.loc[key]
    ax.bar(x, 100 * g.fraction, width=0.75, color=col, alpha=0.6, lw=0, zorder=2)
    d = D[D.key == key]
    top = 100 * g.fraction
    if len(d):
        ax.scatter(x + rng.uniform(-0.18, 0.18, len(d)), 100 * d.fraction, s=3, color=fs.INK, lw=0, zorder=3)
        top = max(top, 100 * d.fraction.max())
    ax.text(x, top + 1, pct_text(100 * g.fraction), ha="center", va="bottom", fontsize=4.8, rotation=90)
    xt.append(x)
    xl.append(lab)
    x += 1
ax.set_xticks(xt)
ax.set_xticklabels(xl, rotation=90, fontsize=5.5)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, x - 0.4)
ax.set_ylim(0, 60)
ax.set_ylabel(f"Lung cells with {F10} RNA (%)")
ax.text(1.0, 61, "Human", ha="center", va="bottom", fontsize=6)
ax.text(4.0, 61, "Mouse", ha="center", va="bottom", fontsize=6)
fs.panel_letter(fig, ax, "E", dx_mm=-10)

fs.audit_text(fig)
out = AN / "figures" / "fig1"
fs.save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
