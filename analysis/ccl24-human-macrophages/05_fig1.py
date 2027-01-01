"""Figure 1: CCL24 in human and mouse liver and heart macrophages, bulk organs, and human macrophages elsewhere.

Reads results/fig_groups.tsv, results/fig_donors.tsv, and results/bulk_ccl24_samples.tsv. Writes figures/fig1.{pdf,png}
and copies the PNG to site/assets/figures/ccl24-human-macrophages/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import figstyle as fs  # noqa: E402
from common import AN, REPO, RES, SLUG  # noqa: E402

HUM, MOU = fs.PAL["magenta"], fs.PAL["blue"]
G = pd.read_csv(RES / "fig_groups.tsv", sep="\t")
G["fraction"] = G.n_ccl24 / G.n_cells  # exact shares (the stored column is rounded)
D = pd.read_csv(RES / "fig_donors.tsv", sep="\t")
B = pd.read_csv(RES / "bulk_ccl24_samples.tsv", sep="\t")
Gk = G[G.key != "hs_ts_other"].set_index("key")
rng = np.random.default_rng(0)
CCL = fs.gene("CCL24")


def pct_text(p):
    return f"{p:.2f}%" if p < 1 else f"{p:.1f}%"


def rows_panel(ax, rows, xmax=100):
    """Horizontal bars (pooled share) with per-donor dots; rows = [(key, label)], top to bottom; None = gap."""
    ys, labels = [], []
    y = 0
    for item in rows:
        if item is None:
            y -= 0.6
            continue
        key, label = item
        g = Gk.loc[key]
        col = HUM if g.species == "human" else MOU
        ax.barh(y, 100 * g.fraction, height=0.68, color=col, alpha=0.6, lw=0, zorder=2)
        d = D[D.key == key]
        top = 100 * g.fraction
        if len(d):
            ax.scatter(100 * d.fraction, y + rng.uniform(-0.2, 0.2, len(d)), s=3, color=fs.INK, lw=0, zorder=3)
            top = max(top, 100 * d.fraction.max())
        ax.text(top + 1.5, y, pct_text(100 * g.fraction), va="center", ha="left", fontsize=5.5)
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


fig = fs.new_figure(122)

# ------------------------------------------------------------------ A: liver
ax = fs.mm_axes(fig, 44, 68, 38, 48)
fs.style_axes(ax)
rows_panel(ax, [("hs_guilliams_macrophage_cell", "Macrophages, cells (Guilliams)"),
                ("hs_guilliams_macrophage_nucleus", "Macrophages, nuclei (Guilliams)"),
                ("hs_andrews_kupffer_cell", "Kupffer cells, cells (Andrews)"),
                ("hs_andrews_kupffer_nucleus", "Kupffer cells, nuclei (Andrews)"),
                ("hs_ramach_kupffer_healthy", "Kupffer-like, healthy (Ramachandran)"),
                ("hs_ramach_kupffer_cirrhotic", "Kupffer-like, cirrhotic (Ramachandran)"),
                ("hs_ts_liver_macrophage", "Macrophages (Tabula Sapiens)"), None,
                ("mm_ramach_kupffer_healthy", "Kupffer-like, healthy (Ramachandran)"),
                ("mm_ramach_kupffer_fibrotic", "Kupffer-like, fibrotic (Ramachandran)"),
                ("mm_tms10x_kupffer", "Kupffer cells (Tabula Muris, droplet)"),
                ("mm_tmsss2_kupffer", "Kupffer cells (Tabula Muris, plate)")])
ax.set_xlabel(f"Cells with {CCL} RNA (%)")
ax.text(0, 1.02, "Liver", transform=ax.transAxes, fontsize=6.5, va="bottom")
hs = [ax.scatter([], [], s=12, marker="s", color=HUM, alpha=0.6), ax.scatter([], [], s=12, marker="s", color=MOU, alpha=0.6),
      ax.scatter([], [], s=3, color=fs.INK)]
ax.legend(hs, ["Human", "Mouse", "Donor or mouse"], loc="lower right", fontsize=5.5, bbox_to_anchor=(1.0, 0.4))
fs.panel_letter(fig, ax, "A", dx_mm=-42)

# ------------------------------------------------------------------ B: heart
ax = fs.mm_axes(fig, 129, 68, 38, 48)
fs.style_axes(ax)
rows_panel(ax, [("hs_heart_macrophage_cell", "Macrophages, cells (Litviňuková)"),
                ("hs_heart_macrophage_nucleus", "Macrophages, nuclei (Litviňuková)"),
                ("hs_reichart_macrophage_normal", "Macrophages, normal (Reichart)"),
                ("hs_reichart_macrophage_dilated", "Macrophages, DCM (Reichart)"),
                ("hs_reichart_macrophage_arrhythmogenic", "Macrophages, ARVC (Reichart)"),
                ("hs_kuppe_myeloid_control", "Myeloid, control (Kuppe)"),
                ("hs_kuppe_myeloid_infarct", "Myeloid, infarcted (Kuppe)"), None,
                ("mm_tms10x_heart_leukocyte", "Macrophage-like* (Tabula Muris, droplet)"),
                ("mm_tmsss2_heart_monocyte", "Macrophage-like* (Tabula Muris, plate)")])
ax.set_xlabel(f"Cells with {CCL} RNA (%)")
ax.text(0, 1.02, "Heart", transform=ax.transAxes, fontsize=6.5, va="bottom")
fs.panel_letter(fig, ax, "B", dx_mm=-42)

# ------------------------------------------------------------------ C: bulk organs
ax = fs.mm_axes(fig, 14, 12, 30, 38)
fs.style_axes(ax, grid=True)
xt, xl = [], []
for j, organ in enumerate(["liver", "heart"]):
    for k, sp in enumerate(["human", "mouse"]):
        s = B[(B.organ == organ) & (B.species == sp)]
        x = j * 2.8 + k
        y = np.maximum(s.rpkm.values, 0.01)
        ax.scatter(x + rng.uniform(-0.15, 0.15, len(y)), y, s=7, color=HUM if sp == "human" else MOU, lw=0, zorder=3)
        ax.plot([x - 0.3, x + 0.3], [max(np.median(s.rpkm), 0.01)] * 2, color=fs.INK, lw=0.8, zorder=4)
        xt.append(x)
        xl.append(sp.capitalize())
ax.set_yscale("log")
ax.set_ylim(0.008, 20)
ax.set_xticks(xt)
ax.set_xticklabels(xl, rotation=90)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, 4.4)
ax.set_ylabel(f"{CCL} in bulk organ (RPKM)")
ax.text(0.5, 22, "Liver", ha="center", va="bottom", fontsize=6)
ax.text(3.3, 22, "Heart", ha="center", va="bottom", fontsize=6)
fs.panel_letter(fig, ax, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: human macrophages elsewhere
ax = fs.mm_axes(fig, 96, 12, 71, 38)
fs.style_axes(ax)
rows = [("hs_ts_spleen", "Spleen (Tabula Sapiens)"), ("hs_ts_lymph_node", "Lymph node (Tabula Sapiens)"), "OTHER", "GAP",
        ("hs_hlca_am_normal", "Lung, normal"), ("hs_hlca_am_copd", "Lung, COPD"), ("hs_hlca_am_covid", "Lung, COVID-19"),
        ("hs_hlca_am_fibrosis", "Lung, pulmonary fibrosis"), ("hs_hlca_am_hp", "Lung, hypersensitivity pneumonitis"),
        ("hs_hlca_am_sarcoidosis", "Lung, sarcoidosis"), ("hs_hlca_am_nsip", "Lung, NSIP")]
ys, labels, y = [], [], 0
other = G[G.key == "hs_ts_other"]
for item in rows:
    if item == "GAP":
        ax.text(0.6, y - 0.15, "Alveolar macrophages (Human Lung Cell Atlas)", va="center", ha="left", fontsize=5.5)
        y -= 1
        continue
    if item == "OTHER":
        ax.scatter(100 * other.fraction, y + rng.uniform(-0.2, 0.2, len(other)), s=5, color=HUM, lw=0, zorder=3)
        ax.text(100 * other.fraction.max() + 0.6, y, f"{len(other)} tissues, up to {pct_text(100 * other.fraction.max())}",
                va="center", ha="left", fontsize=5.5)
        ys.append(y)
        labels.append("Other tissues (Tabula Sapiens)")
        y -= 1
        continue
    key, label = item
    g = Gk.loc[key]
    ax.barh(y, 100 * g.fraction, height=0.68, color=HUM, alpha=0.6, lw=0, zorder=2)
    d = D[(D.key == key) & (D.n_cells >= 50)]
    top = 100 * g.fraction
    if len(d):
        ax.scatter(100 * d.fraction, y + rng.uniform(-0.2, 0.2, len(d)), s=3, color=fs.INK, lw=0, zorder=3)
        top = max(top, 100 * d.fraction.max())
    ax.text(top + 0.6, y, pct_text(100 * g.fraction), va="center", ha="left", fontsize=5.5)
    ys.append(y)
    labels.append(label)
    y -= 1
ax.set_yticks(ys)
ax.set_yticklabels(labels, fontsize=5.5)
ax.set_ylim(y + 0.4, 0.6)
ax.set_xlim(0, 36)
ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color=fs.PAL["light"], lw=0.4, zorder=0)
ax.set_axisbelow(True)
ax.set_xlabel(f"Human macrophages with {CCL} RNA (%)")
fs.panel_letter(fig, ax, "D", dx_mm=-42)

fs.audit_text(fig)
out = AN / "figures" / "fig1"
fs.save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
