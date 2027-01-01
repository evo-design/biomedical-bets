"""Figure 1: ACKR3 in brain vascular cells of mouse, marmoset, and human.

Reads results/*.tsv only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.

    python3 analysis/ackr3-mouse-brain-vessels/07_fig1.py
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SLUG = HERE.name
SITE = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
COL = {"human": PAL["blue"], "marmoset": PAL["violet_mid"], "mouse": PAL["magenta"]}
LIGHT = {"human": PAL["blue_light"], "marmoset": PAL["violet_light"], "mouse": PAL["magenta_light"]}
FLOOR = 0.3  # zero values are drawn here on log axes
rng = np.random.default_rng(7)


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


ap = rd("atlas_pooled.tsv")
ap = ap[ap.gene == "ACKR3"].set_index(["dataset", "cls"])
dd = rd("atlas_donor_ackr3.tsv")
wd = rd("walchli_donor_cpm.tsv")
wd = wd[(wd.gene == "ACKR3") & (wd.gate == "EC")]
mv = rd("vanlandewijck_mouse_cpm.tsv")
mv = mv[mv.gene == "ACKR3"].set_index("gate")


def rows_panel(ax, rows, xmax):
    """rows: list of (label, species, pooled value, donor values or None), drawn top to bottom."""
    n = len(rows)
    for i, (lab, sp, val, donors) in enumerate(rows):
        y = n - 1 - i
        ax.barh(y, max(val, FLOOR) - FLOOR, left=FLOOR, height=0.62, color=LIGHT[sp], edgecolor="none", zorder=1)
        if donors is not None and len(donors):
            v = np.maximum(np.asarray(donors, float), FLOOR)
            ax.scatter(v, y + rng.uniform(-0.18, 0.18, len(v)), s=5, color=COL[sp], edgecolor="none", zorder=3)
        else:
            ax.plot([val, val], [y - 0.31, y + 0.31], color=COL[sp], lw=1.0, zorder=3)
    ax.set_yticks(range(n))
    ax.set_yticklabels([r[0] for r in rows][::-1])
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xscale("log")
    ax.set_xlim(FLOOR * 0.8, xmax)
    ticks = [t for t in (1, 10, 100, 1000) if t <= xmax]
    ax.set_xticks([FLOOR] + ticks)
    ax.set_xticklabels(["0"] + [f"{t:,}" for t in ticks])
    ax.minorticks_off()
    ax.tick_params(axis="y", length=0)


def donors(ds, cls):
    return dd[(dd.dataset == ds) & (dd.cls == cls)].cpm.values


fig = new_figure(height_mm=112)
# ---------------------------------------------------------------- A: pericytes
axA = mm_axes(fig, 24, 64, 38, 42)
style_axes(axA)
rowsA = [("Human (HBCA)", "human", ap.at[("HBCA", "pericyte"), "cpm"], donors("HBCA", "pericyte")),
         ("Human (PFC)", "human", ap.at[("DLPFC", "pericyte"), "cpm"], donors("DLPFC", "pericyte")),
         ("Marmoset (M1)", "marmoset", ap.at[("M1_marmoset", "pericyte"), "cpm"], donors("M1_marmoset", "pericyte")),
         ("Mouse (M1)", "mouse", ap.at[("M1_mouse", "pericyte"), "cpm"], donors("M1_mouse", "pericyte")),
         ("Mouse (TMS)", "mouse", ap.at[("TMS", "pericyte"), "cpm"], donors("TMS", "pericyte")),
         ("Mouse (sorted)", "mouse", mv.at["pericyte", "cpm"], None)]
rows_panel(axA, rowsA, 2000)
axA.set_xlabel(f"Pericyte {gene('ACKR3')} (CPM)")
panel_letter(fig, axA, "A", dx_mm=-23)

# ---------------------------------------------------------------- B: endothelial cells
axB = mm_axes(fig, 87, 64, 38, 42)
style_axes(axB)
wc = wd[wd.tissue == "control"].cpm.values
rowsB = [("Human (sorted)", "human", float(np.median(wc)), wc),
         ("Human (HBCA)", "human", ap.at[("HBCA", "EC"), "cpm"], donors("HBCA", "EC")),
         ("Human (PFC)", "human", ap.at[("DLPFC", "EC"), "cpm"], donors("DLPFC", "EC")),
         ("Human (M1)", "human", ap.at[("M1_human", "EC"), "cpm"], donors("M1_human", "EC")),
         ("Marmoset (M1)", "marmoset", ap.at[("M1_marmoset", "EC"), "cpm"], donors("M1_marmoset", "EC")),
         ("Mouse (sorted)", "mouse", mv.at["EC", "cpm"], None),
         ("Mouse (M1)", "mouse", ap.at[("M1_mouse", "EC"), "cpm"], donors("M1_mouse", "EC")),
         ("Mouse (TMS)", "mouse", ap.at[("TMS", "EC"), "cpm"], donors("TMS", "EC"))]
rows_panel(axB, rowsB, 2000)
axB.set_xlabel(f"Endothelial {gene('ACKR3')} (CPM)")
panel_letter(fig, axB, "B", dx_mm=-23)

# ---------------------------------------------------------------- C: background over orthologs
bins = np.arange(-10, 10.01, 0.5)
for k, (cls, lab, y0) in enumerate([("pericyte", "Pericytes", 87), ("EC", "Endothelial cells", 64)]):
    ax = mm_axes(fig, 137, y0, 31, 17)
    style_axes(ax)
    bg = rd(f"atlas_background_hbca_m1mouse_{cls}.tsv")
    ax.hist(bg.log2_ratio.clip(-9.99, 9.99), bins=bins, color=PAL["mid2"], edgecolor="none")
    v = float(bg.loc[bg.gene == "ACKR3", "log2_ratio"].iloc[0])
    top = ax.get_ylim()[1] * 1.4
    ax.set_ylim(0, top)
    ax.axvline(v, color=COL["mouse"], lw=1.0)
    if cls == "pericyte":  # little room left of the line: label it on the right, above the low tail
        ax.text(v + 0.4, top * 0.95, gene("ACKR3"), ha="left", va="top", fontsize=6)
    else:
        ax.text(v - 0.4, top * 0.95, gene("ACKR3"), ha="right", va="top", fontsize=6)
    ax.text(9.8, top * 0.95, lab, ha="right", va="top", fontsize=6)
    ax.set_xlim(-10, 10)
    ax.set_xticks([-8, -4, 0, 4, 8])
    ax.set_ylabel("Genes")
    if k == 0:
        ax.set_xticklabels([])
        panel_letter(fig, ax, "C", dx_mm=-11)
    else:
        ax.set_xlabel("log2 (human / mouse)")

# ---------------------------------------------------------------- D: microvessel proteome
pr = rd("proteome_by_sheet.tsv")
pr = pr[(pr.gene == "ACKR3") & (pr.group == "BMV")].set_index("species")
axD = mm_axes(fig, 14, 12, 30, 34)
style_axes(axD)
for i, sp in enumerate(["human", "monkey", "mouse"]):
    vals = np.array([float(x) for x in pr.at[sp, "values_ppm"].split(";")])
    c = COL["marmoset"] if sp == "monkey" else COL[sp]
    axD.scatter(i + rng.uniform(-0.15, 0.15, len(vals)), vals, s=8, color=c, edgecolor="none", zorder=3)
    axD.plot([i - 0.25, i + 0.25], [np.median(vals)] * 2, color=PAL["ink2"], lw=0.8, zorder=2)
axD.set_xticks([0, 1, 2])
axD.set_xticklabels(["Human", "Monkey", "Mouse"])
axD.set_xlim(-0.6, 2.6)
axD.set_ylim(-0.6, 13)
axD.set_ylabel("Microvessel ACKR3 (ppm)")
panel_letter(fig, axD, "D", dx_mm=-12)

# ---------------------------------------------------------------- E: laser-captured microvessel RNA
lcm = rd("lcm_tpm.tsv")
lcm = lcm[lcm.gene == "ACKR3"].set_index("species")
axE = mm_axes(fig, 62, 12, 40, 34)
style_axes(axE)
cats = [("human", "vessel_tpm", "Human\nvessels"), ("human", "brain_tpm", "Human\nbrain"),
        ("mouse", "vessel_tpm", "Mouse\nvessels"), ("mouse", "brain_tpm", "Mouse\nbrain")]
for i, (sp, col, _) in enumerate(cats):
    vals = np.array([float(x) for x in lcm.at[sp, col].split(";")])
    c = COL[sp] if col == "vessel_tpm" else PAL["mid"]
    axE.scatter(i + rng.uniform(-0.15, 0.15, len(vals)), vals, s=8, color=c, edgecolor="none", zorder=3)
    axE.plot([i - 0.25, i + 0.25], [np.median(vals)] * 2, color=PAL["ink2"], lw=0.8, zorder=2)
axE.set_yscale("log")
axE.set_ylim(0.1, 300)
axE.set_yticks([0.1, 1, 10, 100])
axE.set_yticklabels(["0.1", "1", "10", "100"])
axE.minorticks_off()
axE.set_xticks(range(4))
axE.set_xticklabels([c[2] for c in cats])
axE.set_xlim(-0.6, 3.6)
axE.set_ylabel(f"{gene('ACKR3')} RNA (TPM)")
panel_letter(fig, axE, "E", dx_mm=-12)

# ---------------------------------------------------------------- F: human disease tissue
msd = rd("ms_ec_by_donor.tsv")
axF = mm_axes(fig, 120, 12, 48, 34)
style_axes(axF)
groups = [(wd[wd.tissue == "control"].cpm.values, "Temporal\nlobe", PAL["blue"]),
          (wd[wd.tissue == "GBM"].cpm.values, "Glio-\nblastoma", PAL["dusty_dark"]),
          (msd[msd.disease == "normal"].cpm.values, "Control\nWM", PAL["blue"]),
          (msd[msd.disease == "multiple sclerosis"].cpm.values, "MS\nWM", PAL["dusty_dark"])]
for i, (vals, _, c) in enumerate(groups):
    axF.scatter(i + rng.uniform(-0.15, 0.15, len(vals)), vals, s=8, color=c, edgecolor="none", zorder=3)
    axF.plot([i - 0.25, i + 0.25], [np.median(vals)] * 2, color=PAL["ink2"], lw=0.8, zorder=2)
axF.axvline(1.5, color=PAL["light"], lw=0.6)
axF.set_xticks(range(4))
axF.set_xticklabels([g[1] for g in groups])
axF.set_xlim(-0.6, 3.6)
axF.set_ylim(-5, 125)
axF.set_ylabel(f"Endothelial {gene('ACKR3')} (CPM)")
panel_letter(fig, axF, "F", dx_mm=-12)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1.pdf, figures/fig1.png and the site copy")
