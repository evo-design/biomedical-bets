"""Figure 2: mouse lung fibroblasts barely express Mapk10, untreated or after bleomycin, although the same assays
detect it in mouse neurons and bleomycin activates the fibroblasts.
Reads results/; writes figures/fig2.{pdf,png} and copies the PNG to the site."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "jnk3-ipf-fibroblasts" / "fig2.png"
C_CTL, C_IPF = PAL["dusty"], PAL["magenta"]
C_UT, C_BLEO, C_NEU = PAL["mid"], PAL["violet"], PAL["sage"]


def lg(x):
    return np.log10(np.asarray(x, float) + 1)


def log_ticks(ax, axis, vals):
    t, lab = lg(vals), [f"{v:,}" for v in vals]
    if axis == "y":
        ax.set_yticks(t)
        ax.set_yticklabels(lab)
    else:
        ax.set_xticks(t)
        ax.set_xticklabels(lab)


CT = pd.read_csv(RES / "hlca_celltypes.tsv", sep="\t")
M = pd.read_csv(RES / "mouse_mapk10.tsv", sep="\t").set_index(["dataset", "group"])
S = pd.read_csv(RES / "tsukui_samples.tsv", sep="\t")
af = CT[(CT.set == "main") & (CT.ct == "Alveolar fibroblasts")].set_index("cond").mapk10_cpm

rows = [("Human alveolar fibroblasts, IPF", [af["IPF"]], C_IPF),
        ("Human alveolar fibroblasts, control", [af["Healthy"]], C_CTL),
        ("Mouse lung fibroblasts, 10x", [M.loc[("TMS_lung_10x", "fibroblasts")].mapk10_cpm], C_UT),
        ("Mouse lung fibroblasts, Smart-seq2", [M.loc[("TMS_lung_SmartSeq2", "fibroblast of lung")].mapk10_cpm], C_UT),
        ("Sorted mouse fibroblasts, untreated", list(S[S.group == "untreated"].fib_Mapk10_cpm), C_UT),
        ("Sorted mouse fibroblasts, bleomycin", list(S[S.group == "bleomycin"].fib_Mapk10_cpm), C_BLEO),
        ("Mouse cortical interneurons", [M.loc[("MOp_CGE_interneurons_10x", "GABAergic neuron")].mapk10_cpm], C_NEU)]

fig = new_figure(height_mm=53)

# ------------------------------------------------------------------ A: MAPK10 / Mapk10 across species and datasets
axA = mm_axes(fig, 47, 11, 56, 36)
style_axes(axA)
for k, (lab, vals, col) in enumerate(rows):
    y = len(rows) - 1 - k
    off = np.linspace(-0.12, 0.12, len(vals)) if len(vals) > 1 else [0.0]
    axA.axhline(y, color=PAL["faint"], lw=0.5, zorder=0)
    axA.scatter(lg(vals), y + np.asarray(off), s=12, color=col, edgecolor="white", linewidth=0.3, zorder=3)
axA.set_yticks(range(len(rows)))
axA.set_yticklabels([r[0] for r in reversed(rows)])
axA.set_ylim(-0.6, len(rows) - 0.4)
axA.set_xlim(-0.08, lg(1500))
log_ticks(axA, "x", (0, 1, 10, 100, 1000))
axA.set_xlabel(f"{gene('MAPK10')} or {gene('Mapk10')} (CPM)")
panel_letter(fig, axA, "A", dx_mm=-45)

# ------------------------------------------------------------------ B: bleomycin activates mouse fibroblasts, Mapk10 stays off
axB = mm_axes(fig, 123, 11, 46, 36)
style_axes(axB)
genes = ["Col1a1", "Cthrc1", "Mapk10"]
for i, g in enumerate(genes):
    for grp, dx, col in (("untreated", -0.17, C_UT), ("bleomycin", 0.17, C_BLEO)):
        v = S[S.group == grp][f"fib_{g}_cpm"].values
        axB.scatter(i + dx + np.array([-0.05, 0.05]), lg(v), s=12, color=col, edgecolor="white", linewidth=0.3,
                    zorder=3)
axB.set_xticks(range(len(genes)))
axB.set_xticklabels([gene(g) for g in genes])
axB.set_xlim(-0.6, len(genes) - 0.4)
axB.set_ylim(-0.08, lg(10000))
log_ticks(axB, "y", (0, 1, 10, 100, 1000, 10000))
axB.set_ylabel("Mouse lung fibroblasts (CPM)")
axB.legend(handles=[Line2D([], [], marker="o", ls="", color=C_UT, ms=3, label="Untreated"),
                    Line2D([], [], marker="o", ls="", color=C_BLEO, ms=3, label="Bleomycin")],
           loc="upper right", bbox_to_anchor=(1.02, 1.06), ncol=2)
panel_letter(fig, axB, "B", dx_mm=-13)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
