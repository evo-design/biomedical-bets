"""Figure 2: in human hearts F10 RNA sits in stromal cells, highest in atrial fibroblasts, and is not carried in by blood
or liver RNA; in mouse hearts the little F10 there is sits in immune cells."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, MARKER_GROUPS, REPO, RES, SLUG  # noqa: E402

fig = new_figure(height_mm=100)

# A. Spearman correlation of F10 with cell-type markers across GTEx samples
c = pd.read_csv(RES / "gtex_heart_correlations.tsv", sep="\t")
markers = [m for ms in MARKER_GROUPS.values() for m in ms]
ax = mm_axes(fig, 16, 56, 44, 38)
style_axes(ax)
y = np.arange(len(markers))[::-1]
for k, (t, col, off) in enumerate([("Heart - Atrial Appendage", PAL["magenta"], 0.19),
                                    ("Heart - Left Ventricle", PAL["magenta_light"], -0.19)]):
    d = c[c.tissue == t].set_index("marker").loc[markers]
    ax.barh(y + off, d.spearman, height=0.36, color=col, zorder=2,
            label="Atrium" if "Atrial" in t else "Ventricle")
ax.axvline(0, color=PAL["ink"], lw=0.5)
ax.set_yticks(y)
ax.set_yticklabels([gene(m) for m in markers], fontsize=5.5)
ax.set_xlim(-0.2, 0.8)
ax.set_ylim(-0.6, len(markers) - 0.4)
ax.set_xlabel(f"Spearman ρ with {gene('F10')}")
ax.legend(loc="lower right", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-15)

# B. F10 that liver RNA could bring, predicted from ALB, against observed F10
g = pd.read_csv(RES / "gtex_heart_samples.tsv", sep="\t")
lb = pd.read_csv(RES / "gtex_liver_bound.tsv", sep="\t")
r_liver = float(lb.liver_F10_per_ALB.iloc[0])
ax = mm_axes(fig, 76, 56, 38, 38)
style_axes(ax)
for t, col in [("Heart - Left Ventricle", PAL["magenta_light"]), ("Heart - Atrial Appendage", PAL["magenta"])]:
    d = g[g.tissue == t]
    ax.scatter(np.maximum(d.ALB * r_liver, 1e-4), d.F10, s=2.5, color=col, edgecolor="none", alpha=0.8, zorder=3)
ax.set_xscale("log")
ax.set_yscale("log")
lim = (1e-4, 300)
ax.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xlim(*lim)
ax.set_ylim(0.1, 300)
ax.set_yticks([0.1, 1, 10, 100])
ax.set_yticklabels(["0.1", "1", "10", "100"])
ax.set_xticks([1e-4, 1e-2, 1, 100])
ax.set_xticklabels(["≤0.0001", "0.01", "1", "100"])
ax.minorticks_off()
ax.set_xlabel(f"{gene('F10')} expected from liver RNA (TPM)")
ax.set_ylabel(f"Observed {gene('F10')} (TPM)")
panel_letter(fig, ax, "B", dx_mm=-12)

# C. Human heart cell classes, atria vs ventricles
cl = pd.read_csv(RES / "cell_classes.tsv", sep="\t")
hcls = ["Fibroblasts", "Smooth muscle", "Pericytes", "Cardiomyocytes", "Neural", "Mesothelial", "Adipocytes",
        "Endothelial", "Immune"]
ax = mm_axes(fig, 132, 56, 36, 38)
style_axes(ax)
y = np.arange(len(hcls))[::-1]
for ch, col, off in [("Atria", PAL["magenta"], 0.19), ("Ventricles", PAL["magenta_light"], -0.19)]:
    d = cl[(cl.species == "human") & (cl.group == ch)].set_index("cls").reindex(hcls)
    ax.barh(y + off, d.F10_cp10k.fillna(0), height=0.36, color=col, zorder=2, label=ch)
ax.set_yticks(y)
ax.set_yticklabels(hcls, fontsize=5.5)
ax.set_xlim(0, 0.45)
ax.set_ylim(-0.6, len(hcls) - 0.4)
ax.set_xlabel(f"Human {gene('F10')} (CP10K)")
ax.legend(loc="lower right", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-20)

# D. Per-donor fibroblasts, atria vs ventricles
dn = pd.read_csv(RES / "human_heart_donors.tsv", sep="\t")
fib = dn[dn.group == "fibroblast"].pivot_table(index="donor_id", columns="chamber", values="F10_cp10k").dropna()
ax = mm_axes(fig, 16, 10, 26, 32)
style_axes(ax)
for _, row in fib.iterrows():
    ax.plot([0, 1], [row.Ventricles, row.Atria], color=PAL["mid"], lw=0.6, zorder=2)
ax.scatter(np.zeros(len(fib)), fib.Ventricles, s=8, color=PAL["magenta_light"], edgecolor=PAL["ink2"], lw=0.3, zorder=3)
ax.scatter(np.ones(len(fib)), fib.Atria, s=8, color=PAL["magenta"], edgecolor=PAL["ink2"], lw=0.3, zorder=3)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Ventricles", "Atria"])
ax.set_xlim(-0.4, 1.4)
ax.set_ylim(0, 0.85)
ax.set_ylabel(f"Fibroblast {gene('F10')} (CP10K)")
panel_letter(fig, ax, "D", dx_mm=-15)

# E. Mouse heart cell classes, two platforms
# every mouse cell class in cell_classes.tsv; a class captured by only one platform has one bar
mcls = ["Fibroblasts", "Smooth muscle", "Cardiomyocytes", "Valve", "Endothelial", "Erythrocytes", "Neural", "Immune"]
if set(mcls) != set(cl[cl.species == "mouse"].cls):
    raise SystemExit("panel E classes do not match the mouse classes in cell_classes.tsv")
ax = mm_axes(fig, 72, 10, 42, 32)
style_axes(ax)
y = np.arange(len(mcls))[::-1]
for pl, col, off in [("10x", PAL["blue"], 0.19), ("Smart-seq2", PAL["blue_light"], -0.19)]:
    d = cl[(cl.species == "mouse") & (cl.group == pl)].set_index("cls").reindex(mcls)
    has = d.F10_cp10k.notna().values
    ax.barh((y + off)[has], d.F10_cp10k.values[has], height=0.36, color=col, zorder=2, label=pl)
ax.set_yticks(y)
ax.set_yticklabels(mcls, fontsize=5.5)
ax.set_xlim(0, 0.5)
ax.set_ylim(-0.6, len(mcls) - 0.4)
ax.set_xlabel(f"Mouse {gene('F10')} (CP10K)")
ax.legend(loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "E", dx_mm=-20)

# F. Fibroblasts and smooth muscle across species, whole cells only
hc = pd.read_csv(RES / "human_heart_cells_by_prep.tsv", sep="\t")
mc = pd.read_csv(RES / "mouse_heart_cells.tsv", sep="\t")
ax = mm_axes(fig, 132, 10, 36, 32)
style_axes(ax)
FLOOR = 0.001
bars = []
for ct, mct, lab in [("fibroblast", "fibroblast of cardiac tissue", "Fibroblasts"),
                     ("smooth muscle cell", "smooth muscle cell", "Smooth muscle")]:
    for ch in ("Atria", "Ventricles"):
        v = hc[(hc.prep == "cells") & (hc.chamber == ch) & (hc.cell_type == ct)].F10_cp10k.iloc[0]
        bars.append((lab, f"Human {ch.lower()[:-1]}", v, PAL["magenta"] if ch == "Atria" else PAL["magenta_light"]))
    for pl in ("10x", "Smart-seq2"):
        v = mc[(mc.platform == pl) & (mc.cell_type == mct)].F10_cp10k.iloc[0]
        bars.append((lab, f"Mouse {pl}", v, PAL["blue"] if pl == "10x" else PAL["blue_light"]))
x = np.r_[np.arange(4), np.arange(4) + 5]
for xi, (lab, sub, v, col) in zip(x, bars):
    ax.bar(xi, np.log10(max(v, FLOOR)) - np.log10(FLOOR), bottom=np.log10(FLOOR), color=col, width=0.8, zorder=2)
ax.set_yticks([-3, -2, -1, 0])
ax.set_yticklabels(["≤0.001", "0.01", "0.1", "1"])
ax.set_ylim(-3, 1.3)
ax.set_xticks([1.5, 6.5])
ax.set_xticklabels(["Fibroblasts", "Smooth muscle"])
ax.set_ylabel(f"{gene('F10')} (CP10K)")
panel_letter(fig, ax, "F", dx_mm=-13)
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(color=PAL["magenta"], label="Human atrium"), Patch(color=PAL["magenta_light"], label="Human ventricle"),
                   Patch(color=PAL["blue"], label="Mouse 10x"), Patch(color=PAL["blue_light"], label="Mouse Smart-seq2")],
          loc="upper center", fontsize=5, ncol=2, columnspacing=0.6, bbox_to_anchor=(0.5, 1.06))

audit_text(fig)
out = AN / "figures" / "fig2"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig2.png")
print("fig2 written")
