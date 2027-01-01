"""Figure 2: in human testis, IL13RA2 RNA sits in spermatocytes and early spermatids and tracks the germ-cell marker
DDX4; outside the testis, GTEx finds it in aorta, cultured fibroblasts, pituitary, and hypothalamus."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, REPO, RES, SLUG  # noqa: E402

IL = gene("IL13RA2")
fig = new_figure(height_mm=56)

# A. HPA single-cell RNA in testis cell types, in order of spermatogenesis, then somatic cells
hp = pd.read_csv(RES / "hpa_cell_types.tsv", sep="\t").set_index("Cell type")
cells = [("undifferentiated spermatogonia", "Spermatogonia, undiff."),
         ("differentiating spermatogonia", "Spermatogonia, diff."),
         ("early primary spermatocytes", "Early spermatocytes"),
         ("late primary spermatocytes", "Late spermatocytes"),
         ("early spermatids", "Early spermatids"),
         ("late spermatids", "Late spermatids"),
         ("sertoli cells", "Sertoli cells"),
         ("leydig cells", "Leydig cells"),
         ("peritubular myoid cells", "Peritubular cells")]
ax = mm_axes(fig, 29, 10, 34, 40)
style_axes(ax)
y = np.arange(len(cells))[::-1]
vals = [hp.at[c, "IL13RA2"] for c, _ in cells]
col = [PAL["magenta"] if i < 6 else PAL["mid"] for i in range(len(cells))]
ax.barh(y, vals, color=col, height=0.7, zorder=2)
ax.set_yticks(y)
ax.set_yticklabels([lab for _, lab in cells], fontsize=5.5)
ax.set_ylim(-0.6, len(cells) - 0.4)
ax.set_xlim(0, 340)
ax.set_xticks([0, 100, 200, 300])
ax.set_xlabel(f"{IL} (nCPM)")
panel_letter(fig, ax, "A", dx_mm=-27.5)

# B. GTEx testis samples: IL13RA2 against DDX4
g = pd.read_csv(RES / "gtex_testis.tsv", sep="\t")
ax = mm_axes(fig, 78, 10, 33, 40)
style_axes(ax)
ax.scatter(np.maximum(g.DDX4, 0.1), np.maximum(g.IL13RA2, 0.1), s=3, color=PAL["magenta"], edgecolor="none",
           alpha=0.7, zorder=3)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(10, 1000)
ax.set_ylim(2, 300)
ax.set_xticks([10, 100, 1000])
ax.set_xticklabels(["10", "100", "1000"])
ax.set_yticks([10, 100])
ax.set_yticklabels(["10", "100"])
ax.minorticks_off()
ax.set_xlabel(f"Testis {gene('DDX4')} (TPM)")
ax.set_ylabel(f"Testis {IL} (TPM)")
panel_letter(fig, ax, "B", dx_mm=-11)

# C. GTEx tissue medians, the 10 highest of the tissues with at least 25 samples
med = pd.read_csv(RES / "gtex_tissue_medians.tsv", sep="\t").sort_values("IL13RA2", ascending=False).head(10)
ax = mm_axes(fig, 145, 10, 25, 40)
style_axes(ax)
y = np.arange(len(med))[::-1]
col = [PAL["magenta"] if t == "Testis" else PAL["violet_mid"] for t in med.tissue]
ax.barh(y, med.IL13RA2, color=col, height=0.7, zorder=2)
short = {"Brain - Nucleus accumbens (basal ganglia)": "Brain, nucleus accumbens",
         "Brain - Caudate (basal ganglia)": "Brain, caudate", "Cells - Cultured fibroblasts": "Cultured fibroblasts",
         "Artery - Aorta": "Aorta", "Brain - Hypothalamus": "Brain, hypothalamus", "Brain - Hippocampus":
         "Brain, hippocampus", "Brain - Amygdala": "Brain, amygdala", "Kidney - Cortex": "Kidney cortex"}
ax.set_yticks(y)
ax.set_yticklabels([short.get(t, t) for t in med.tissue], fontsize=5.5)
ax.set_ylim(-0.6, len(med) - 0.4)
ax.set_xlim(0, 60)
ax.set_xlabel(f"Median {IL} (TPM)")
panel_letter(fig, ax, "C", dx_mm=-33)

audit_text(fig)
out = AN / "figures" / "fig2"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig2.png")
print("fig2 written")
