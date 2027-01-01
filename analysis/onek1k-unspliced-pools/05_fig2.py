"""Figure 2: long-intron genes carry the most unspliced RNA and the strongest pool effects, and the fully adjusted
model still finds age-related spliced expression."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
import figstyle as fs  # noqa: E402

R = HERE / "results"
genes = pd.read_csv(R / "onek1k_genes.tsv", sep="\t")
gl = pd.read_csv(R / "onek1k_gene_models.tsv", sep="\t").set_index("model")
pc = pd.read_csv(R / "onek1k_spliced_control.tsv", sep="\t").set_index("model")
P = fs.PAL

fig = fs.new_figure(56)
g = genes[np.isfinite(genes.intron_len) & (genes.intron_len > 0)]
# ---------------- A: intron length vs baseline unspliced/spliced ratio
axA = fs.mm_axes(fig, 13, 10, 40, 40)
axA.scatter(g.intron_len / 1000, g.log_u_over_s / np.log(10), s=1.5, color=P["blue"], alpha=0.5, lw=0)
axA.set_xscale("log")
axA.set_xticks([1, 10, 100, 1000])
axA.set_xticklabels(["1", "10", "100", "1,000"])
axA.minorticks_off()
axA.set_xlabel("Intron length of the gene (kb)")
axA.set_ylabel("Unspliced/spliced counts (log10)")
fs.style_axes(axA)
fs.panel_letter(fig, axA, "A", dx_mm=-11)

# ---------------- B: pool effect per gene vs intron length (deciles)
axB = fs.mm_axes(fig, 70, 10, 40, 40)
q = pd.qcut(np.log10(g.intron_len), 10, labels=False)
lf = np.log10(g.pool_F)
med = lf.groupby(q).median()
lo = lf.groupby(q).quantile(0.25)
hi = lf.groupby(q).quantile(0.75)
mid = (np.log10(g.intron_len)).groupby(q).median()
axB.scatter(10 ** mid / 1000, 10 ** med, s=10, color=P["violet"], zorder=3)
axB.vlines(10 ** mid / 1000, 10 ** lo, 10 ** hi, color=P["violet_mid"], lw=1.2, zorder=2)
axB.set_xscale("log")
axB.set_yscale("log")
axB.set_xticks([1, 10, 100])
axB.set_xticklabels(["1", "10", "100"])
axB.set_yticks([2, 5, 10, 20])
axB.set_yticklabels(["2", "5", "10", "20"])
axB.minorticks_off()
axB.set_xlabel("Intron length, decile median (kb)")
axB.set_ylabel("Pool F statistic per gene")
fs.style_axes(axB)
fs.panel_letter(fig, axB, "B", dx_mm=-10)

# ---------------- C: share of genes with an age association, unspliced share vs spliced expression
axC = fs.mm_axes(fig, 129, 10, 40, 40)
w = 0.36
un = [gl.loc["unadjusted", "fdr05"] / gl.loc["unadjusted", "genes"], gl.loc["pool_cell_types", "fdr05"] / gl.loc["pool_cell_types", "genes"]]
sp = [pc.loc["unadjusted", "fdr05"] / pc.loc["unadjusted", "genes"], pc.loc["pool_cell_types", "fdr05"] / pc.loc["pool_cell_types", "genes"]]
axC.bar(np.arange(2) - w / 2, [100 * v for v in un], width=w, color=P["magenta"], label="Unspliced/spliced ratio")
axC.bar(np.arange(2) + w / 2, [100 * v for v in sp], width=w, color=P["blue_light"], label="Spliced expression")
nu = [gl.loc["unadjusted", "fdr05"], gl.loc["pool_cell_types", "fdr05"]]
ns = [pc.loc["unadjusted", "fdr05"], pc.loc["pool_cell_types", "fdr05"]]
for i in range(2):
    axC.text(i - w / 2, 100 * un[i] + 1, f"{nu[i]:,}", ha="center", va="bottom", fontsize=5.5)
    axC.text(i + w / 2, 100 * sp[i] + 1, f"{ns[i]:,}", ha="center", va="bottom", fontsize=5.5)
axC.set_xticks([0, 1])
axC.set_xticklabels(["No adjustment", "Pool + cell types"])
axC.set_ylabel("Genes at FDR < 0.05 (%)")
axC.set_ylim(0, 90)
axC.legend(loc="upper right", fontsize=5.5)
fs.style_axes(axC)
fs.panel_letter(fig, axC, "C", dx_mm=-10)

fs.audit_text(fig)
out = HERE / "figures" / "fig2"
fs.save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "onek1k-unspliced-pools"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
