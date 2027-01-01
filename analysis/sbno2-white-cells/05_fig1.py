"""Figure 1: SBNO2 truncating variants and white-cell counts in UK Biobank, with the FinnGen missense replication.
Reads only results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from common import FIG, RES, SITE  # noqa: E402
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
var = pd.read_csv(RES / "ukb_plof_variants.tsv", sep="\t")
bur = pd.read_csv(RES / "ukb_burden.tsv", sep="\t", dtype={"phenocode": str})
iv = pd.read_csv(RES / "ukb_ivw_subsets.tsv", sep="\t")
fgv = pd.read_csv(RES / "finngen_sbno2_variants.tsv", sep="\t")
nul = pd.read_csv(RES / "finngen_wbc_gene_null.tsv", sep="\t")
nsum = pd.read_csv(RES / "finngen_wbc_null_summary.tsv", sep="\t").iloc[0]

C_SINGLE, C_REC, C_FG = PAL["blue_light"], PAL["blue"], PAL["magenta"]
fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: variant map along the protein
ncod = int(var.n_codons.iloc[0])
axA1 = mm_axes(fig, 13, 76, 98, 22)
axA2 = mm_axes(fig, 13, 58, 98, 13)
for ax in (axA1, axA2):
    style_axes(ax)
    ax.set_xlim(-15, ncod + 15)
ac = var.AC.round().astype(int)
for x, a in zip(var.codon, ac):
    axA1.plot([x, x], [0.8, a], color=PAL["mid"], lw=0.4, zorder=1)
rec = ac >= 2
axA1.scatter(var.codon[~rec], ac[~rec], s=7, color=C_SINGLE, edgecolor=PAL["blue_dark"], lw=0.3, zorder=2,
             label="Seen once")
axA1.scatter(var.codon[rec], ac[rec], s=12, color=C_REC, edgecolor=PAL["blue_dark"], lw=0.3, zorder=3,
             label="Seen in 2 or more people")
axA1.set_yscale("log")
axA1.set_ylim(0.8, 40)
axA1.set_yticks([1, 3, 10, 30])
axA1.set_yticklabels(["1", "3", "10", "30"])
axA1.set_ylabel("Allele count")
axA1.spines["bottom"].set_visible(False)
axA1.tick_params(axis="x", bottom=False, labelbottom=False)
axA1.legend(loc="upper left", bbox_to_anchor=(0.0, 1.08), ncol=2, fontsize=6, handletextpad=0.2, columnspacing=1.0)
axA1.text(ncod + 10, 30, "UK Biobank, truncating", ha="right", va="center", fontsize=6)
w = fgv[fgv.trait == "wbc"]
zf = w.beta / w.sebeta
for x, z in zip(w.codon, zf):
    axA2.plot([x, x], [0, z], color=PAL["mid"], lw=0.4, zorder=1)
axA2.scatter(w.codon, zf, s=10, color=C_FG, edgecolor=PAL["ink2"], lw=0.3, zorder=2)
axA2.axhline(0, color=PAL["ink2"], lw=0.5)
axA2.set_ylim(-2.2, 4.2)
axA2.set_yticks([-2, 0, 2, 4])
axA2.set_ylabel("z, white cells")
axA2.set_xlabel(f"Codon of SBNO2 (canonical transcript, {ncod} residues)")
axA2.text(ncod + 10, 3.6, "FinnGen, rare missense", ha="right", va="center", fontsize=6)
panel_letter(fig, axA1, "A", dx_mm=-11)

# ---------------------------------------------------------------- B: burden z across blood traits
order = ["30000", "30140", "30120", "30130", "30150", "30080", "30010", "30020", "30040", "30710", "30200",
         "30180", "30190"]
labels = {"30000": "White cells", "30140": "Neutrophils", "30120": "Lymphocytes", "30130": "Monocytes",
          "30150": "Eosinophils", "30080": "Platelets", "30010": "Red cells", "30020": "Hemoglobin",
          "30040": "Red-cell volume", "30710": "C-reactive protein", "30200": "Neutrophil %",
          "30180": "Lymphocyte %", "30190": "Monocyte %"}
b = bur.set_index("phenocode").loc[order]
axB = mm_axes(fig, 140, 58, 29, 40)
style_axes(axB)
y = np.arange(len(order))[::-1]
cols = [C_REC if c in ("30000", "30140", "30120") else PAL["mid2"] for c in order]
axB.barh(y, b.z_burden, color=cols, height=0.7, edgecolor="none")
axB.axvline(0, color=PAL["ink2"], lw=0.5)
for xv in (-1.96, 1.96):
    axB.axvline(xv, color=PAL["mid"], lw=0.4, ls=(0, (2, 2)))
axB.set_yticks(y)
axB.set_yticklabels([labels[c] for c in order])
axB.set_ylim(-0.6, len(order) - 0.4)
axB.set_xlim(-5, 8)
axB.set_xticks([-4, 0, 4, 8])
axB.set_xlabel("Burden z, UK Biobank")
axB.tick_params(axis="y", length=0)
panel_letter(fig, axB, "B", dx_mm=-27)

# ---------------------------------------------------------------- C: singletons vs recurrent variants
axC = mm_axes(fig, 13, 9, 40, 36)
style_axes(axC)
tr = [("wbc", "White cells"), ("neut", "Neutrophils"), ("lymph", "Lymphocytes")]
for i, (t, lab) in enumerate(tr):
    for off, s, c, mk in ((-0.16, "AC1", C_SINGLE, "o"), (0.16, "AC2plus", C_REC, "o")):
        x = iv[(iv.trait == t) & (iv.subset == s)].iloc[0]
        axC.errorbar(i + off, x.beta, yerr=1.96 * x.se, fmt=mk, ms=3.6, color=PAL["blue_dark"], mfc=c, mew=0.4,
                     elinewidth=0.6, capsize=0)
axC.axhline(0, color=PAL["ink2"], lw=0.5)
axC.set_xticks(range(len(tr)))
axC.set_xticklabels([lab for _, lab in tr])
axC.set_xlim(-0.5, len(tr) - 0.5)
axC.set_ylim(-0.1, 1.2)
axC.set_ylabel("Effect per allele (SD)")
axC.tick_params(axis="x", length=0)
axC.scatter([], [], s=10, color=C_SINGLE, edgecolor=PAL["blue_dark"], lw=0.4, label="Seen once")
axC.scatter([], [], s=10, color=C_REC, edgecolor=PAL["blue_dark"], lw=0.4, label="Seen in 2 or more")
axC.legend(loc="upper center", fontsize=6, handletextpad=0.1, bbox_to_anchor=(0.5, 1.03))
panel_letter(fig, axC, "C", dx_mm=-11)

# ---------------------------------------------------------------- D: FinnGen per-variant forest, white cells
axD = mm_axes(fig, 78, 9, 38, 36)
style_axes(axD)
w = w.sort_values("codon").reset_index(drop=True)
yy = np.arange(len(w))[::-1] + 1.6
axD.errorbar(w.beta, yy, xerr=1.96 * w.sebeta, fmt="o", ms=2.6, color=PAL["ink2"], mfc=C_FG, mew=0.3,
             elinewidth=0.5, capsize=0)
fb, fse = N["finngen"]["wbc"]["beta"], N["finngen"]["wbc"]["se"]
dx = 1.96 * fse
axD.fill([fb - dx, fb, fb + dx, fb], [0, 0.35, 0, -0.35], color=C_FG, edgecolor=PAL["ink2"], lw=0.4)
axD.axvline(0, color=PAL["ink2"], lw=0.5)
axD.set_yticks(list(yy) + [0])
axD.set_yticklabels([str(c) for c in w.codon] + ["All"])
axD.set_ylim(-0.8, yy.max() + 0.8)
axD.set_xlim(-0.2, 0.27)
axD.set_xticks([-0.2, 0, 0.2])
axD.set_ylabel("Missense variant (codon)")
axD.set_xlabel("FinnGen white-cell beta")
axD.tick_params(axis="y", length=0)
panel_letter(fig, axD, "D", dx_mm=-15)

# ---------------------------------------------------------------- E: FinnGen genome-wide null
axE = mm_axes(fig, 131, 9, 38, 36)
style_axes(axE)
t = nsum
m = nul[(nul.n_var >= 0.5 * t.n_var) & (nul.n_var <= 1.5 * t.n_var) & (nul.sum_maf >= 0.5 * t.sum_maf)
        & (nul.sum_maf <= 1.5 * t.sum_maf) & (nul.gene != t.gene)]
if len(m) != int(t.n_matched):
    raise RuntimeError("matched-gene set differs from step 3")
bins = np.arange(-6, 6.01, 0.5)
axE.hist(np.clip(m.z, -5.99, 5.99), bins=bins, density=True, color=PAL["mid2"], edgecolor="white", lw=0.3,
         label="Matched genes")
xs = np.linspace(-6, 6, 300)
axE.plot(xs, norm.pdf(xs), color=PAL["ink2"], lw=0.6, ls=(0, (2, 1.5)), label="Standard normal")
axE.axvline(t.z, color=C_FG, lw=1.0)
axE.text(t.z + 0.25, 0.30, gene("SBNO2"), fontsize=6, ha="left", va="center")
axE.set_xlim(-6, 6)
axE.set_ylim(0, 0.56)
axE.set_xticks([-4, -2, 0, 2, 4])
axE.set_yticks([0, 0.2, 0.4])
axE.set_xlabel("FinnGen white-cell z per gene")
axE.set_ylabel("Density")
axE.legend(loc="upper left", fontsize=6, handlelength=1.2, bbox_to_anchor=(0.0, 1.04))
panel_letter(fig, axE, "E", dx_mm=-11)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy2(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
