"""Figure 1: choriocapillaris CA4 against brain endothelium in the CELLxGENE Census.
Reads results/ only; writes figures/fig1.{pdf,png} and the site copy."""
import shutil

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyBboxPatch, RegularPolygon
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator

from common import FIG, RES, SITE
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

R = pd.read_csv(RES / "census_ratios.tsv", sep="\t")
C = pd.read_csv(RES / "census_by_collection.tsv", sep="\t")
D = pd.read_csv(RES / "census_by_dataset.tsv", sep="\t")
B = pd.read_csv(RES / "capillary_beds.tsv", sep="\t")
C_CC, C_BR, C_PER, C_CTL = PAL["magenta"], PAL["blue"], PAL["sage"], PAL["mid"]


def logx(a, ticks, axis="x"):
    ax = a.xaxis if axis == "x" else a.yaxis
    (a.set_xscale if axis == "x" else a.set_yscale)("log")
    ax.set_major_locator(FixedLocator(ticks))
    ax.set_major_formatter(FuncFormatter(lambda v, p: f"{v:g}"))
    ax.set_minor_locator(NullLocator())
    ax.set_minor_formatter(NullFormatter())


fig = new_figure(height_mm=122)

# ---------------------------------------------------------------- A: schematic
aA = mm_axes(fig, 4, 70, 44, 46)
aA.set_xlim(0, 10)
aA.set_ylim(0, 10.5)
aA.axis("off")
aA.add_patch(RegularPolygon((5.0, 9.0), 6, radius=0.75, facecolor=PAL["violet_light"], edgecolor=PAL["violet"], lw=0.6))
aA.text(5.0, 10.15, "CA-IV-binding capsid", ha="center", va="bottom")
for (x, lab, col) in ((2.2, "brain capillary", PAL["blue_light"]), (7.8, "choriocapillaris", PAL["magenta_light"])):
    aA.add_patch(FancyBboxPatch((x - 1.9, 3.6), 3.8, 1.5, boxstyle="round,pad=0.05,rounding_size=0.6",
                                facecolor=col, edgecolor="none"))
    for k in range(5):
        aA.plot(x - 1.4 + 0.7 * k, 4.35, marker="o", ms=2.2, color=PAL["ink2"], ls="none")
    aA.text(x, 3.2, lab, ha="center", va="top")
aA.annotate("", xy=(2.6, 5.3), xytext=(4.4, 8.4), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8))
aA.annotate("", xy=(7.4, 5.3), xytext=(5.6, 8.4), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8, ls=(0, (3, 2))))
aA.text(2.3, 7.0, "selected for", ha="right", va="center")
aA.text(7.7, 7.0, "proposed", ha="left", va="center")
aA.text(7.8, 2.2, "under the retina", ha="center", va="top")
aA.plot([0.5, 9.5], [0.9, 0.9], color=PAL["mid"], lw=0.5)
aA.text(5.0, 0.55, f"dots: {gene('CA4')} RNA; binding untested", ha="center", va="top")
panel_letter(fig, aA, "A", dx_mm=-2)

# ---------------------------------------------------------------- B: within-eye contrast
aB = mm_axes(fig, 70, 76, 28, 38)
style_axes(aB)
genes = [("CA4", C_CC), ("PLVAP", PAL["violet"]), ("PECAM1", C_CTL), ("CDH5", C_CTL)]
yt, yl = [], []
for i, (g, col) in enumerate(genes):
    y0 = -i
    for s, off, mk in (("nucleus", 0.15, "o"), ("cell", -0.15, "s")):
        q = R[(R.comparison == "choriocapillaris / neighbouring chorioretinal EC") & (R.suspension == s) & (R.gene == g)].iloc[0]
        aB.plot([q.lo, q.hi], [y0 + off] * 2, color=col, lw=0.9)
        aB.plot(q.ratio, y0 + off, mk, color=col, ms=3.2, mfc=col if mk == "o" else "white", mew=0.8)
    yt.append(y0)
    yl.append(gene(g))
aB.axvline(1, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=0)
logx(aB, [0.5, 1, 2, 5, 10, 20, 50])
aB.set_xlim(0.45, 55)
aB.set_yticks(yt)
aB.set_yticklabels(yl)
aB.set_ylim(-3.5, 0.5)
aB.set_xlabel("Choriocapillaris / neighboring\narteries and veins")
panel_letter(fig, aB, "B", dx_mm=-12)

# ---------------------------------------------------------------- C: CA4 by endothelial class
aC = mm_axes(fig, 141, 76, 28, 38)
style_axes(aC)
classes = [("Brain EC, all labels", "brain EC, all", C_BR), ("Brain capillary EC", "brain capillary", C_BR),
           ("Skeletal muscle capillary EC", "muscle capillary", C_PER), ("Heart capillary EC", "heart capillary", C_PER),
           ("Lung capillary EC", "lung capillary", C_PER), ("Arterial EC, all organs", "arterial, all organs", C_CTL),
           ("Venous EC, all organs", "venous, all organs", C_CTL), ("Choriocapillaris", "choriocapillaris", C_CC)]
yt, yl = [], []
for i, (k, lab, col) in enumerate(classes):
    y0 = -i
    for s, off, mk in (("nucleus", 0.15, "o"), ("cell", -0.15, "s")):
        q = B[(B.ec_class == k) & (B.suspension == s)].iloc[0]
        if q.n_pb < 3:
            continue
        aC.plot([max(q.lo, 0.004), q.hi], [y0 + off] * 2, color=col, lw=0.9)
        aC.plot(max(q["median"], 0.004), y0 + off, mk, color=col, ms=3.2, mfc=col if mk == "o" else "white", mew=0.8)
    yt.append(y0)
    yl.append(lab)
logx(aC, [0.01, 0.1, 1, 10])
aC.set_xlim(0.004, 40)
aC.set_yticks(yt)
aC.set_yticklabels(yl)
aC.set_ylim(-len(classes) + 0.5, 0.5)
aC.set_xlabel(f"{gene('CA4')} (CP10K)")
panel_letter(fig, aC, "C", dx_mm=-30)

# ---------------------------------------------------------------- D: by brain collection
SHORT = {
    "Transcriptomic cytoarchitecture reveals principles of human neocortex organization": "Jorstad 2023, neocortex",
    "Human Brain Cell Atlas v1.0": "Siletti 2023, whole brain",
    "Molecular and cellular evolution of the primate dorsolateral prefrontal cortex": "primate prefrontal cortex",
    "Simultaneous profiling of transcription and chromatin accessibility at the single-cell level for postnatal human brain development": "postnatal development",
    "Transcriptional responses of the human dorsal striatum in opioid use disorder implicates cell type-specifc programs": "striatum, opioid use",
    "Brain matters: Unveiling the Distinct Contributions of Region, Age, and Sex to Glia diversity and CNS Function": "glia across regions",
    "Population-scale cross-disorder atlas of the human prefrontal cortex at single-cell resolution": "PsychAD, prefrontal",
    "Cortical brain samples from C9-ALS, C9-ALS/FTD, C9-FTD patients and age matched controls": "C9-ALS/FTD cortex",
    "A multi-region single nucleus transcriptomic atlas of Parkinson’s disease": "Parkinson's multi-region",
    "Automatic cell-type harmonization and integration across Human Cell Atlas datasets": "Human Cell Atlas, harmonized",
    "Molecular characterization of selectively vulnerable neurons in Alzheimer's Disease": "vulnerable neurons, AD",
    "SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas": "SEA-AD",
    "HYPOMAP: A comprehensive spatio-cellularmap of the human hypothalamus": "HYPOMAP, hypothalamus",
    "Deciphering glial contributions to CSF1R-related disorder via single-nuclear transcriptomic profiling": "CSF1R disorder",
    "Cross-dementia human brain snRNA-seq (Rexach et al 2024)": "cross-dementia",
    "Brain vascular single-cell multi-omics elucidates disease risk associations": "vascular multi-omics",
    "HVS: Human variation study": "Johansen 2023, surgical cortex",
}
cn = C[(C.suspension == "nucleus") & (C.n_pb >= 3)].sort_values("brain_ca4", ascending=False).reset_index(drop=True)
missing = set(cn.collection) - set(SHORT)
if missing:
    raise RuntimeError(f"no short name for {missing}")
aD = mm_axes(fig, 44, 12, 52, 48)
style_axes(aD)
XL, XH = 0.5, 150
for i, q in cn.iterrows():
    y0 = -i
    for v, lo, hi, off, filled in ((q.raw, q.raw_lo, q.raw_hi, 0.17, True), (q.pan, q.pan_lo, q.pan_hi, -0.17, False)):
        hi = XH if (pd.isna(hi) or hi > XH) else hi
        aD.plot([max(lo, XL), hi], [y0 + off] * 2, color=C_CC, lw=0.8, solid_capstyle="butt")
        aD.plot(min(v, XH), y0 + off, "o", color=C_CC, ms=3.0, mfc=C_CC if filled else "white", mew=0.8)
aD.axvline(1, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=0)
logx(aD, [0.5, 1, 2, 5, 10, 20, 50, 100])
aD.set_xlim(XL, XH)
aD.set_yticks(-np.arange(len(cn)))
aD.set_yticklabels([f"{SHORT[c]} ({n})" for c, n in zip(cn.collection, cn.n_pb)])
aD.set_ylim(-len(cn) + 0.4, 0.6)
aD.set_xlabel(f"Choriocapillaris / brain collection, {gene('CA4')}")
aD.plot([], [], "o", color=C_CC, ms=3.0, label="raw")
aD.plot([], [], "o", color=C_CC, ms=3.0, mfc="white", mew=0.8, label="pan-endothelial")
aD.legend(loc="upper right", frameon=False, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, aD, "D", dx_mm=-40)

# ---------------------------------------------------------------- E: brain datasets
d3 = D[(D.suspension == "nucleus") & (D.n_pb >= 3)].sort_values("dataset_id").reset_index(drop=True)
aE = mm_axes(fig, 124, 12, 44, 48)
style_axes(aE)
rng = np.random.default_rng(1)
jit = rng.uniform(-0.18, 0.18, len(d3))
for j, (col_v, col_cc, lab) in enumerate((("ca4", "cc_ca4", "raw"), ("pan", "cc_pan", "pan-endothelial"))):
    isj = (d3.collection == "Transcriptomic cytoarchitecture reveals principles of human neocortex organization").to_numpy()
    aE.scatter(j + jit[~isj], d3[col_v][~isj], s=7, color=C_CTL, lw=0, zorder=2)
    aE.scatter(j + jit[isj], d3[col_v][isj], s=7, color=C_BR, lw=0, zorder=3)
    aE.plot([j - 0.38, j + 0.38], [d3[col_cc].iloc[0]] * 2, color=C_CC, lw=1.2, zorder=4)
aE.set_yscale("log")
aE.yaxis.set_major_locator(FixedLocator([0.03, 0.1, 0.3, 1, 3, 10]))
aE.yaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:g}"))
aE.yaxis.set_minor_locator(NullLocator())
aE.set_xticks([0, 1])
aE.set_xticklabels(["raw", "pan-endothelial"])
aE.set_xlim(-0.6, 1.6)
aE.set_ylim(0.025, 12)
aE.set_ylabel(f"Brain dataset median {gene('CA4')} (CP10K)")
panel_letter(fig, aE, "E", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
