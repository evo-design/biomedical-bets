#!/usr/bin/env python3
"""Figure 1 for dll3-opcs: DLL3 RNA across adult human CNS cell types in CELLxGENE.
Reads results/ only; writes figures/fig1.{pdf,png} and site/assets/figures/dll3-opcs/fig1.png."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, SEQ_BLUE, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "dll3-opcs" / "fig1.png"
OPC = "CL:0002453"
C_OPC, C_NEU, C_OTH = PAL["magenta"], PAL["blue"], PAL["mid"]

num = json.load(open(RES / "numbers_cxg.json"))
cx = pd.read_csv(RES / "cxg_contexts_cns.tsv", sep="\t")
ct = pd.read_csv(RES / "cxg_celltypes_brain.tsv", sep="\t")
co = pd.read_csv(RES / "cxg_collections.tsv", sep="\t")
dp = pd.read_csv(RES / "cxg_datasets_paired.tsv", sep="\t")
pooled = pd.read_csv(RES / "cxg_opc_pooled.tsv", sep="\t", index_col=0)

fig = new_figure(height_mm=118)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 3, 62, 46, 50)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10.9)
axA.axis("off")
# top: a DLL3-directed engager bridges a glioma cell and a T cell
axA.add_patch(Circle((1.9, 8.3), 1.35, facecolor=PAL["blue_light"], edgecolor="none"))
axA.add_patch(Circle((8.2, 8.3), 1.05, facecolor=PAL["sage_light"], edgecolor="none"))
for ang in np.deg2rad([-45, 0, 45]):
    x0, y0 = 1.9 + 1.35 * np.cos(ang), 8.3 + 1.35 * np.sin(ang)
    axA.plot([x0, x0 + 0.45 * np.cos(ang)], [y0, y0 + 0.45 * np.sin(ang)], color=C_OPC, lw=1.4, solid_capstyle="round")
axA.plot([3.75, 7.1], [8.3, 8.3], color=INK, lw=0.8, marker="o", ms=2.6)
axA.text(1.9, 6.65, "glioma cell", ha="center", va="top")
axA.text(8.2, 6.95, "T cell", ha="center", va="top")
axA.text(5.4, 8.6, "engager", ha="center", va="bottom")
axA.text(2.9, 9.75, gene("DLL3"), ha="left", va="bottom")
# bottom: an adult OPC with DLL3 RNA; whether the protein reaches its surface is untested
axA.add_patch(Ellipse((5.0, 3.0), 3.2, 2.1, facecolor=PAL["magenta_light"], edgecolor="none"))
for ang in np.deg2rad([20, 160, 215, 325]):
    axA.plot([5.0 + 1.55 * np.cos(ang), 5.0 + 2.5 * np.cos(ang)], [3.0 + 1.0 * np.sin(ang), 3.0 + 1.7 * np.sin(ang)],
             color=PAL["magenta_light"], lw=1.6, solid_capstyle="round")
rng = np.random.default_rng(3)
for _ in range(7):
    axA.plot(5.0 + rng.uniform(-0.9, 0.9), 3.0 + rng.uniform(-0.5, 0.5), marker="o", ms=1.6, color=C_OPC, ls="none")
axA.text(5.0, 4.55, "?", ha="center", va="bottom")
axA.text(5.0, 1.45, "adult OPC", ha="center", va="top")
axA.text(5.0, 0.6, f"{gene('DLL3')} RNA inside; surface protein untested", ha="center", va="top")
panel_letter(fig, axA, "A", dx_mm=0)

# ------------------------------------------------------------------ B: CNS contexts ranked by DLL3
axB = mm_axes(fig, 88, 64, 30, 46)
style_axes(axB)
short = {"differentiation-committed oligodendrocyte precursor": "committed OPC", "oligodendrocyte precursor cell": "OPC",
         "caudal ganglionic eminence derived GABAergic cortical interneuron": "CGE cortical interneuron",
         "medial ganglionic eminence derived interneuron": "MGE interneuron",
         "caudal ganglionic eminence derived interneuron": "CGE interneuron",
         "central nervous system macrophage": "CNS macrophage", "microglial cell": "microglia",
         "sncg GABAergic cortical interneuron": "SNCG interneuron", "lamp5 GABAergic cortical interneuron": "LAMP5 interneuron",
         "L6b glutamatergic cortical neuron": "L6b neuron"}
tis = {"brain": "brain", "spinal cord": "spinal cord", "central nervous system": "CNS"}
top = cx.head(10)
ref = pd.concat([cx[(cx.cell_type == c) & (cx.cns == "brain")] for c in
                 ("astrocyte", "oligodendrocyte", "microglial cell", "endothelial cell")])
rows = [(f"{short.get(r.cell_type, r.cell_type)}, {tis[r.cns]}", r.cp10k_DLL3, r.n_cells,
         "opc" if "oligodendrocyte precursor" in r.cell_type else
         ("prog" if r.cell_type == "progenitor cell" else ("neu" if r.neuron else "oth")))
        for r in pd.concat([top, ref]).drop_duplicates(["cell_type", "cns"]).itertuples()]
neu = pooled.loc["adult_brain_neuron"]
rows.append(("all neurons, brain", neu.cp10k_DLL3, neu.n_cells, "neu"))
df = pd.DataFrame(rows, columns=["name", "cp10k", "n", "role"]).sort_values("cp10k").reset_index(drop=True)
col = {"opc": C_OPC, "prog": PAL["magenta_light"], "neu": C_NEU, "oth": C_OTH}
y = np.arange(len(df))
axB.barh(y, df.cp10k, color=[col[r] for r in df.role], height=0.7, lw=0)
axB.set_xscale("log")
axB.set_xlim(0.001, 3)
axB.set_yticks(y)
axB.set_yticklabels(df.name)
axB.set_ylim(-0.6, len(df) - 0.4)
axB.tick_params(axis="y", length=0)
axB.axvline(num["opc_cp10k"], color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
axB.set_xlabel(f"{gene('DLL3')} RNA (CP10K)")
panel_letter(fig, axB, "B", dx_mm=-34)

# ------------------------------------------------------------------ C: per collection, OPCs vs all other cells
axC = mm_axes(fig, 141, 64, 28, 46)
style_axes(axC)
names = {"Human Brain Cell Atlas v1.0": "HBCA",
         "SEA-AD: Seattle Alzheimer\u2019s Disease Brain Cell Atlas": "SEA-AD",
         "Transcriptomic cytoarchitecture reveals principles of human neocortex organization": "Neocortex",
         "Single-cell analysis of prenatal and postnatal human cortical development": "Cortex, all ages",
         "Brain matters: Unveiling the Distinct Contributions of Region, Age, and Sex to Glia diversity and CNS Function": "Glia, regions",
         "Multi-omic profiling of the developing human cerebral cortex at the single cell level": "Developing cortex",
         "Single nuclei RNA- sequencing from the white matter of individuals with progressive MS and non-neurological controls": "White matter"}
cc = co.sort_values("opc_frac").reset_index(drop=True)
missing = set(cc.collection_name) - set(names)
if missing:
    raise SystemExit(f"no short name for collections: {missing}")
yc = np.arange(len(cc))
for i, r in enumerate(cc.itertuples()):
    axC.plot([100 * r.other_frac, 100 * r.opc_frac], [i, i], color=PAL["mid2"], lw=0.8, zorder=1)
    axC.errorbar(100 * r.other_frac, i, xerr=[[100 * (r.other_frac - r.other_lo)], [100 * (r.other_hi - r.other_frac)]],
                 fmt="o", ms=3.2, color=PAL["ink2"], elinewidth=0.6, capsize=0, zorder=2)
    axC.errorbar(100 * r.opc_frac, i, xerr=[[100 * (r.opc_frac - r.opc_lo)], [100 * (r.opc_hi - r.opc_frac)]],
                 fmt="o", ms=3.2, color=C_OPC, elinewidth=0.6, capsize=0, zorder=3)
axC.set_yticks(yc)
axC.set_yticklabels([f"{names[r.collection_name]} ({r.opc_n:,})" for r in cc.itertuples()])
axC.tick_params(axis="y", length=0)
axC.set_ylim(-0.6, len(cc) - 0.4)
axC.set_xlim(0, 30)
axC.set_xlabel(f"Cells with {gene('DLL3')} RNA (%)")
axC.plot([], [], "o", ms=3.2, color=C_OPC, label="OPCs")
axC.plot([], [], "o", ms=3.2, color=PAL["ink2"], label="all other cells")
axC.legend(loc="lower right", bbox_to_anchor=(1.04, -0.02))
panel_letter(fig, axC, "C", dx_mm=-26)

# ------------------------------------------------------------------ D: marker matrix (positive controls)
axD = mm_axes(fig, 16, 17, 50, 33)
genes_ = ["DLL3", "PDGFRA", "OLIG2", "MOG", "AQP4", "P2RY12", "CLDN5", "SNAP25"]
cols = [("OPC", OPC), ("oligodendrocyte", "CL:0000128"), ("astrocyte", "CL:0000127"), ("microglia", "CL:0000129"),
        ("endothelial", "CL:0000115")]
M = []
for g in genes_:
    v = [float(ct.loc[ct.cell_type_ontology_term_id == t, f"cp10k_{g}"].iloc[0]) for _, t in cols]
    v.append(float(neu[f"cp10k_{g}"]))
    M.append(v)
M = np.array(M)
Mn = M / M.max(1, keepdims=True)
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
cmap = LinearSegmentedColormap.from_list("b", ["#ffffff"] + SEQ_BLUE[1:6])
axD.imshow(Mn, cmap=cmap, vmin=0, vmax=1, aspect="auto")
axD.set_xticks(range(len(cols) + 1))
axD.set_xticklabels([c for c, _ in cols] + ["neurons"], rotation=40, ha="right", rotation_mode="anchor")
axD.set_yticks(range(len(genes_)))
axD.set_yticklabels([gene(g) for g in genes_])
axD.tick_params(length=0)
for s in axD.spines.values():
    s.set_visible(False)
for i in range(len(genes_)):
    j = int(np.argmax(M[i]))
    axD.add_patch(FancyBboxPatch((j - 0.42, i - 0.38), 0.84, 0.76, boxstyle="square,pad=0", facecolor="none",
                                 edgecolor=INK, lw=0.6))
cax = mm_axes(fig, 68, 30, 2, 16)
cb = fig.colorbar(axD.images[0], cax=cax)
cb.set_ticks([0, 1])
cb.outline.set_visible(False)
cb.ax.tick_params(length=0)
cax.yaxis.set_label_position("right")
cax.set_ylabel("Fraction of row maximum", labelpad=2)
panel_letter(fig, axD, "D", dx_mm=-13)

# ------------------------------------------------------------------ E: paired datasets, OPCs vs all other cells
axE = mm_axes(fig, 98, 13, 34, 37)
style_axes(axE)
floor = 0.003
x = dp.other_cp10k.clip(lower=floor)
yv = dp.opc_cp10k.clip(lower=floor)
hb = dp.collection_name == "Human Brain Cell Atlas v1.0"
axE.scatter(x[hb], yv[hb], s=7, color=C_OPC, alpha=0.75, lw=0, label="HBCA")
axE.scatter(x[~hb], yv[~hb], s=9, color=PAL["violet"], lw=0, label="other collections")
axE.set_xscale("log")
axE.set_yscale("log")
axE.set_xlim(floor * 0.8, 5)
axE.set_ylim(floor * 0.8, 5)
axE.plot([floor * 0.8, 5], [floor * 0.8, 5], color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
axE.set_xlabel(f"All other cells, {gene('DLL3')} CP10K")
axE.set_ylabel(f"OPCs, {gene('DLL3')} CP10K")
axE.legend(loc="upper left", handletextpad=0.1)
panel_letter(fig, axE, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: OPC depth vs neuron depth (mean total counts)
axF = mm_axes(fig, 150, 13, 19, 37)
style_axes(axF)
vals = [pooled.loc["adult_brain_OPC", "mean_total"], pooled.loc["adult_brain_neuron", "mean_total"]]
axF.bar([0, 1], np.array(vals) / 1000, color=[C_OPC, C_NEU], width=0.65, lw=0)
axF.set_xticks([0, 1])
axF.set_xticklabels(["OPCs", "neurons"])
axF.set_ylabel("Mean counts per nucleus (thousands)")
panel_letter(fig, axF, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(f"{OUT}.png", SITE)
print("wrote", OUT)
