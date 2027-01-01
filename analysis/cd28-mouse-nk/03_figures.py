#!/usr/bin/env python3
"""Figure 1 of cd28-mouse-nk (reads results/ and numbers.json only)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Patch

from common import HERE, RES, FIG
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
BULK = pd.read_csv(RES / "bulk_rna_cd28.tsv", sep="\t")
HAO_DON = pd.read_csv(RES / "hao_donor_fractions.tsv", sep="\t")
TRI = pd.read_csv(RES / "triana_fractions.tsv", sep="\t")
PAX = pd.read_csv(RES / "paxdb_kim2014.tsv", sep="\t")

SITE = HERE.parents[1] / "site/assets/figures/cd28-mouse-nk"
FIG.mkdir(exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)

HUM, MOU, VIO, DUSTY = PAL["blue"], PAL["mauve"], PAL["violet"], PAL["dusty"]

fig = new_figure(131)

# ------------------------------------------------------------------ A. Knock-in regulatory schematic
ax = mm_axes(fig, 4, 75, 74, 48)
ax.set_xlim(0, 100)
ax.set_ylim(0, 68)
ax.axis("off")

def box(x, y, w, h, fc, ec=INK, lw=0.5, label="", fs=6, ls="-"):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.4",
                       facecolor=fc, edgecolor=ec, lw=lw, ls=ls, zorder=2)
    ax.add_patch(p)
    if label:
        ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=fs, color=INK, zorder=3)

# Top track: Humanized CD28 knock-in mouse
ax.text(1, 63, "Humanized CD28 knock-in mouse", ha="left", va="center", fontsize=6.5)
box(1, 49, 25, 9, PAL["magenta_light"], ec=MOU, lw=0.6, label=f"Mouse {gene('Cd28')}\nregulation", fs=5.6)
box(28, 49, 24, 9, PAL["blue_light"], ec=HUM, lw=0.6, label="Human CD28\nextracellular", fs=5.6)
ax.annotate("", xy=(61, 56), xytext=(53, 53.5), arrowprops=dict(arrowstyle="->", lw=0.6, color=INK))
ax.annotate("", xy=(61, 44.5), xytext=(53, 53.5), arrowprops=dict(arrowstyle="->", lw=0.6, color=INK))
box(62, 52, 36, 8, PAL["light"], ec=INK, lw=0.45, label="Mouse T cells: hCD28+", fs=5.8)
# Untested prediction: dashed outline
box(62, 39.5, 36, 10, PAL["magenta_light"], ec=MOU, lw=0.7, ls=(0, (3, 1.5)),
    label="Mouse NK cells: hCD28+\n(predicted)", fs=5.8)

# Subtle divider
ax.plot([1, 98], [34.5, 34.5], color=PAL["light"], lw=0.7)

# Bottom track: Human patients
ax.text(1, 29, "Human patients", ha="left", va="center", fontsize=6.5)
box(1, 15, 25, 9, PAL["blue_light"], ec=HUM, lw=0.6, label=f"Human {gene('CD28')}\nregulation", fs=5.6)
box(28, 15, 24, 9, PAL["blue_light"], ec=HUM, lw=0.6, label="Human CD28\nextracellular", fs=5.6)
ax.annotate("", xy=(61, 22), xytext=(53, 19.5), arrowprops=dict(arrowstyle="->", lw=0.6, color=INK))
ax.annotate("", xy=(61, 11), xytext=(53, 19.5), arrowprops=dict(arrowstyle="->", lw=0.6, color=INK))
box(62, 18, 36, 8, PAL["light"], ec=INK, lw=0.45, label="Human T cells: CD28+", fs=5.8)
box(62, 7, 36, 8, "white", ec=PAL["mid"], lw=0.5, label="Human NK cells: CD28-", fs=5.8)

panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=2.5)

# ------------------------------------------------------------------ B. Cross-species NK/CD4 RNA ratio
ax = mm_axes(fig, 114, 75, 54, 48)
RATIOS = [
    ("Haemopedia (mouse)", N["haem_mouse_nk_to_cd4_ratio"], MOU, True),
    ("ImmGen ULI (mouse)", N["immgen_nk_to_cd4_ratio"], MOU, True),
    ("OneK1K scRNA (human)", N["onek1k_nk_to_cd4n_ratio"], DUSTY, True),
    ("AIDA scRNA (human)", N["aida_nk_to_cd4n_ratio"], DUSTY, True),
    ("HPA blood (human)", N["hpa_human_nk_to_cd4_ratio"], HUM, True),
    ("Monaco (human)", N["monaco_human_nk_to_cd4_ratio"], HUM, True),
    ("Haemopedia (human)", N["haem_human_nk_to_cd4_ratio"], HUM, True),
    ("Schmiedel/DICE (human)", N["schmiedel_human_nk_to_cd4_ratio"], HUM, True),
]
nr = len(RATIOS)
ax.axhline(nr - 2.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
for i, (lab, val, col, _) in enumerate(RATIOS):
    y = nr - 1 - i
    ax.plot([0.0008, val], [y, y], color=col, lw=1.1, zorder=2)
    ax.scatter([val], [y], s=22, facecolor=col, edgecolor=INK, lw=0.4, zorder=3)
    ax.text(0.00065, y, lab, ha="right", va="center", fontsize=6)

# Also show ImmGen splenic NK maturation subset ratios as small open circles on the ImmGen row
im_cd4 = N["immgen_cd4_sp_cpm"]
for sub_val in [N["immgen_nk_27m11bp_sp_cpm"] / im_cd4,
                N["immgen_nk_27p11bp_sp_cpm"] / im_cd4,
                N["immgen_nk_27p11bm_sp_cpm"] / im_cd4]:
    ax.scatter([sub_val], [nr - 2], s=11, facecolor="white", edgecolor=MOU, lw=0.6, zorder=2.5)

ax.set_xscale("log")
ax.set_xlim(0.0008, 0.7)
ax.set_ylim(-0.6, nr - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0.001, 0.01, 0.1])
ax.set_xticklabels(["0.001", "0.01", "0.1"])
ax.set_xlabel(f"NK / CD4 T {gene('CD28')} RNA ratio")
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-30, dy_mm=2.5)

# ------------------------------------------------------------------ C. ImmGen ULI mouse immune subsets
ax = mm_axes(fig, 28, 15, 42, 44)
IM_ROWS = [
    ("Naive CD4 T (Sp)", "T.4.Nve.Sp", PAL["mid"]),
    ("CD4 T (Sp)", "T.4.19-8-TCRb+CD4+.Sp", PAL["mid"]),
    ("Naive CD8 T (Sp)", "T.8.Nve.Sp", PAL["mid"]),
    ("NK CD27+CD11b- (Sp)", "NK.27+11b-.Sp", MOU),
    ("NK CD27+CD11b+ (Sp)", "NK.27+11b+.Sp", MOU),
    ("NK CD27-CD11b+ (Sp)", "NK.27-11b+.Sp", MOU),
    ("pDC (Sp)", "DC.pDC.Sp", VIO),
    ("Follicular B (Sp)", "B.Fo.Sp", PAL["light"]),
    ("Classical mono (Bl)", "Mo.6C+II-.Bl", PAL["light"]),
]
im_b = BULK[BULK.dataset == "ImmGen_ULI"].set_index("celltype")["value"]
ni = len(IM_ROWS)
for i, (lab, ct, col) in enumerate(IM_ROWS):
    y = ni - 1 - i
    val = float(im_b.loc[ct])
    ax.barh(y, np.log10(val + 1.0), height=0.62, facecolor=col, edgecolor=INK, lw=0.4, zorder=2)
    ax.text(-0.08, y, lab, ha="right", va="center", fontsize=5.8)

ax.set_xlim(0, 3.15)
ax.set_ylim(-0.6, ni - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ticks = [0, 10, 100, 1000]
ax.set_xticks([np.log10(t + 1) for t in ticks])
ax.set_xticklabels(["0", "10", "100", "1,000"])
ax.set_xlabel(f"Mouse ImmGen {gene('Cd28')} (CPM)")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-26, dy_mm=3.0)

# ------------------------------------------------------------------ D. Human surface protein (Hao CITE-seq & Triana AbSeq)
ax = mm_axes(fig, 96, 15, 34, 44)
hao_d = HAO_DON[HAO_DON.donor != "all"]
tri_h_d = TRI[(TRI.dataset == "Healthy") & (TRI.group != "all")]
tri_200_s = TRI[(TRI.dataset == "200AB_projected") & (TRI.group != "all")]

PROT_ROWS = [
    ("Hao PBMC\n(centered)", N["hao_nk_frac_centred"], hao_d["cd28_centred_frac"].values, HUM),
    ("Hao PBMC\n(CLR)", N["hao_nk_frac_clr"], hao_d["cd28_clr_frac"].values, HUM),
    ("Triana BM\n(centered)", N["triana_healthy_frac_centred"], tri_h_d["cd28_centred_frac"].values, DUSTY),
    ("Triana BM\n(CLR)", N["triana_healthy_frac_clr"], tri_h_d["cd28_clr_frac"].values, DUSTY),
    ("Triana BM+blood\n(centered)", N["triana_200ab_tissue_mean_frac_centred"], tri_200_s["cd28_centred_frac"].values, VIO),
    ("Triana BM+blood\n(CLR)", N["triana_200ab_tissue_mean_frac_clr"], tri_200_s["cd28_clr_frac"].values, VIO),
]
np_rows = len(PROT_ROWS)
rng = np.random.default_rng(11)
ax.axvline(0.0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.axvline(1.0, color=PAL["mid"], lw=0.5, zorder=0)
ax.axvline(0.15, color=INK, lw=0.45, ls=(0, (3, 2)), zorder=1)

for i, (lab, pool, pts, col) in enumerate(PROT_ROWS):
    y = np_rows - 1 - i
    jit = rng.uniform(-0.16, 0.16, len(pts))
    ax.scatter(pts, y + jit, s=9, facecolor=PAL["blue_light"], edgecolor=col, lw=0.5, zorder=2)
    ax.plot([pool, pool], [y - 0.28, y + 0.28], color=INK, lw=1.1, zorder=4)
    ax.text(-0.24, y, lab, ha="right", va="center", fontsize=5.6)

# Mark B-naive negative control on Hao rows
ax.scatter([N["hao_bnaive_frac_centred"]], [np_rows - 1], s=14, marker="D", facecolor="white", edgecolor=INK, lw=0.6, zorder=5, label="Naive B")
ax.scatter([N["hao_bnaive_frac_clr"]], [np_rows - 2], s=14, marker="D", facecolor="white", edgecolor=INK, lw=0.6, zorder=5)
ax.legend(loc="lower right", bbox_to_anchor=(1.02, 1.01), handletextpad=0.3, fontsize=5.8)

ax.set_xlim(-0.20, 1.08)
ax.set_ylim(-0.6, np_rows - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0, 0.5, 1.0])
ax.set_xticklabels(["0\n(Mono)", "0.5", "1\n(CD4 T)"])
ax.set_xlabel("NK CD28 protein fraction", labelpad=3.0)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-21, dy_mm=3.0)

# ------------------------------------------------------------------ E. Epitope-independent mass spectrometry (Kim 2014 / PaxDb)
ax = mm_axes(fig, 143, 15, 26, 44)
MARKERS = [("CD28", "CD28"), ("CD3E", "CD3E"), ("CD4", "CD4"), ("NCAM1", "CD56"), ("PRF1", "Perforin")]
nm = len(MARKERS)
pax_idx = PAX.set_index(["celltype", "gene"])["ppm"]

for i, (gkey, lab) in enumerate(MARKERS):
    y = nm - 1 - i
    v_cd4 = float(pax_idx.loc[("CD4 T cells", gkey)])
    v_nk = float(pax_idx.loc[("NK cells", gkey)])
    ax.barh(y + 0.17, np.log10(v_cd4 + 1.0), height=0.30, facecolor=PAL["mid"], edgecolor=INK, lw=0.4, zorder=2)
    ax.barh(y - 0.17, np.log10(v_nk + 1.0), height=0.30, facecolor=HUM, edgecolor=INK, lw=0.4, zorder=2)
    if v_nk == 0:
        ax.text(0.08, y - 0.17, "ND", ha="left", va="center", fontsize=5.5, color=INK)
    if v_cd4 == 0:
        ax.text(0.08, y + 0.17, "ND", ha="left", va="center", fontsize=5.5, color=INK)
    ax.text(-0.10, y, lab, ha="right", va="center", fontsize=5.8)

ax.set_xlim(0, 3.8)
ax.set_ylim(-0.6, nm - 0.4)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
pticks = [0, 10, 100, 1000]
ax.set_xticks([np.log10(t + 1) for t in pticks])
ax.set_xticklabels(["0", "10", "100", "1,000"])
ax.set_xlabel("Human protein (ppm)")

handles = [
    Patch(facecolor=PAL["mid"], edgecolor=INK, lw=0.4, label="CD4 T"),
    Patch(facecolor=HUM, edgecolor=INK, lw=0.4, label="NK"),
]
ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.02, 1.01), ncol=2, columnspacing=0.6, handletextpad=0.3, fontsize=5.8)
style_axes(ax)
panel_letter(fig, ax, "E", dx_mm=-11, dy_mm=3.0)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
