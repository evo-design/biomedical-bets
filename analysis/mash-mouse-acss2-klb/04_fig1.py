"""Figure 1 for mash-mouse-acss2-klb: Mouse MASH models lower liver Acss2 and Klb along with
sterol-synthesis genes, whereas human MASH cohorts change them little and mouse fructose chow raises Acss2.

Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies PNG to
site/assets/figures/mash-mouse-acss2-klb/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "mash-mouse-acss2-klb" / "fig1.png"

C_H = PAL["blue"]
C_M = PAL["magenta"]
C_V = PAL["violet"]
C_S = PAL["sage"]
C_ML = PAL["magenta_light"]
C_D = PAL["dusty_dark"]

hf = pd.read_csv(RES / "human_focal.tsv", sep="\t")
mf = pd.read_csv(RES / "mouse_focal.tsv", sep="\t")
bg = pd.read_csv(RES / "ortholog_background.tsv.gz", sep="\t")
sc = pd.read_csv(RES / "cholesterol_scores.tsv", sep="\t")

fig = new_figure(height_mm=70)
rng = np.random.default_rng(11)

# ------------------------------------------------------------------ A: Cross-species LFC across 6 key genes
axA = mm_axes(fig, 11, 14, 37, 45)
style_axes(axA)

genes_a = [
    ("ACSS2", "Acss2"),
    ("KLB", "Klb"),
    ("ACLY", "Acly"),
    ("SQLE", "Sqle"),
    ("FASN", "Fasn"),
    ("ME2", "Me2"),
]
m_mash_f = mf[mf["group"].isin(["mash_discovery", "mash_extra"])]

for i, (gh, gm) in enumerate(genes_a):
    hd = hf[(hf["gene"] == gh) & (hf["group"] == "discovery")]["lfc"].to_numpy()
    hi = hf[(hf["gene"] == gh) & (hf["group"] == "independent")]["lfc"].to_numpy()
    h_all = np.concatenate([hd, hi])
    md = m_mash_f[(m_mash_f["gene"] == gm) & (m_mash_f["group"] == "mash_discovery")]["lfc"].to_numpy()
    me = m_mash_f[(m_mash_f["gene"] == gm) & (m_mash_f["group"] == "mash_extra")]["lfc"].to_numpy()
    m_all = np.concatenate([md, me])

    xh_d = i - 0.18 + rng.uniform(-0.06, 0.06, len(hd))
    xh_i = i - 0.18 + rng.uniform(-0.06, 0.06, len(hi))
    axA.scatter(xh_d, hd, s=6.5, color=C_H, edgecolor="white", linewidth=0.25, zorder=3)
    axA.scatter(xh_i, hi, s=6.5, facecolor="white", edgecolor=C_H, linewidth=0.55, zorder=3)
    axA.plot([i - 0.31, i - 0.05], [np.median(h_all)] * 2, color=PAL["ink"], lw=0.85, zorder=4)

    xm_d = i + 0.18 + rng.uniform(-0.06, 0.06, len(md))
    xm_e = i + 0.18 + rng.uniform(-0.06, 0.06, len(me))
    axA.scatter(xm_d, md, s=6.5, color=C_M, edgecolor="white", linewidth=0.25, zorder=3)
    axA.scatter(xm_e, me, s=6.5, facecolor="white", edgecolor=C_M, linewidth=0.55, zorder=3)
    axA.plot([i + 0.05, i + 0.31], [np.median(m_all)] * 2, color=PAL["ink"], lw=0.85, zorder=4)

axA.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
axA.set_xticks(range(len(genes_a)))
axA.set_xticklabels([gene(gh) for gh, _ in genes_a], rotation=42, ha="right", rotation_mode="anchor")
axA.set_xlim(-0.6, len(genes_a) - 0.4)
axA.set_ylim(-5.6, 3.2)
axA.set_yticks([-4, -2, 0, 2])
axA.set_ylabel("Log$_2$ fold change")
axA.legend(
    handles=[
        Line2D([], [], marker="o", ls="", color=C_H, ms=3.0, label=f"Human ({N['n_human_total_cohorts']})"),
        Line2D([], [], marker="o", ls="", color=C_M, ms=3.0, label=f"Mouse ({N['n_mouse_mash_total']})"),
    ],
    loc="lower left", bbox_to_anchor=(-0.02, 0.0),
)
panel_letter(fig, axA, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: 10,430 orthologs Z-Z scatter
axB = mm_axes(fig, 59, 14, 31, 45)
style_axes(axB)

axB.add_patch(Rectangle((2.0, -16.5), 14.5, 12.5, facecolor=C_ML, alpha=0.28, edgecolor=C_M, lw=0.45, ls=(0, (2, 2)), zorder=0))
axB.axhline(0, color=PAL["light"], lw=0.5, zorder=1)
axB.axvline(0, color=PAL["light"], lw=0.5, zorder=1)
axB.scatter(bg["Hz"], bg["Mz"], s=0.6, color=PAL["mid"], linewidth=0, rasterized=True, zorder=2)

highlights = [
    ("ACSS2", C_M, (-0.5, -13.6), "right"),
    ("KLB", C_M, (8.6, -8.3), "left"),
    ("ACLY", C_M, (12.6, -1.4), "center"),  # mouse Z -3.73, just above the shaded box
    ("SQLE", C_M, (12.0, -13.2), "center"),
    ("FASN", PAL["ink2"], (9.8, 3.6), "left"),
    ("ME2", PAL["ink2"], (9.2, 11.8), "left"),
]
bg_idx = bg.set_index("gene_h")
for g, col, xy, ha in highlights:
    r = bg_idx.loc[g]
    axB.scatter([r["Hz"]], [r["Mz"]], s=11 if col == C_M else 8.5, color=col, edgecolor="white", linewidth=0.3, zorder=5)
    axB.annotate(
        gene(g), (r["Hz"], r["Mz"]), xytext=xy, textcoords="data", fontsize=6,
        ha=ha, va="center",
        arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=1, shrinkB=2),
    )

XLIM_B, YLIM_B = (-12.0, 16.0), (-16.0, 16.5)
assert bg["Hz"].between(*XLIM_B).all() and bg["Mz"].between(*YLIM_B).all(), "orthologs outside panel B limits"
axB.set_xlim(*XLIM_B)
axB.set_ylim(*YLIM_B)
axB.set_xticks([-8, 0, 8, 16])
axB.set_yticks([-15, -10, -5, 0, 5, 10, 15])
axB.set_xlabel("Human 6-cohort Stouffer Z")
axB.set_ylabel("Mouse 7-model Stouffer Z")
panel_letter(fig, axB, "B", dx_mm=-10)

# ------------------------------------------------------------------ C: SREBP2 score vs Acss2 in mouse models
axC = mm_axes(fig, 101, 14, 31, 45)
style_axes(axC)

ms = sc[sc["species"] == "mouse"].copy()
m_chol = ms[ms["category"] == "cholesterol_mash"]
m_nochol = ms[ms["category"] == "no_chol_mash"]
m_lowchol = ms[ms["category"] == "low_chol_mash"]
m_fruct = ms[ms["dataset"] == "GSE110710_fructose"]
m_dext = ms[ms["dataset"] == "GSE110710_dextrose"]

axC.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
axC.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
axC.scatter(m_chol["srebp2_score"], m_chol["acss2_lfc"], s=14, color=C_M, edgecolor="white", linewidth=0.35, zorder=4)
axC.scatter(m_nochol["srebp2_score"], m_nochol["acss2_lfc"], s=14, facecolor="white", edgecolor=C_M, linewidth=0.7, zorder=4)
axC.plot(m_lowchol["srebp2_score"], m_lowchol["acss2_lfc"], ls="", marker="o", ms=4.1, fillstyle="left", color=C_M,
         markerfacecoloralt="white", markeredgecolor=C_M, markeredgewidth=0.7, zorder=4)
axC.scatter(m_fruct["srebp2_score"], m_fruct["acss2_lfc"], s=20, marker="D", color=C_S, edgecolor=PAL["ink"], linewidth=0.4, zorder=5)
axC.scatter(m_dext["srebp2_score"], m_dext["acss2_lfc"], s=15, marker="D", facecolor="white", edgecolor=C_S, linewidth=0.6, zorder=4)

annots = [
    ("GSE301751_GAN1", "GAN-1", (-2.2, -2.55), "center"),
    ("GSE256063_AMLN", "AMLN", (-0.95, -1.62), "left"),
    ("GSE120977_CDAHFD", "CDAHFD", (1.65, 0.85), "center"),
    ("GSE156918_MCD", "MCD", (-0.15, -3.30), "left"),
    ("GSE275176_HFHS", "HFHS", (0.28, -0.58), "left"),
    ("GSE110710_fructose", "Fructose\nchow", (1.18, 1.55), "left"),
    ("GSE110710_dextrose", "Dextrose\nchow", (-0.55, 0.62), "right"),
]
ms_idx = ms.set_index("dataset")
for ds_id, lab, xy, ha in annots:
    r = ms_idx.loc[ds_id]
    axC.annotate(
        lab, (r["srebp2_score"], r["acss2_lfc"]), xytext=xy, textcoords="data", fontsize=6,
        ha=ha, va="center",
        arrowprops=dict(arrowstyle="-", lw=0.38, color=PAL["ink2"], shrinkA=1, shrinkB=2.5),
    )

axC.set_xlim(-3.15, 2.55)
axC.set_ylim(-3.8, 2.35)
axC.set_xticks([-2, 0, 2])
axC.set_yticks([-3, -2, -1, 0, 1, 2])
axC.set_xlabel("SREBP2-target score (log$_2$ FC)")
axC.set_ylabel(f"Mouse {gene('Acss2')} log$_2$ fold change")
axC.legend(
    handles=[
        Line2D([], [], marker="o", ls="", color=C_M, ms=3.0, label="1.25–2% cholesterol"),
        Line2D([], [], marker="o", ls="", fillstyle="left", color=C_M, markerfacecoloralt="white", markeredgecolor=C_M,
               ms=3.0, label="0.2% cholesterol"),
        Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=C_M, ms=3.0, label="No cholesterol"),
    ],
    loc="upper left", bbox_to_anchor=(-0.03, 1.02), fontsize=6, handletextpad=0.25,
)
panel_letter(fig, axC, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: Per-cohort human Z scores (all 8 cohorts)
axD = mm_axes(fig, 147, 14, 23, 45)
style_axes(axD)

cohort_order = [
    ("GSE135251", "GSE135251"),
    ("GSE126848", "GSE126848"),
    ("GSE48452", "GSE48452"),
    ("GSE167523", "GSE167523"),
    ("GSE130970", "GSE130970"),
    ("GSE193066", "GSE193066"),
    ("GSE162694_indep", "GSE162694*"),
    ("GSE213621_indep", "GSE213621*"),
]
ys = np.arange(len(cohort_order))
axD.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
axD.axvline(1.96, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axD.axvline(-1.96, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
axD.axhline(5.5, color=PAL["light"], lw=0.6, zorder=1)

for g, col, mk, dy in [
    ("ACLY", C_D, "^", -0.18),
    ("ACSS2", C_V, "o", 0.0),
    ("KLB", C_S, "s", 0.18),
]:
    sub = hf[hf["gene"] == g].set_index("cohort")
    vals = [sub.loc[c, "z"] for c, _ in cohort_order]
    axD.scatter(vals, ys + dy, s=11, marker=mk, color=col, edgecolor="white", linewidth=0.25, zorder=3)

axD.invert_yaxis()
axD.set_yticks(ys)
axD.set_yticklabels([lab for _, lab in cohort_order], fontsize=6)
axD.set_xlim(-3.4, 8.6)
axD.set_xticks([-2, 0, 2, 4, 6, 8])
axD.set_xlabel("Human cohort Z score")
axD.legend(
    handles=[
        Line2D([], [], marker="^", ls="", color=C_D, ms=3.0, label=gene("ACLY")),
        Line2D([], [], marker="o", ls="", color=C_V, ms=3.0, label=gene("ACSS2")),
        Line2D([], [], marker="s", ls="", color=C_S, ms=2.8, label=gene("KLB")),
    ],
    loc="lower center", bbox_to_anchor=(0.45, 1.01), ncol=3,
    columnspacing=0.5, handletextpad=0.15, handlelength=0.8,
)
panel_letter(fig, axD, "D", dx_mm=-14)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT.with_suffix(".png"), "and", SITE)
