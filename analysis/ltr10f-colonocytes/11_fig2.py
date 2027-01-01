"""Figure 2: why bulk comparisons called LTR10F cancer-specific, and what is known about activity (step 11).

Reads results/ tables and numbers.json; writes figures/fig2.{pdf,png} and site/assets/figures/ltr10f-colonocytes/fig2.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
NUM = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "ltr10f-colonocytes" / "fig2.png"
C_N, C_P, C_T = PAL["blue"], PAL["violet"], PAL["magenta"]

comp = pd.read_csv(RES / "composition.tsv", sep="\t")
ct = pd.read_csv(RES / "contrasts.tsv", sep="\t").set_index("name")
mbc = pd.read_csv(RES / "marks_by_class.tsv", sep="\t").set_index("cls")
cp = pd.read_csv(RES / "copy_table.tsv", sep="\t")
rt = pd.read_csv(RES / "rna_tests.tsv", sep="\t")

fig = new_figure(height_mm=112)
SHORT = {"colonocyte_only": "Colonocyte\nonly", "both": "Both", "tumour_only": "Tumor\nonly", "neither": "Neither",
         "shuffled": "Shuffled"}

# ------------------------------------------------------------------ A: colonocytes are a minority of normal tissue cells
axA = mm_axes(fig, 13, 66, 38, 38)
style_axes(axA, grid=True)
sets = [("N_tissue", "Becker,\nnormal donors"), ("G273_tissue", "Ascending\ncolon"), ("G184_tissue", "Transverse\ncolon")]
for i, (t, lab) in enumerate(sets):
    d = comp[comp.tissue == t].sort_values("donor")
    for r in d.itertuples():
        axA.plot([i - 0.15, i + 0.15], [r.frac_cells * 100, r.frac_LTR10F_insertions * 100], color=PAL["mid"], lw=0.5,
                 zorder=2)
    axA.scatter(np.full(len(d), i - 0.15), d.frac_cells * 100, s=7, color=PAL["ink2"], edgecolor="none", zorder=3,
                label="Nuclei" if i == 0 else None)
    axA.scatter(np.full(len(d), i + 0.15), d.frac_LTR10F_insertions * 100, s=7, color=C_N, edgecolor="none", zorder=3,
                label="LTR10F insertions" if i == 0 else None)
axA.set_xticks(range(len(sets)))
axA.set_xticklabels([s[1] for s in sets])
axA.set_xlim(-0.5, len(sets) - 0.5)
axA.set_ylim(0, 100)
axA.set_ylabel("Share from colonocytes (%)")
axA.legend(loc="upper left", fontsize=5.5)
panel_letter(fig, axA, "A", dx_mm=-11)

# ------------------------------------------------------------------ B: the comparator decides the sign
axB = mm_axes(fig, 80, 66, 26, 38)
style_axes(axB)
rows = [("Tumor vs normal tissue,\nall nuclei", "Ttissue_vs_Ntissue_norm_F", PAL["ink2"]),
        ("Tumor epithelium vs\nnormal stem cells", "T_vs_Nstem_norm_F", C_P),
        ("Tumor epithelium vs\ntransit-amplifying cells", "T_vs_NTA_norm_F", C_P),
        ("Tumor epithelium vs\nmature colonocytes", "T_vs_Ncol_norm_F", INK)]  # black, as the primary contrast in Fig. 1C
for i, (lab, k, col) in enumerate(rows):
    y = len(rows) - 1 - i
    r = ct.loc[k]
    axB.plot([r.lo, r.hi], [y, y], color=col, lw=0.8)
    axB.scatter([r.est], [y], s=9, color=col, edgecolor="none", zorder=3)
axB.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
axB.set_yticks(range(len(rows)))
axB.set_yticklabels([r[0] for r in rows][::-1])
axB.tick_params(axis="y", length=0)
axB.spines["left"].set_visible(False)
axB.set_ylim(-0.6, len(rows) - 0.4)
axB.set_xlabel("LTR10F, tumor minus\nnormal (log2)")
panel_letter(fig, axB, "B", dx_mm=-27)

# ------------------------------------------------------------------ C: Roadmap active states (the subtraction used in bulk)
axC = mm_axes(fig, 137, 66, 32, 32)
style_axes(axC)
axC.grid(axis="x", color=PAL["light"], lw=0.4)
axC.set_axisbelow(True)
cls = [c for c in ["colonocyte_only", "both", "tumour_only", "neither", "shuffled"] if c in mbc.index]
w = 0.38
for i, k in enumerate(cls):
    y = len(cls) - 1 - i
    axC.barh(y + w / 2, mbc.loc[k, "frac_active_any_adult"] * 100, height=w, color=PAL["mid"], edgecolor="none",
             label="Any of 37 adult tissues" if i == 0 else None)
    axC.barh(y - w / 2, mbc.loc[k, "frac_active_colon"] * 100, height=w, color=C_N, edgecolor="none",
             label="Colon or rectum" if i == 0 else None)
axC.set_yticks(range(len(cls)))
axC.set_yticklabels([f"{SHORT[k]} ({int(mbc.loc[k, 'n'])})".replace("\n", " ") for k in cls][::-1])
axC.tick_params(axis="y", length=0)
axC.set_xlabel("Copies in an active\nRoadmap state (%)")
axC.set_xlim(0, 100)
axC.set_ylim(-0.6, len(cls) - 0.4)
axC.legend(loc="lower left", bbox_to_anchor=(-0.05, 1.0), fontsize=5.5, ncol=1, borderaxespad=0.2)
panel_letter(fig, axC, "C", dx_mm=-25, dy_mm=7.5)

# ------------------------------------------------------------------ D: H3K27ac in normal mucosa and in HCT116
axD = mm_axes(fig, 13, 12, 60, 34)
style_axes(axD, grid=True)
f = cp[cp.subfamily == "LTR10F"].copy()
f["cls"] = np.select([f.open_N_col & ~f.open_T, f.open_N_col & f.open_T, ~f.open_N_col & f.open_T],
                     ["colonocyte_only", "both", "tumour_only"], "neither")
pos, data, cols = [], [], []
dcls = [k for k in cls if k != "shuffled"]
for i, k in enumerate(dcls):
    g = f[f.cls == k]
    for j, (col_name, colr) in enumerate((("h3k27ac_mucosa_mean", C_N), ("h3k27ac_ENCFF417BKP", C_T))):
        v = g[col_name].dropna().to_numpy()
        if len(v) == 0:
            continue
        pos.append(i + (j - 0.5) * 0.36)
        data.append(np.log2(v + 0.1))
        cols.append(colr)
bp = axD.boxplot(data, positions=pos, widths=0.3, patch_artist=True, showfliers=False, medianprops=dict(color=INK, lw=0.8),
                 whiskerprops=dict(color=INK, lw=0.5), capprops=dict(color=INK, lw=0.5),
                 boxprops=dict(edgecolor=INK, lw=0.5))
for b, c in zip(bp["boxes"], cols):
    b.set_facecolor(c)
axD.set_xticks(range(len(dcls)))
axD.set_xticklabels([f"{SHORT[k]}\n({int(mbc.loc[k, 'n'])})".replace("\nonly\n", " only\n") for k in dcls])
axD.axhline(np.log2(NUM["h3k27ac_mucosa_shuffle_p95"] + 0.1), color=C_N, lw=0.5, ls=(0, (2, 2)))
axD.axhline(np.log2(NUM["h3k27ac_hct116_shuffle_p95"] + 0.1), color=C_T, lw=0.5, ls=(0, (2, 2)))
axD.set_ylabel("H3K27ac at LTR10F copies\nlog2(fold over control + 0.1)")
axD.scatter([], [], marker="s", s=12, color=C_N, label="Normal colon and rectal mucosa (5)")
axD.scatter([], [], marker="s", s=12, color=C_T, label="HCT116 colorectal cancer cells")
axD.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=5.5, ncol=2, columnspacing=1.0, handletextpad=0.2)
axD.set_xlim(-0.6, len(dcls) - 0.4)
panel_letter(fig, axD, "D", dx_mm=-11, dy_mm=6)

# ------------------------------------------------------------------ E: nearest gene expressed in colonocytes (R1)
axE = mm_axes(fig, 89, 12, 32, 34)
style_axes(axE, grid=True)
r1 = rt[rt.test == "R1"]
sets1 = [("LTR10F_open_Ncol", "LTR10F\nopen", C_N), ("LTR10F_closed_Ncol", "LTR10F\nclosed", PAL["light"]),
         ("shuffled_open_Ncol", "Shuffled\nopen", PAL["ink2"]), ("shuffled_all", "Shuffled\nall", PAL["mid"])]
w = 0.38
for i, (s1, lab, col) in enumerate(sets1):
    for j, tag in enumerate(("becker", "pelka")):
        r = r1[(r1.set == s1) & (r1.data == tag)]
        if r.empty:
            continue
        axE.bar(i + (j - 0.5) * w, float(r.value.iloc[0]) * 100, width=w, color=col, edgecolor=INK if j else "none",
                lw=0.4, hatch="////" if j else None)
axE.set_xticks(range(len(sets1)))
axE.set_xticklabels([s[1] for s in sets1], fontsize=5)
axE.set_ylim(0, 100)
axE.set_ylabel("Nearest gene expressed\nin colonocytes (%)")
axE.legend(handles=[Patch(facecolor="white", edgecolor=INK, lw=0.4, label="Becker snRNA-seq"),
                    Patch(facecolor="white", edgecolor=INK, lw=0.4, hatch="////", label="Pelka scRNA-seq")],
           loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=5.5, ncol=2, columnspacing=0.8, handlelength=1.2,
           handletextpad=0.3)
panel_letter(fig, axE, "E", dx_mm=-11, dy_mm=6)

# ------------------------------------------------------------------ F: nearest-gene RNA bias follows accessibility bias (R2)
axF = mm_axes(fig, 148, 12, 20, 34)
style_axes(axF)
r2 = rt[rt.test == "R2"]
items = [("LTR10F, Becker", "LTR10F_open_either", "becker", C_T), ("LTR10F, Pelka", "LTR10F_open_either", "pelka", C_T),
         ("Shuffled, Becker", "shuffled_open_either", "becker", PAL["ink2"]),
         ("Shuffled, Pelka", "shuffled_open_either", "pelka", PAL["ink2"])]
for i, (lab, s2, tag, col) in enumerate(items):
    r = r2[(r2.set == s2) & (r2.data == tag)].iloc[0]
    y = len(items) - 1 - i
    axF.plot([r.lo, r.hi], [y, y], color=col, lw=0.8)
    axF.scatter([r.value], [y], s=9, color=col, edgecolor="none", zorder=3)
axF.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
axF.set_yticks(range(len(items)))
axF.set_yticklabels([i[0] for i in items][::-1])
axF.tick_params(axis="y", length=0)
axF.spines["left"].set_visible(False)
axF.set_ylim(-0.6, len(items) - 0.4)
axF.set_xlim(-0.05, 0.6)
axF.set_xlabel("Spearman correlation")
panel_letter(fig, axF, "F", dx_mm=-20, dy_mm=6)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("fig2 written")
