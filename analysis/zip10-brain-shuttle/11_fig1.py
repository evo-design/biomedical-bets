"""Figure 1 for zip10-brain-shuttle. Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies the
PNG to site/assets/figures/zip10-brain-shuttle/fig1.png."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403
from common import RANK_EXCLUDE  # noqa: E402  (the 12 genes used to call endothelial nuclei)

RES = HERE / "results"
NUM = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "zip10-brain-shuttle" / "fig1.png"
SHUTTLES = ["TFRC", "INSR", "IGF1R", "SLC3A2", "BSG", "SLC2A1", "ALPL", "LRP1"]
PROT = {"TFRC": "TfR1", "INSR": "INSR", "IGF1R": "IGF1R", "SLC3A2": "CD98hc", "BSG": "Basigin", "SLC2A1": "GLUT1",
        "ALPL": "ALPL", "LRP1": "LRP1", "SLC39A10": "ZIP10"}
C_Z, C_S, C_O = PAL["magenta"], PAL["blue"], PAL["mid2"]

fig = new_figure(height_mm=118)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 64, 50, 46)
axA.set_xlim(0, 100)
axA.set_ylim(0, 92)
axA.axis("off")
# blood (top) / endothelial cell / brain (bottom)
axA.text(8, 88, "Blood", ha="left", va="center", fontsize=7)
axA.text(8, 30, "Brain", ha="left", va="center", fontsize=7)
axA.add_patch(FancyBboxPatch((4, 44), 60, 26, boxstyle="round,pad=0,rounding_size=6", facecolor=PAL["faint"],
                             edgecolor=INK, lw=0.6))
axA.add_patch(Ellipse((28, 57), 20, 10, facecolor=PAL["light"], edgecolor=PAL["ink2"], lw=0.5))
axA.text(28, 57, "Nucleus", ha="center", va="center", fontsize=6)
axA.text(5, 41, "Endothelial cell", ha="left", va="top", fontsize=6)


def zip10_glyph(ax, x, y, s=1.0, color=C_Z):
    """A membrane protein with a large extracellular (upward) domain."""
    ax.add_patch(Ellipse((x, y + 5.2 * s), 6.0 * s, 6.5 * s, facecolor=color, edgecolor="none"))
    ax.add_patch(Rectangle((x - 2.2 * s, y - 2.0 * s), 4.4 * s, 4.0 * s, facecolor=color, edgecolor="none"))


def tfr_glyph(ax, x, y, s=1.0, color=C_S):
    ax.plot([x, x], [y - 2 * s, y + 3.5 * s], color=color, lw=1.4 * s, solid_capstyle="round")
    ax.add_patch(Ellipse((x, y + 5.0 * s), 4.0 * s, 3.4 * s, facecolor=color, edgecolor="none"))


# luminal membrane carries ZIP10 (many) and TfR1 (few)
for x in (12, 22, 46, 56):
    zip10_glyph(axA, x, 70)
tfr_glyph(axA, 35, 70)
# antibody (Y) bound to one ZIP10
axA.plot([56, 56], [79.5, 84], color=INK, lw=0.9)
axA.plot([56, 53], [84, 87.5], color=INK, lw=0.9)
axA.plot([56, 59], [84, 87.5], color=INK, lw=0.9)
axA.add_patch(FancyArrowPatch((56, 66), (56, 33), arrowstyle="-|>", mutation_scale=7, color=PAL["ink2"], lw=0.7,
                              linestyle=(0, (2, 1.5))))
axA.text(12, 79, "ZIP10", ha="center", va="bottom", fontsize=6)
axA.text(35, 79, "TfR1", ha="center", va="bottom", fontsize=6)
axA.text(59, 36, "Transport\nuntested", ha="left", va="center", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-1.0, dy_mm=-3)

# ------------------------------------------------------------------ B: HPA brain vs peripheral endothelium
h = pd.read_csv(RES / "hpa_genes.tsv", sep="\t").set_index("symbol")
u = pd.read_csv(RES / "surface_universe.tsv", sep="\t")
surf = set(u.loc[u.surfy | u.uniprot | u.hpa, "symbol"]) - RANK_EXCLUDE   # the ranked set of 07_rank.py
h = h.loc[sorted(surf & set(h.index))].dropna(subset=["brain_ec_mean"])
axB = mm_axes(fig, 66, 69, 40, 38)
style_axes(axB)
lx, ly = np.log10(h["peri_ec_max"] + 1), np.log10(h["brain_ec_mean"] + 1)
axB.scatter(lx, ly, s=2, color=C_O, lw=0, rasterized=True, zorder=1)
axB.plot([0, 4.2], [0, 4.2], ls="--", color=PAL["ink2"], lw=0.5, zorder=0)
lab_pos = {"TFRC": (0.55, 2.5), "SLC2A1": (3.35, 2.95), "IGF1R": (3.4, 3.25), "INSR": (3.62, 2.22),
           "BSG": (1.45, 2.95), "SLC3A2": (3.05, 1.72), "ALPL": (1.7, 1.85), "LRP1": (1.85, 0.68)}
for g in SHUTTLES:
    axB.scatter(lx[g], ly[g], s=12, color=C_S, lw=0.4, edgecolor="white", zorder=3)
    axB.annotate(PROT[g], (lx[g], ly[g]), lab_pos[g], fontsize=6, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
g = "SLC39A10"
axB.scatter(lx[g], ly[g], s=22, color=C_Z, lw=0.4, edgecolor="white", zorder=4)
axB.annotate("ZIP10", (lx[g], ly[g]), (1.6, 3.62), fontsize=6, ha="left", va="center",
             arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ticks = [0, 1, 2, 3, 4]
tlab = ["1", "10", "100", "1,000", "10,000"]
axB.set_xticks(ticks, tlab)
axB.set_yticks(ticks, tlab)
axB.set_xlim(-0.1, 4.2)
axB.set_ylim(-0.1, 4.2)
axB.set_xlabel("Highest other endothelium (nCPM + 1)")
axB.set_ylabel("Brain endothelium (nCPM + 1)")
panel_letter(fig, axB, "B", dx_mm=-9)

# ------------------------------------------------------------------ C: Census adult nuclei, ZIP10 by tissue
pb = pd.read_csv(RES / "census_adult_nucleus_donors.tsv", sep="\t")   # one point per donor (and tissue)
tm = pd.read_csv(RES / "census_adult_nucleus_tissue_medians_selected.tsv", sep="\t").set_index("symbol")
order = tm.loc["SLC39A10"].sort_values(ascending=False).index[:6].tolist()
cats = ["brain"] + order
axC = mm_axes(fig, 122, 69, 47, 38)
style_axes(axC)
rng = np.random.default_rng(0)
for i, t in enumerate(cats):
    for j, (gname, col, off) in enumerate((("SLC39A10", C_Z, -0.19), ("TFRC", C_S, 0.19))):
        v = pb.loc[(pb["klass"] == "brain") if t == "brain" else (pb["tissue_general"] == t), gname].dropna()
        lv = np.log10(v + 0.1)
        x = i + off + rng.uniform(-0.09, 0.09, len(lv))
        axC.scatter(x, lv, s=1.5 if t == "brain" else 3, color=col, lw=0, alpha=0.55, rasterized=True, zorder=2)
        q1, md, q3 = np.percentile(lv, [25, 50, 75])
        axC.plot([i + off - 0.15, i + off + 0.15], [md, md], color=INK, lw=0.9, zorder=3)
        axC.plot([i + off, i + off], [q1, q3], color=INK, lw=0.5, zorder=3)
nice = {"brain": "Brain"}
axC.set_xticks(range(len(cats)), [nice.get(t, t.capitalize()) for t in cats], rotation=40, ha="right",
               rotation_mode="anchor")
axC.set_yticks([-1, 0, 1, 2], ["0.1", "1", "10", "100"])
axC.set_ylim(-1.1, 2.1)
axC.set_xlim(-0.6, len(cats) - 0.4)
axC.set_ylabel("Expression (CP10K + 0.1)")
axC.scatter([], [], s=8, color=C_Z, label="ZIP10")
axC.scatter([], [], s=8, color=C_S, label="TfR1")
axC.legend(loc="upper right", ncol=2, handletextpad=0.1, columnspacing=0.6, bbox_to_anchor=(1.02, 1.08))
panel_letter(fig, axC, "C", dx_mm=-9)

# ------------------------------------------------------------------ D: rank robustness grid
rob = pd.read_csv(RES / "rank_robustness.tsv", sep="\t")
rows = ["hpa", "census_nuc", "census_cell", "yang", "garcia_c1", "garcia_c2_control", "gse310554"]
rlab = ["HPA clusters", "Census nuclei", "Census cells", "Yang 2022", "Garcia 2022 cortex", "Garcia 2022 striatum",
        "GSE310554 cortex"]
cols = [("abundance", "union"), ("abundance", "surfy"), ("abundance", "uniprot"), ("abundance", "hpa"),
        ("abundance", "all_pc"), ("composite_max", "union"), ("composite_max", "all_pc")]
clab = ["Union", "SURFY", "UniProt", "HPA", "All genes", "Union", "All genes"]
axD = mm_axes(fig, 28, 12, 50, 36)
axD.set_xlim(-0.5, len(cols) - 0.5)
axD.set_ylim(len(rows) - 0.5, -0.5)
for s in axD.spines.values():
    s.set_visible(False)
axD.tick_params(length=0)
cmap_steps = SEQ_BLUE
for i, d in enumerate(rows):
    for j, (sc, ss) in enumerate(cols):
        r = rob[(rob.dataset == d) & (rob.score == sc) & (rob.surface_set == ss)]
        if len(r) == 0:
            axD.add_patch(Rectangle((j - 0.46, i - 0.42), 0.92, 0.84, facecolor="white", edgecolor=PAL["light"], lw=0.4))
            axD.text(j, i, "–", ha="center", va="center", fontsize=6)
            continue
        rk, tp = int(r.zip10_rank.iloc[0]), float(r.zip10_top_pct.iloc[0])
        k = 0 if tp > 1 else (1 if tp > 0.5 else (2 if tp > 0.2 else (3 if tp > 0.1 else 4)))
        fc = ["#ffffff", SEQ_BLUE[0], SEQ_BLUE[1], SEQ_BLUE[2], SEQ_BLUE[3]][k]
        axD.add_patch(Rectangle((j - 0.46, i - 0.42), 0.92, 0.84, facecolor=fc, edgecolor=PAL["light"], lw=0.4))
        axD.text(j, i, f"{rk}", ha="center", va="center", fontsize=6)
axD.set_yticks(range(len(rows)), rlab)
axD.set_xticks(range(len(cols)), clab, rotation=40, ha="right", rotation_mode="anchor")
axD.xaxis.tick_top()
plt.setp(axD.get_xticklabels(), rotation=40, ha="left", rotation_mode="anchor")
axD.plot([4.5, 4.5], [-0.5, len(rows) - 0.5], color=INK, lw=0.5)
axD.text(2.0, len(rows) - 0.1, "Abundance", ha="center", va="top", fontsize=6)
axD.text(5.5, len(rows) - 0.1, "With selectivity", ha="center", va="top", fontsize=6)
panel_letter(fig, axD, "D", dx_mm=-27, dy_mm=10)

# ------------------------------------------------------------------ E: ZIP10 / TfR1 per brain donor
groups = [("Census", "census_adult_nucleus_donors.tsv", None, None),
          ("Yang", "yang_donors_values.tsv", "disease", {"Control": 0, "AD": 1}),
          ("Garcia\ncortex", "garcia_c1_donors_values.tsv", None, None),
          ("Garcia\nstriatum", None, None, None),
          ("GSE310554", "gse310554_donors_values.tsv", "diagnosis", {"Control": 0, "Case": 1})]
C_CTRL, C_DIS = PAL["dusty"], PAL["mauve"]
axE = mm_axes(fig, 108, 12, 61, 38)
style_axes(axE)
rng = np.random.default_rng(1)
for i, (lab_, f, dcol, dmap) in enumerate(groups):
    if f is None:   # Garcia cohort 2: control and Huntington's tables
        a_ = pd.read_csv(RES / "garcia_c2_control_donors_values.tsv", sep="\t").assign(_d=0)
        b_ = pd.read_csv(RES / "garcia_c2_hd_donors_values.tsv", sep="\t").assign(_d=1)
        t = pd.concat([a_, b_], ignore_index=True)
    else:
        t = pd.read_csv(RES / f, sep="\t")
        if "klass" in t.columns:
            t = t[t["klass"] == "brain"]
        t = t.assign(_d=t[dcol].map(dmap) if dcol else 0)
    r = np.log2(t["SLC39A10"] / t["TFRC"]).replace([np.inf, -np.inf], np.nan).dropna()
    d = t.loc[r.index, "_d"].to_numpy()
    x = i + rng.uniform(-0.22, 0.22, len(r))
    axE.scatter(x, r, s=1.5 if len(r) > 100 else 4, c=np.where(d == 1, C_DIS, C_CTRL), lw=0,
                alpha=0.5 if len(r) > 100 else 0.85, rasterized=True, zorder=2)
    axE.plot([i - 0.3, i + 0.3], [np.median(r)] * 2, color=INK, lw=0.9, zorder=3)
axE.axhline(0, color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
axE.set_xticks(range(len(groups)), [g[0] for g in groups])
axE.set_xlim(-0.6, len(groups) - 0.4)
axE.set_yticks([-4, -2, 0, 2, 4], ["1/16", "1/4", "1", "4", "16"])
axE.set_ylim(-4.5, 5.2)
axE.set_ylabel("ZIP10 / TfR1 mRNA")
axE.scatter([], [], s=8, color=C_CTRL, label="Control")
axE.scatter([], [], s=8, color=C_DIS, label="Alzheimer's or Huntington's")
axE.legend(loc="upper right", ncol=2, handletextpad=0.1, columnspacing=0.6, borderaxespad=0.1)
panel_letter(fig, axE, "E", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
