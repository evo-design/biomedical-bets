"""Figure 1: alleles that lower total vitamin D raise vitamin D prescriptions; CYP2R1 replicates in UK Biobank
colecalciferol prescriptions but not in other UK vitamin D fields, and GC prescriptions fall short of what its effect
on total vitamin D predicts."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, gene, mm_axes, new_figure, panel_letter, save, style_axes, audit_text  # noqa: E402

R = HERE / "results"
aou = pd.read_csv(R / "aou_rows.tsv", sep="\t", dtype={"phenotype": str}).set_index(["gene", "phenotype"])
uk = pd.read_csv(R / "uk_rows.tsv", sep="\t").set_index(["gene", "field"])
prop = pd.read_csv(R / "proportionality.tsv", sep="\t")
COL = {"CYP2R1": PAL["violet"], "GC": PAL["sage"]}
LAB = {"CYP2R1": gene("CYP2R1") + " rs117913124-A", "GC": gene("GC") + " rs4588-T"}
MS = 3.0


def mark(ax, x, y, se, color, fmt="o"):
    ax.errorbar(x, y, xerr=1.96 * se, fmt=fmt, ms=MS, color=color, elinewidth=0.7, zorder=3)


def rows_axis(ax, labels, xlim, xticks, xlabel):
    y = np.arange(len(labels))[::-1].astype(float)
    ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.6, len(labels) - 0.4)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xlabel(xlabel)
    return y


fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 2, 56, 66, 42)
ax.set_xlim(0, 66); ax.set_ylim(0, 42); ax.axis("off")


def box(x, y, w, h, text, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc, ec="none"))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6, linespacing=1.15)


def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=INK,
                                 shrinkA=0, shrinkB=0))


box(0.5, 30, 15, 9, gene("CYP2R1") + "\nallele", PAL["violet_light"])
box(0.5, 3, 15, 9, gene("GC") + "\nallele", PAL["sage_light"])
box(19.5, 30, 19, 9, "Less 25(OH)D\nmade in liver", PAL["light"])
box(19.5, 3, 19, 9, "Less binding\nprotein", PAL["light"])
box(19.5, 16.5, 19, 9, "Lower total\nvitamin D test", PAL["light"])
box(43, 16.5, 22, 9, "Vitamin D\nprescribed", PAL["blue_light"])
arrow(16.3, 34.5, 19.0, 34.5)
arrow(16.3, 7.5, 19.0, 7.5)
arrow(29, 29.6, 29, 26.1)
arrow(29, 12.4, 29, 15.9)
arrow(39.3, 21, 42.5, 21)
ax.text(41, 7.5, "Free vitamin D\nmay be unchanged", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-2)

# ---------------------------------------------------------------- B: All of Us
PH = [("EM_232.4", "Vitamin D deficiency"), ("A11CC01", "Ergocalciferol"), ("A11CC05", "Colecalciferol"),
      ("MS_726.1", "Osteoporosis"), ("MS_745.11", "Femur fracture")]
axb = mm_axes(fig, 102, 62, 34, 34)
style_axes(axb)
y = rows_axis(axb, [lab for _, lab in PH], (-0.25, 0.5), [-0.2, 0, 0.2, 0.4], "Log odds per allele, All of Us")
for yi, (p, _) in zip(y, PH):
    for o, g in ((0.14, "CYP2R1"), (-0.14, "GC")):
        r = aou.loc[(g, p)]
        mark(axb, r.beta, yi + o, r.se, COL[g])
axb.axhline(y[2] - 0.5, color=PAL["light"], lw=0.5, zorder=0)
axb.legend(handles=[Line2D([], [], marker="o", ls="none", ms=MS, color=COL[g], label=LAB[g]) for g in COL],
           loc="upper left", bbox_to_anchor=(1.02, 1.03), fontsize=6, handletextpad=0.2, labelspacing=0.35)
panel_letter(fig, axb, "B", dx_mm=-32, dy_mm=-1)

# ---------------------------------------------------------------- C: UK Biobank fields
UF = [("icd10-E55-both_sexes", "Vitamin D deficiency (E55)"),
      ("prescriptions-colecalciferol-both_sexes", "Colecalciferol prescription"),
      ("prescriptions-vitamin_D_derivative-both_sexes", "Vitamin D derivative prescription"),
      ("categorical-20003-both_sexes-1140870954", "Vitamin D product, self-reported"),
      ("categorical-6155-both_sexes-4", "Vitamin D supplement, touchscreen")]
axc = mm_axes(fig, 44, 10, 36, 36)
style_axes(axc)
y = rows_axis(axc, [lab for _, lab in UF], (-0.4, 0.85), [-0.4, 0, 0.4, 0.8], "Log odds per allele, UK Biobank")
for yi, (fld, _) in zip(y, UF):
    for o, g in ((0.14, "CYP2R1"), (-0.14, "GC")):
        r = uk.loc[(g, fld)]
        mark(axc, r.beta, yi + o, r.se, COL[g])
axc.axhline(y[0] - 0.5, color=PAL["light"], lw=0.5, zorder=0)
panel_letter(fig, axc, "C", dx_mm=-42, dy_mm=-1)

# ---------------------------------------------------------------- D: GC observed vs proportional expectation
NAMES = {("US", "A11CC01"): "All of Us, ergocalciferol", ("US", "A11CC05"): "All of Us, colecalciferol",
         ("US", "EM_232.4"): "All of Us, deficiency code", ("UK", "colecalciferol"): "UK Biobank, colecalciferol",
         ("UK", "E55"): "UK Biobank, deficiency code"}
axd = mm_axes(fig, 132, 10, 38, 36)
style_axes(axd)
y = rows_axis(axd, [NAMES[(r.cohort, r.outcome)] for r in prop.itertuples()], (-0.05, 0.40),
              [0, 0.1, 0.2, 0.3, 0.4], "Log odds per " + gene("GC") + " T allele")
hi = max(prop.gc_expected + 1.96 * prop.expected_se)
if hi > 0.40:
    raise RuntimeError(f"Fig. 1D interval reaches {hi:.3f}, beyond the axis limit")
for yi, r in zip(y, prop.itertuples()):
    mark(axd, r.gc_observed, yi, r.gc_se, COL["GC"])
    axd.plot([r.gc_expected] * 2, [yi - 0.28, yi + 0.28], color=PAL["magenta"], lw=1.2, solid_capstyle="butt",
             zorder=4)
    axd.plot([r.gc_expected - 1.96 * r.expected_se, r.gc_expected + 1.96 * r.expected_se], [yi + 0.2] * 2,
             color=PAL["magenta"], lw=0.6, solid_capstyle="butt", zorder=3)   # 95% interval of the expectation
axd.legend(handles=[Line2D([], [], marker="o", ls="none", ms=MS, color=COL["GC"], label="Observed"),
                    Line2D([], [], marker="|", ls="none", ms=5, mew=1.2, color=PAL["magenta"],
                           label="Expected from " + gene("CYP2R1"))],
           loc="lower right", bbox_to_anchor=(1.02, 1.0), fontsize=6, handletextpad=0.3, ncol=2, columnspacing=0.8)
panel_letter(fig, axd, "D", dx_mm=-40, dy_mm=-1)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "vitamin-d-prescriptions"
site.mkdir(parents=True, exist_ok=True)
shutil.copy2(out / "fig1.png", site / "fig1.png")
print("wrote fig1")
