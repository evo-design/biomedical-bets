"""Figure 1: B12-lowering alleles track prescribed B12 products but barely the broad supplement fields (UK Biobank),
the All of Us whole-class signal matches dilution, and the vitamin D fields do not split the same way."""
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
uk = pd.read_csv(R / "uk_rows.tsv", sep="\t")
aou = pd.read_csv(R / "aou_rows.tsv", sep="\t", dtype={"phenotype": str})
dil = pd.read_csv(R / "us_dilution.tsv", sep="\t").set_index("gene")
B12 = ["TCN1", "FUT2", "CUBN", "TCN2"]
VITD = ["CYP2R1", "GC"]
OFF = [0.27, 0.09, -0.09, -0.27]
MS = 3.0


def mark(ax, x, y, se, style):
    fmt, c, filled = style
    kw = dict(fmt=fmt, ms=MS, elinewidth=0.7, ecolor=c, zorder=3)
    if filled:
        ax.errorbar(x, y, xerr=1.96 * se, color=c, **kw)
    else:
        ax.errorbar(x, y, xerr=1.96 * se, mfc="white", mec=c, mew=0.8, **kw)


def handle(style, label):
    fmt, c, filled = style
    if filled:
        return Line2D([], [], marker=fmt, ls="none", ms=MS, color=c, label=label)
    return Line2D([], [], marker=fmt, ls="none", ms=MS, mfc="white", mec=c, mew=0.8, label=label)


def loci_axis(ax, genes, xlim, xticks, xlabel):
    y = np.arange(len(genes))[::-1].astype(float)
    ax.axvline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
    ax.set_yticks(y)
    ax.set_yticklabels([gene(g) for g in genes])
    ax.set_ylim(-0.55, len(genes) - 0.45)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xlabel(xlabel)
    for yi in y[:-1]:
        ax.axhline(yi + 0.5, color=PAL["light"], lw=0.5, zorder=0)
    return y


def legend(ax, handles, title, side=False):
    where = dict(loc="upper left", bbox_to_anchor=(1.02, 1.04)) if side else dict(loc="lower left",
                                                                                     bbox_to_anchor=(-0.03, 1.0))
    leg = ax.legend(handles=handles, fontsize=6, handletextpad=0.2, labelspacing=0.35, title=title, title_fontsize=7,
                    **where)
    leg._legend_box.align = "left"


def u(g, field):
    r = uk[(uk.gene == g) & (uk.field == field)]
    if len(r) != 1:
        raise ValueError(f"{g} {field}: {len(r)} rows")
    return r.iloc[0]


fig = new_figure(height_mm=100)
H = 36

# ---------------------------------------------------------------- A: schematic of the two routes
ax = mm_axes(fig, 2, 56, 60, 40)
ax.set_xlim(0, 60); ax.set_ylim(0, 40); ax.axis("off")


def box(x, y, w, h, text, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc, ec="none"))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6, linespacing=1.15)


def arrow(x0, y0, x1, y1, ls="-", color=INK):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=color,
                                 ls=ls, shrinkA=0, shrinkB=0))


box(0.5, 15.5, 17, 9, "B12-lowering\nallele", PAL["blue_light"])
box(22, 27, 16, 8, "Low serum\nB12 test", PAL["light"])
box(42.5, 27, 17, 8, "B12\nprescribed", PAL["blue_light"])
box(22, 3, 16, 7, "Own\nchoice", PAL["light"])
box(42.5, 3, 17, 8, "Vitamin B\nsupplement", PAL["faint"])
arrow(14, 25.2, 21.6, 30)
arrow(38.6, 31, 42.1, 31)
arrow(38.6, 6.5, 42.1, 6.5)
arrow(18.2, 18.5, 42.1, 11.6, ls=(0, (2, 1.5)), color=PAL["ink2"])
ax.text(31, 17.6, "little effect", ha="center", va="center", fontsize=6, color=INK, rotation=-16)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)

# ---------------------------------------------------------------- B: UK Biobank B12 fields
UKF = [("prescriptions-hydroxocobalamin-both_sexes", "Hydroxocobalamin prescription", ("o", PAL["blue_dark"], True)),
       ("categorical-20003-both_sexes-1140870570", "B12 preparation, self-reported", ("s", PAL["blue"], True)),
       ("categorical-20084-both_sexes-477", "B12 supplement, diet recall", ("D", PAL["ink2"], False)),
       ("categorical-6155-both_sexes-2", "Vitamin B supplement, touchscreen", ("o", PAL["ink2"], False))]
axb = mm_axes(fig, 80, 60, 44, H)
style_axes(axb)
y = loci_axis(axb, B12, (-0.2, 0.65), [0, 0.2, 0.4, 0.6], "Log odds per B12-lowering allele")
for yi, g in zip(y, B12):
    for o, (f, _, st) in zip(OFF, UKF):
        r = u(g, f)
        mark(axb, r.beta, yi + o, r.se, st)
legend(axb, [handle(st, lab) for _, lab, st in UKF], "UK Biobank", side=True)
panel_letter(fig, axb, "B", dx_mm=-15, dy_mm=-1)

# ---------------------------------------------------------------- C: All of Us drug classes and dilution
USF = [("B03BA01", "Cyanocobalamin (B03BA01)", ("o", PAL["blue_dark"], True)),
       ("B03BA02", "Cyanocobalamin complex (B03BA02)", ("s", PAL["blue"], True)),
       ("B03BA", "Whole B12 class (B03BA)", ("o", PAL["ink2"], False))]
axc = mm_axes(fig, 15, 12, 40, H)
style_axes(axc)
y = loci_axis(axc, B12, (-0.05, 0.3), [0, 0.1, 0.2, 0.3], "Log odds per B12-lowering allele")
ob = [0.22, 0.0, -0.22]
for yi, g in zip(y, B12):
    for o, (p, _, st) in zip(ob, USF):
        r = aou[(aou.gene == g) & (aou.phenotype == p)].iloc[0]
        mark(axc, r.beta, yi + o, r.se, st)
    axc.plot([dil.loc[g, "expected"]] * 2, [yi - 0.22 - 0.13, yi - 0.22 + 0.13], color=PAL["magenta"], lw=1.2,
             zorder=4, solid_capstyle="butt")
hc = [handle(st, lab) for _, lab, st in USF]
hc.append(Line2D([], [], marker="|", ls="none", ms=5, mew=1.2, color=PAL["magenta"],
                 label="Whole class expected\nfrom dilution"))
legend(axc, hc, "All of Us", side=True)
panel_letter(fig, axc, "C", dx_mm=-13, dy_mm=-1)

# ---------------------------------------------------------------- D: UK Biobank vitamin D fields
DF = [("prescriptions-colecalciferol-both_sexes", "Colecalciferol prescription", ("o", PAL["sage"], True)),
      ("prescriptions-vitamin_D_derivative-both_sexes", "Vitamin D derivative prescription", ("^", PAL["sage"], True)),
      ("categorical-20003-both_sexes-1140870954", "Vitamin D product, self-reported", ("s", PAL["ink2"], False)),
      ("categorical-6155-both_sexes-4", "Vitamin D supplement, touchscreen", ("o", PAL["ink2"], False))]
axd = mm_axes(fig, 120, 12, 50, 20)
style_axes(axd)
y = loci_axis(axd, VITD, (-0.4, 0.85), [-0.4, 0, 0.4, 0.8], "Log odds per allele lowering vitamin D")
for yi, g in zip(y, VITD):
    for o, (f, _, st) in zip(OFF, DF):
        r = u(g, f)
        mark(axd, r.beta, yi + o, r.se, st)
legend(axd, [handle(st, lab) for _, lab, st in DF], "UK Biobank, vitamin D")
panel_letter(fig, axd, "D", dx_mm=-16, dy_mm=15)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "b12-prescription-fields"
site.mkdir(parents=True, exist_ok=True)
shutil.copy2(out / "fig1.png", site / "fig1.png")
print("wrote fig1")
