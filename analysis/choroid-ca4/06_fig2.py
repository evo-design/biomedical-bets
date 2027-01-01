"""Figure 2: two choroid datasets typed without CA4 against adult brain endothelium, and every estimate side by side.
One point per donor (patient for the brain samples). Reads results/ only; writes figures/fig2.{pdf,png} and the site
copy."""
import shutil

import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator

from common import FIG, JORSTAD, MIN_CELLS, PC, RES, SILETTI, SITE
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

S = pd.read_csv(RES / "independent_donors.tsv", sep="\t", dtype={"donor": str})
S = S[S.n_cells >= MIN_CELLS].copy()
I = pd.read_csv(RES / "independent_ratios.tsv", sep="\t")
R = pd.read_csv(RES / "census_ratios.tsv", sep="\t")
C = pd.read_csv(RES / "census_by_collection.tsv", sep="\t")
W = pd.read_csv(RES / "cowan_replication.tsv", sep="\t")
C_CC, C_CAP, C_BR, C_CTL = PAL["magenta"], PAL["violet"], PAL["blue"], PAL["mid"]


def logaxis(a, ticks, axis):
    getattr(a, f"set_{axis}scale")("log")
    ax = a.xaxis if axis == "x" else a.yaxis
    ax.set_major_locator(FixedLocator(ticks))
    ax.set_major_formatter(FuncFormatter(lambda v, p: f"{v:g}"))
    ax.set_minor_locator(NullLocator())
    ax.set_minor_formatter(NullFormatter())


fig = new_figure(height_mm=118)
GROUPS = [("Voigt2019", "EC_capillary_type", C_CAP), ("Voigt2019", "EC_artery_or_vein", C_CTL),
          ("Voigt2022", "EC_capillary_type", C_CAP), ("Voigt2022", "EC_artery_or_vein", C_CTL),
          ("Walchli2024_adult_brain", "EC_all", C_BR), ("Walchli2024_adult_brain", "EC_capillary_type", C_BR)]
TICKLAB = ["cap", "art/vein", "cap", "art/vein", "all", "cap"]


def strip(ax, col, ylim, ticks, ylabel):
    style_axes(ax)
    rng = np.random.default_rng(2)
    for j, (dset, cls, color) in enumerate(GROUPS):
        v = S[(S.dataset == dset) & (S.call == "A") & (S.cls == cls)][col].dropna().to_numpy()
        ax.scatter(j + rng.uniform(-0.2, 0.2, len(v)), np.clip(v, ylim[0] * 1.05, None), s=6, color=color, lw=0, zorder=3)
        ax.plot([j - 0.3, j + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=0.9, zorder=4)
    logaxis(ax, ticks, "y")
    ax.set_ylim(*ylim)
    ax.set_xlim(-0.6, len(GROUPS) - 0.4)
    ax.set_xticks(range(len(GROUPS)))
    ax.set_xticklabels(TICKLAB, rotation=90)
    ax.set_ylabel(ylabel)
    for x0, x1, lab in ((0, 1, "2019"), (2, 3, "2022"), (4, 5, "brain")):
        ax.plot([x0 - 0.3, x1 + 0.3], [ylim[1] * 0.9] * 2, color=PAL["ink2"], lw=0.5)
        ax.text((x0 + x1) / 2, ylim[1] * 0.97, lab, ha="center", va="bottom")


aA = mm_axes(fig, 14, 80, 30, 30)
strip(aA, "CA4", (0.08, 60), [0.1, 0.3, 1, 3, 10, 30], f"{gene('CA4')} (CP10K)")
panel_letter(fig, aA, "A", dx_mm=-12)
aB = mm_axes(fig, 62, 80, 30, 30)
strip(aB, "CA4_CDH5", (0.03, 60), [0.1, 0.3, 1, 3, 10, 30], f"{gene('CA4')} / {gene('CDH5')}")
panel_letter(fig, aB, "B", dx_mm=-12)

# ---------------------------------------------------------------- C: authors' clusters, PLVAP against CA4 (2019)
aC = mm_axes(fig, 120, 80, 34, 30)
style_axes(aC)
au = S[(S.dataset == "Voigt2019") & S.cls.str.startswith("author_cluster_")]
for cl, g in au.groupby("cls"):
    is7 = cl == "author_cluster_7"
    aC.scatter(g.PLVAP.clip(lower=0.03), g.CA4.clip(lower=0.03), s=8 if is7 else 6, color=C_CC if is7 else C_CTL, lw=0,
               zorder=3 if is7 else 2)
logaxis(aC, [0.1, 1, 10], "x")
logaxis(aC, [0.03, 0.1, 0.3, 1, 3, 10, 30], "y")
aC.set_xlim(0.025, 40)   # values are floored at 0.03, so floored points (including zeros) sit at the axes
aC.set_ylim(0.025, 80)
aC.set_xlabel(f"{gene('PLVAP')} (CP10K)")
aC.set_ylabel(f"{gene('CA4')} (CP10K)")
aC.text(4.0, 24, "cluster 7", ha="right", va="center")
panel_letter(fig, aC, "C", dx_mm=-12)


# ---------------------------------------------------------------- D: every estimate against brain
def irow(eye, call, cls, bref="EC_all"):
    q = I[(I.eye == eye) & (I.call == call) & (I.eye_class == cls) & (I.brain_ref == bref)].iloc[0]
    return q.raw, q.raw_lo, q.raw_hi, q.cdh5, q.cdh5_lo, q.cdh5_hi


def crow(comp, s):
    a = R[(R.comparison == comp) & (R.suspension == s) & (R.gene == "CA4") & (R.scale == "raw")].iloc[0]
    b = R[(R.comparison == comp) & (R.suspension == s) & (R.gene == "CA4") & (R.scale == "CDH5")].iloc[0]
    return a.ratio, a.lo, a.hi, b.ratio, b.lo, b.hi


def coll(name):
    q = C[(C.suspension == "nucleus") & (C.collection == name)].iloc[0]
    return q.raw, q.raw_lo, q.raw_hi, q.cdh5, q.cdh5_lo, q.cdh5_hi


cw = W.set_index("comparison").loc["RPE-choroid EC / adult brain EC (cells)"]
# whole-cell brain donors in the Census reference (few: most brain data are nuclei)
n_brain_cell = int(R[(R.comparison == "choriocapillaris / pooled adult brain EC") & (R.suspension == "cell")
                     & (R.gene == "CA4") & (R.scale == "raw")].n_den.iloc[0])
rows = [
    ("Census nuclei vs pooled brain", crow("choriocapillaris / pooled adult brain EC", "nucleus"), C_CC),
    (f"Census cells vs brain, {n_brain_cell} donors", crow("choriocapillaris / pooled adult brain EC", "cell"), C_CC),
    ("Census nuclei vs Siletti 2023", coll(SILETTI), C_CC),
    ("Census nuclei vs Jorstad 2023", coll(JORSTAD), C_CC),
    ("2019 capillary-type, set A", irow("Voigt2019", "A", "EC_capillary_type"), C_CAP),
    ("2019 capillary-type, set B", irow("Voigt2019", "B", "EC_capillary_type"), C_CAP),
    ("2022 capillary-type, set A", irow("Voigt2022", "A", "EC_capillary_type"), C_CAP),
    ("2022 capillary-type, set B", irow("Voigt2022", "B", "EC_capillary_type"), C_CAP),
    ("2019 authors' cluster 7", irow("Voigt2019", "B", "author_cluster_7", "EC_all (call B)"), C_CC),
    ("2022 authors' choriocapillaris", irow("Voigt2022", "author", "author_label_choriocapillaris", "EC_all (call B)"), C_CC),
    ("2019 all choroidal EC", irow("Voigt2019", "A", "EC_all"), C_CTL),
    ("2022 all choroidal EC", irow("Voigt2022", "A", "EC_all"), C_CTL),
    ("Cowan 2020 RPE-choroid EC", (cw.raw, np.nan, np.nan, cw.cdh5, np.nan, np.nan), C_CTL),
]
aD = mm_axes(fig, 46, 10, 50, 50)
style_axes(aD)
XL, XH = 0.1, 60
for i, (lab, (r, lo, hi, c, clo, chi), col) in enumerate(rows):
    y0 = -i
    for v, l, h, off, filled in ((r, lo, hi, 0.17, True), (c, clo, chi, -0.17, False)):
        if np.isfinite(l):
            aD.plot([max(l, XL), min(h, XH) if np.isfinite(h) else XH], [y0 + off] * 2, color=col, lw=0.8)
        aD.plot(v, y0 + off, "o", color=col, ms=3.0, mfc=col if filled else "white", mew=0.8)
aD.axvline(1, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=0)
for yb in (-3.5, -7.5, -9.5):
    aD.axhline(yb, color=PAL["light"], lw=0.5, zorder=0)
logaxis(aD, [0.1, 0.3, 1, 3, 10, 30], "x")
aD.set_xlim(XL, XH)
aD.set_yticks(-np.arange(len(rows)))
aD.set_yticklabels([r[0] for r in rows])
aD.set_ylim(-len(rows) + 0.4, 0.6)
aD.set_xlabel(f"Eye / brain endothelium, {gene('CA4')}")
aD.plot([], [], "o", color=PAL["ink2"], ms=3.0, label="raw")
aD.plot([], [], "o", color=PAL["ink2"], ms=3.0, mfc="white", mew=0.8, label=f"/ {gene('CDH5')}")
aD.legend(loc="lower right", frameon=False, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, aD, "D", dx_mm=-44)

# ---------------------------------------------------------------- E: within-eye contrast in the independent data
aE = mm_axes(fig, 120, 10, 34, 50)
style_axes(aE)
rng = np.random.default_rng(3)
for j, dset in enumerate(["Voigt2019", "Voigt2022"]):
    b = S[(S.dataset == dset) & (S.call == "A")]
    cap = b[b.cls == "EC_capillary_type"].set_index("donor").CA4
    av = b[b.cls == "EC_artery_or_vein"].set_index("donor").CA4
    k = cap.index.intersection(av.index)
    v = ((cap[k] + PC) / (av[k] + PC)).to_numpy()
    aE.scatter(j + rng.uniform(-0.2, 0.2, len(v)), v, s=6, color=C_CAP, lw=0, zorder=3)
    aE.plot([j - 0.3, j + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=0.9, zorder=4)
per = W[W.comparison.str.startswith("per donor")]
aE.scatter(np.full(len(per), 2.0), per.raw, s=6, color=C_CTL, lw=0, zorder=3)
aE.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=0)
logaxis(aE, [0.1, 0.3, 1, 3, 10, 30], "y")
aE.set_ylim(0.07, 40)
aE.set_xlim(-0.6, 2.6)
aE.set_xticks([0, 1, 2])
aE.set_xticklabels(["2019", "2022", "Cowan"])
aE.set_ylabel(f"Within-eye {gene('CA4')} ratio")
panel_letter(fig, aE, "E", dx_mm=-12)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
