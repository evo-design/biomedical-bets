"""Step 4: Figure 1 (reads only results/ and numbers.json)."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.patches as mpatches  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import COMPARATORS, FIG, HERE, LABEL, RES, SITE  # noqa: E402
from figstyle import PAL, SEQ_BLUE, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
GC = "GWAS Catalog"
C_AD, C_PD, C_COMP, C_OTHER = PAL["magenta"], PAL["violet"], PAL["blue"], PAL["mid"]
COL = {"AD": C_AD, "PD": C_PD, **{c: C_COMP for c in COMPARATORS}}
SHORT = {"AD": "Alzheimer's", "PD": "Parkinson's", "ANTHRO": "Height, BMI", "CARDIOMET": "Cardiometabolic",
         "IMMUNE": "Immune", "PSY": "Psychiatric"}

C = pd.read_csv(RES / "class_rates.tsv", sep="\t")
gc = C[C.src == GC].set_index("cls")
R = pd.read_csv(RES / "ratios.tsv", sep="\t")
S = pd.read_csv(RES / "strata.tsv", sep="\t")
H = pd.read_csv(RES / "background_hist.tsv", sep="\t")
thr = N["thresholds"]

fig = new_figure(height_mm=108)

# ---------------------------------------------------------------- A. definition on the genome background
ax = mm_axes(fig, 12, 61, 36, 35)
style_axes(ax)
xe = np.round(np.arange(-6.0, 6.0001, 0.25), 2)
ye = np.round(np.arange(-4.0, 2.5001, 0.1), 2)
grid = np.zeros((len(xe) - 1, len(ye) - 1))
xi = np.searchsorted(xe, H.mam_lo.round(2).to_numpy())
yi = np.searchsorted(ye, H.pri_lo.round(2).to_numpy())
grid[xi, yi] = H.n.to_numpy()
cmap = mcolors.LinearSegmentedColormap.from_list("bg", ["#ffffff"] + SEQ_BLUE[:5])
ax.pcolormesh(xe, ye, np.ma.masked_equal(grid.T, 0), cmap=cmap, norm=mcolors.LogNorm(vmin=1, vmax=grid.max()),
              rasterized=True, zorder=1)
ax.add_patch(mpatches.Rectangle((-4, thr["pri_P95"]), thr["mam_P50"] + 4, 1.7 - thr["pri_P95"], fill=False,
                                ec=C_AD, lw=0.9, zorder=3, clip_on=False))
ax.axvline(thr["mam_P50"], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=2)
ax.axhline(thr["pri_P95"], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=2)
ax.set_xlim(-4, 6)
ax.set_ylim(-3, 1.7)
ax.set_xlabel("Mammal phyloP")
ax.set_ylabel("Primate phyloP")
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------------------------------------------------------- D. observed against regional expectation
ax = mm_axes(fig, 12, 10, 36, 35)
style_axes(ax)
for c, x in gc.iterrows():
    col = COL.get(c, C_OTHER)
    ax.scatter(100 * x.exp_bg, 100 * x.psc, s=12 if c in COL else 7, color=col, lw=0, zorder=3 if c in COL else 2)
lim = (0.70, 1.02)
xx = np.array(lim)
ax.plot(xx, xx, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xlim(*lim)
ax.set_yscale("log")
ax.set_ylim(0.1, 2.5)
ax.set_yticks([0.1, 0.3, 1, 2])
ax.set_yticklabels(["0.1", "0.3", "1", "2"])
ax.minorticks_off()
ax.set_xlabel("Expected from 1-Mb region (%)")
ax.set_ylabel("Observed (%)")
for c, dx, dy, ha in [("AD", 0.008, 0.0, "left"), ("PD", 0.008, 0.0, "left")]:
    ax.text(100 * gc.loc[c, "exp_bg"] + dx, 100 * gc.loc[c, "psc"] * (1 + dy), SHORT[c], ha=ha, va="center", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------------------------------------------------------- B. all 33 classes
ax = mm_axes(fig, 89, 10, 30, 86)
style_axes(ax)
o = gc.sort_values("psc", ascending=False)
y = np.arange(len(o))
for yy, (c, x) in zip(y, o.iterrows()):
    col = COL.get(c, C_OTHER)
    lo, hi = max(100 * x.psc_lo, 0.011), min(100 * x.psc_hi, 9.0)
    ax.plot([lo, hi], [yy, yy], color=col, lw=0.6, solid_capstyle="butt", zorder=2)
    ax.scatter(100 * x.psc, yy, s=10, color=col, lw=0, zorder=3)
ax.axvline(100 * thr["genome_psc_rate"], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xscale("log")
ax.set_xlim(0.03, 6)
ax.set_xticks([0.1, 0.3, 1, 3])
ax.set_xticklabels(["0.1", "0.3", "1", "3"])
ax.minorticks_off()
ax.set_ylim(len(o) - 0.4, -0.6)
ax.set_yticks(y)
ax.set_yticklabels([LABEL[c] for c in o.index], fontsize=6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlabel("PIP on primate-specific\nconstrained bases (%)")
panel_letter(fig, ax, "B", dx_mm=-29)

# ---------------------------------------------------------------- C. rate ratios
ax = mm_axes(fig, 143, 61, 26, 35)
style_axes(ax)
rows = [(a, b) for a in ["AD", "PD"] for b in COMPARATORS]
for i, (a, b) in enumerate(rows):
    x = R[(R.num == a) & (R.den == b)].iloc[0]
    yy = i + (0.6 if a == "PD" else 0)
    ax.plot([x.lo, x.hi], [yy, yy], color=COL[a], lw=0.7, solid_capstyle="butt")
    ax.scatter(x.ratio, yy, s=11, color=COL[a], lw=0, zorder=3)
ax.axvline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_xscale("log")
ax.set_xlim(0.1, 1.5)
ax.set_xticks([0.1, 0.25, 0.5, 1])
ax.set_xticklabels(["0.1", "0.25", "0.5", "1"])
ax.minorticks_off()
yt = [i + (0.6 if a == "PD" else 0) for i, (a, b) in enumerate(rows)]
ax.set_yticks(yt)
ax.set_yticklabels([f"{'AD' if a == 'AD' else 'PD'} / {SHORT[b].lower() if b != 'ANTHRO' else 'height, BMI'}"
                    for a, b in rows], fontsize=6)
ax.set_ylim(max(yt) + 0.6, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Rate ratio")
panel_letter(fig, ax, "C", dx_mm=-24)

# ---------------------------------------------------------------- E. the depletion across analyses
ax = mm_axes(fig, 143, 10, 26, 37)
style_axes(ax)
# The non-PICS stratum ("SuSiE" in strata.tsv) holds the GWAS Catalog SuSiE-inf sets (no plain SuSiE sets there).
an = [("All sets", None), ("SuSiE-inf sets", ("fine-mapping method", "SuSiE")), ("PICS sets", ("fine-mapping method", "PICS")),
      ("No HLA, APOE", ("HLA and APOE regions removed", "all")), ("Locus-equal", ("locus-equal weighting", "all")),
      ("\u2265100,000 people", ("studies of at least 100,000 people", "all")), ("FinnGen", "FG")]
fg = C[C.src == "FinnGen"].set_index("cls")
for i, (lab, key) in enumerate(an):
    if key is None:
        vals = gc.psc
    elif key == "FG":
        vals = fg.psc
    else:
        vals = S[(S.stratum == key[0]) & (S.level == key[1])].set_index("cls").psc
    comp = 100 * vals.reindex(COMPARATORS)
    ax.plot([comp.min(), comp.max()], [i, i], color=PAL["blue_light"], lw=3.2, solid_capstyle="butt", zorder=1)
    for c in ["AD", "PD"]:
        if c in vals.index and not np.isnan(vals[c]):
            ax.scatter(100 * vals[c], i, s=11, color=COL[c], lw=0, zorder=3)
ax.set_yticks(range(len(an)))
ax.set_yticklabels([a for a, _ in an], fontsize=6)
ax.set_ylim(len(an) - 0.4, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 0.9)
ax.set_xticks([0, 0.3, 0.6, 0.9])
ax.set_xticklabels(["0", "0.3", "0.6", "0.9"])
ax.set_xlabel("PIP on psc bases (%)")
panel_letter(fig, ax, "E", dx_mm=-24)

# legend (marks only)
lg = mm_axes(fig, 40, 102, 128, 5)
lg.axis("off")
items = [(C_AD, "Alzheimer's disease"), (C_PD, "Parkinson's disease"), (C_COMP, "Four comparator classes"),
         (C_OTHER, "Other classes")]
xpos = 0.0
for col, lab in items:
    lg.scatter([xpos + 0.01], [0.5], s=11, color=col, lw=0, transform=lg.transAxes, clip_on=False)
    lg.text(xpos + 0.025, 0.5, lab, transform=lg.transAxes, va="center", ha="left", fontsize=6)
    xpos += 0.25
lg.set_xlim(0, 1)
lg.set_ylim(0, 1)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
