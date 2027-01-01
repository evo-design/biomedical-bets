"""Figure 2: plasma-CSF correlation barely separates mouse brain-permeable from barrier-retained proteins, and the
two top-correlated proteins are mostly a genotype-dependent SomaScan readout."""
import shutil

import numpy as np
import pandas as pd

from common import COHORTS, COHORT_LABEL, FIG, RES, SITE
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text

gc = pd.read_csv(RES / "genes_classes.tsv", sep="\t")
auc = pd.read_csv(RES / "class_auc.tsv", sep="\t").set_index("measure")
sh = pd.read_csv(RES / "vtn_col6a1_share.tsv", sep="\t")
shd = pd.read_csv(RES / "vtn_col6a1_share_decode.tsv", sep="\t")
ms = pd.read_csv(RES / "ms_vs_somascan.tsv", sep="\t")

fig = new_figure(height_mm=62)
H = 40; Y0 = 14

# ---------------------------------------------------------------- A: classes
ax = mm_axes(fig, 12, Y0, 34, H)
rng = np.random.default_rng(3)
order = [("permeable", "permeable", PAL["blue"]), ("retained", "retained", PAL["magenta"]),
         ("other", "not detected", PAL["mid"])]
for i, (k, lab, col) in enumerate(order):
    d = gc[gc.label == k]
    x = i + rng.uniform(-0.22, 0.22, len(d))
    x[d.gene.isin(["COL6A1", "VTN"]).values] = i
    ax.scatter(x, d.mean_r, s=3, color=col, lw=0, zorder=2)
    m = d.mean_r.median()
    ax.plot([i - 0.32, i + 0.32], [m, m], color=INK, lw=0.8, zorder=3)
d = gc[gc.gene.isin(["COL6A1", "VTN"])]
ax.annotate("COL6A1, VTN", (1.0, d.mean_r.mean()), xytext=(1.35, 0.97), fontsize=6, va="center",
            arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.4, shrinkA=0, shrinkB=2))
ax.set_xticks(range(3))
ax.set_xticklabels([f"{lab}\n({int((gc.label == k).sum())})" for k, lab, _ in order], fontsize=6)
ax.set_xlim(-0.6, 2.6); ax.set_ylim(-0.3, 1.02); ax.set_yticks([0, 0.5, 1])
ax.set_xlabel("class in mouse"); ax.set_ylabel("human plasma-CSF r")
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-9)

# ---------------------------------------------------------------- B: AUCs
ax = mm_axes(fig, 74, Y0, 22, H)
rows = [("mean_r", "plasma-CSF r", PAL["violet"]), ("mean_r_adj", "genetics-adjusted r", PAL["violet"]),
        ("mean_r_without_VTN_COL6A1", "r without VTN, COL6A1", PAL["violet"]),
        ("plasma", "mouse plasma level", PAL["sage"])]
for i, (k, lab, col) in enumerate(rows):
    y = len(rows) - 1 - i
    a = auc.loc[k]
    ax.plot([a.lo, a.hi], [y, y], color=col, lw=0.8)
    ax.scatter(a.auc, y, s=12, color=col, lw=0, zorder=3)
ax.axvline(0.5, ls="--", color=PAL["ink2"], lw=0.5)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([lab for _, lab, _ in rows][::-1], fontsize=6)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(0.35, 0.85); ax.set_xticks([0.4, 0.6, 0.8])
ax.set_xlabel("AUC, permeable vs retained")
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-27)

# ---------------------------------------------------------------- C: genetic share of VTN and COL6A1 correlation
ax = mm_axes(fig, 106, Y0, 26, H)
xs = []
for gi, g in enumerate(["VTN", "COL6A1"]):
    for ci, c in enumerate(COHORTS):
        x = gi * 3.8 + ci
        xs.append((x, c))
        a = sh[(sh.gene == g) & (sh.cohort == c)].iloc[0]
        b = shd[(shd.gene == g) & (shd.cohort == c)].iloc[0]
        ax.bar(x, a.share, width=0.75, color=PAL["magenta_light"], edgecolor=PAL["magenta"], lw=0.5)
        ax.scatter(x, b.share, s=10, facecolor="white", edgecolor=INK, lw=0.6, zorder=3)
    ax.text(gi * 3.8 + 1, 1.04, g, fontsize=6, ha="center", va="bottom")
ax.axhline(0.5, ls="--", color=PAL["ink2"], lw=0.5)
ax.set_xticks([x for x, _ in xs]); ax.set_xticklabels([{"Stanford": "S", "Knight": "K", "GNPC": "G"}[c] for _, c in xs],
                                                     fontsize=6)
ax.set_ylim(0, 1.12); ax.set_yticks([0, 0.5, 1])
ax.set_xlabel("cohort"); ax.set_ylabel("share from one shared variant")
style_axes(ax)
panel_letter(fig, ax, "C")

# ---------------------------------------------------------------- D: SomaScan vs mass spectrometry allele effects
ax = mm_axes(fig, 143, Y0, 27, H)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0); ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.plot([-0.8, 0.95], [-0.8, 0.95], ls=":", color=PAL["ink2"], lw=0.5)
ax.scatter(ms.BETA, ms.ms_beta, s=3, color=PAL["mid"], lw=0, zorder=2)
for g, col, (tx, ty) in [("VTN", PAL["magenta"], (-1.45, 0.55)), ("COL6A1", PAL["magenta"], (-1.0, 0.72)),
                          ("TCN2", PAL["blue"], (0.55, 0.8))]:
    d = ms[ms.gene == g].iloc[0]
    ax.scatter(d.BETA, d.ms_beta, s=10, color=col, lw=0, zorder=3)
    ax.annotate(g, (d.BETA, d.ms_beta), xytext=(tx, ty), fontsize=6, va="center",
                arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.4, shrinkA=0, shrinkB=2))
ax.set_xlim(-1.6, 1.4); ax.set_ylim(-0.8, 0.95)
ax.set_xticks([-1, 0, 1]); ax.set_yticks([-0.5, 0, 0.5])
ax.set_xlabel("SomaScan effect (SD)"); ax.set_ylabel("mass spectrometry effect (SD)")
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True); SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
