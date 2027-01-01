#!/usr/bin/env python3
"""Figure 2: what ITGA3 adds to the four-gene score and to broad YAP/TAZ signatures.

Reads results/ (step 02) only. Writes figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/itga3-tead-marker/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "itga3-tead-marker"
DRUG = PAL["blue"]
CRISPR = PAL["magenta"]
GUIDE = dict(color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0)

ip = pd.read_csv(RES / "iag933_partial.tsv", sep="\t")
cp = pd.read_csv(RES / "crispr_partial.tsv", sep="\t")
st = pd.read_csv(RES / "iag933_strata.tsv", sep="\t")
pr = pd.read_csv(RES / "iag933_prediction.tsv", sep="\t").set_index("set")
tp = pd.read_csv(RES / "tcga_purity.tsv", sep="\t")

fig = new_figure(height_mm=65)


def irow(adj):
    return ip[(ip.outcome == "GI50") & (ip.adjustment == adj)].iloc[0]


def crow(adj):
    return cp[(cp.set == "holdout") & (cp.outcome == "TEAD1") & (cp.adjustment == adj)].iloc[0]


# ---------------------------------------------------------------- (A) ITGA3 after adjustment for each score
ax = mm_axes(fig, 15, 11, 25, 43)
style_axes(ax)
labels = ["Lineage", "+ 4 genes", "+ 57 genes", "+ 78 genes", "+ all three"]
iadj = ["lineage", "lineage+four_pub", "lineage+cord", "lineage+kanai", "lineage+kanai+cord+four_pub"]
cadj = ["lineage", "lineage+four_rna", "lineage+cord", "lineage+kanai", "lineage+kanai+cord+four_rna"]
yy = np.arange(len(labels))[::-1].astype(float)
for off, rows, col in ((0.14, [irow(a) for a in iadj], DRUG), (-0.14, [crow(a) for a in cadj], CRISPR)):
    r = pd.DataFrame(rows)
    ax.hlines(yy + off, r.lo, r.hi, color=col, lw=0.8, zorder=2)
    ax.scatter(r.rho, yy + off, s=8, color=col, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(yy)
ax.set_yticklabels(labels, fontsize=5.5)
ax.tick_params(axis="y", length=1.5, pad=1)
ax.set_ylim(-0.6, len(labels) - 0.4)
ax.set_xlim(-0.62, 0.1)
ax.set_xticks([-0.6, -0.4, -0.2, 0])
ax.set_xticklabels(["\u22120.6", "\u22120.4", "\u22120.2", "0"])
ax.set_xlabel(f"Partial \u03c1 of {gene('ITGA3')}")
h = [Line2D([], [], marker="o", ls="", ms=2.8, color=DRUG, mew=0, label="IAG933 GI50"),
     Line2D([], [], marker="o", ls="", ms=2.8, color=CRISPR, mew=0, label=f"{gene('TEAD1')} knockout")]
ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.03, 0.98), handletextpad=0.1, ncol=1)
panel_letter(fig, ax, "A", dx_mm=-14, dy_mm=6)

# ---------------------------------------------------------------- (B) each marker alone, lineage adjusted
ax = mm_axes(fig, 52, 11, 22, 43)
style_axes(ax)
scores = [("ITGA3", "ITGA3", "ITGA3"), ("4 genes", "four_pub", "four_rna"), ("57 genes", "cordenonsi", "cordenonsi"),
          ("78 genes", "kanai_up", "kanai_up")]
yy = np.arange(len(scores))[::-1].astype(float)
ir = pd.DataFrame([irow(f"score alone ({s})+lineage") for _, s, _ in scores])
cr = pd.DataFrame([crow(f"score alone ({s})+lineage") for _, _, s in scores])
for off, r, col in ((0.14, ir, DRUG), (-0.14, cr, CRISPR)):
    ax.hlines(yy + off, r.lo, r.hi, color=col, lw=0.8, zorder=2)
    ax.scatter(r.rho, yy + off, s=8, color=col, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(yy)
ax.set_yticklabels([gene("ITGA3")] + [s[0] for s in scores[1:]], fontsize=5.5)
ax.tick_params(axis="y", length=1.5, pad=1)
ax.set_ylim(-0.6, len(scores) - 0.4)
ax.set_xlim(-0.72, 0.05)
ax.set_xticks([-0.6, -0.3, 0])
ax.set_xticklabels(["\u22120.6", "\u22120.3", "0"])
ax.set_xlabel("Partial \u03c1 of marker")
panel_letter(fig, ax, "B", dx_mm=-13, dy_mm=6)

# ---------------------------------------------------------------- (C) ITGA3 within halves of the four-gene score
ax = mm_axes(fig, 86, 11, 25, 43)
style_axes(ax)
for fh, col, lab in ((1, PAL["violet"], "High 4-gene score"), (0, PAL["mid"], "Low 4-gene score")):
    t = st[st.four_high == fh].sort_values("itga3_quartile")
    f = 100 * t.n_ceiling / t.n
    ax.plot(t.itga3_quartile, f, color=col, lw=0.8, zorder=2)
    ax.scatter(t.itga3_quartile, f, s=8, color=col, lw=0, zorder=3)
    for x_, f_, k_, n_ in zip(t.itga3_quartile, f, t.n_ceiling, t.n):
        if fh == 1 and x_ == 1:
            ax.text(x_ - 0.06, f_ - 3, f"{k_}/{n_}", ha="right", va="top", fontsize=5)
        else:
            ax.text(x_, f_ + (4 if fh == 0 else -4), f"{k_}/{n_}", ha="center", va="bottom" if fh == 0 else "top",
                    fontsize=5)
ax.set_xticks([1, 2, 3, 4])
ax.set_xticklabels(["1\nlow", "2", "3", "4\nhigh"])
ax.set_xlim(0.35, 4.4)
ax.set_ylim(-8, 108)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_xlabel(f"{gene('ITGA3')} quartile")
ax.set_ylabel("Lines not inhibited (%)")
h = [Line2D([], [], color=PAL["violet"], lw=0.8, label="High 4-gene score"),
     Line2D([], [], color=PAL["mid"], lw=0.8, label="Low 4-gene score")]
ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.03, 0.98), handletextpad=0.3)
panel_letter(fig, ax, "C", dx_mm=-10, dy_mm=6)

# ---------------------------------------------------------------- (D) leave-one-lineage-out prediction of resistance
ax = mm_axes(fig, 123, 11, 18, 43)
style_axes(ax)
bases = [("4 genes", "four"), ("57 genes", "cord"), ("78 genes", "kanai"), ("All three", "four+kanai+cord")]
xs = np.arange(len(bases))
for x_, (lab, b) in zip(xs, bases):
    a0, a1 = pr.loc[b, "auc"], pr.loc[f"{b}+ITGA3", "auc"]
    ax.plot([x_ - 0.15, x_ + 0.15], [a0, a1], color=PAL["ink2"], lw=0.6, zorder=2)
    ax.scatter([x_ - 0.15], [a0], s=9, color=PAL["mid"], lw=0, zorder=3)
    ax.scatter([x_ + 0.15], [a1], s=9, color=DRUG, lw=0, zorder=3)
ax.axhline(pr.loc["ITGA3", "auc"], **GUIDE)
ax.set_xticks(xs)
ax.set_xticklabels([b[0] for b in bases], rotation=40, ha="right", rotation_mode="anchor", fontsize=5.5)
ax.set_xlim(-0.5, len(bases) - 0.5)
ax.set_ylim(0.78, 0.9)
ax.set_ylabel("AUC, not inhibited")
h = [Line2D([], [], marker="o", ls="", ms=2.8, color=PAL["mid"], mew=0, label="Score"),
     Line2D([], [], marker="o", ls="", ms=2.8, color=DRUG, mew=0, label=f"+ {gene('ITGA3')}")]
ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.05, 0.98), handletextpad=0.1, ncol=1)
panel_letter(fig, ax, "D", dx_mm=-12, dy_mm=6)

# ---------------------------------------------------------------- (E) TCGA: correlation with tumour purity
ax = mm_axes(fig, 151, 11, 18, 43)
style_axes(ax)
hl = tp.cancer_type.isin(["BRCA", "MESO"])
ax.scatter(tp.rho_four[~hl], tp.rho_itga3[~hl], s=6, color=PAL["mid"], lw=0, zorder=2)
ax.scatter(tp.rho_four[hl], tp.rho_itga3[hl], s=9, color=CRISPR, lw=0, zorder=3)
for _, r in tp[hl].iterrows():
    ax.text(r.rho_four + 0.04, r.rho_itga3, {"BRCA": "Breast", "MESO": "Meso"}[r.cancer_type], fontsize=5,
            ha="left", va="center")
lim = (-0.75, 0.55)
ax.plot(lim, lim, **GUIDE)
ax.axhline(0, color=PAL["ink2"], lw=0.4, zorder=1)
ax.set_xlim(*lim)
ax.set_ylim(*lim)
ax.set_xticks([-0.5, 0, 0.5])
ax.set_xticklabels(["\u22120.5", "0", "0.5"])
ax.set_yticks([-0.5, 0, 0.5])
ax.set_yticklabels(["\u22120.5", "0", "0.5"])
ax.set_xlabel("4-gene score, \u03c1")
ax.set_ylabel(f"{gene('ITGA3')}, \u03c1")
panel_letter(fig, ax, "E", dx_mm=-12, dy_mm=6)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig2.png")
print("wrote", out)
