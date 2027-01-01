"""Figure 1: RAS status against creatine-pathway expression, SLC6A8 dependence, and response to ompenaclid.
Reads results/ only; writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
T = pd.read_csv(RES / "tcga_tests.tsv", sep="\t")
C = pd.read_csv(RES / "cptac_tests.tsv", sep="\t")
Dm = json.load(open(RES / "depmap_tests.json"))
Tr = json.load(open(RES / "trial.json"))
tab = pd.read_csv(RES / "tcga_table.tsv", sep="\t", index_col=0)
bow = pd.read_csv(RES / "depmap_bowel.tsv", sep="\t", index_col=0)
pcr = pd.read_csv(RES / "phosphocreatine.tsv", sep="\t", index_col=0)

C_RAS, C_OTH, C_BRAF = PAL["violet"], PAL["mid"], PAL["peach"]
rng = np.random.default_rng(7)
fig = new_figure(height_mm=112)
top, bot, h = 66, 10, 36

# (A) forest of RAS associations
ax = mm_axes(fig, 45, top, 30, h + 2)
style_axes(ax)


def trow(subset, g):
    r = T[(T.subset == subset) & (T.gene == g) & (T.adjustment == "adjusted")].iloc[0]
    return r.r, r.lo, r.hi


def crow(assay, g, subset):
    r = C[(C.assay == assay) & (C.gene == g) & (C.subset == subset)].iloc[0]
    return r.partial_r, r.lo, r.hi


def drow(g):
    b = Dm["bowel_all"][g]
    return b["rho"], b["lo"], b["hi"]


IND = "     "
rows = [(f"TCGA, {gene('CKB')} RNA", trow("all", "CKB"), C_RAS), (IND + f"without {gene('BRAF')} V600", trow("no_BRAF_V600", "CKB"), C_RAS),
        (f"TCGA, {gene('SLC6A8')} RNA", trow("all", "SLC6A8"), C_RAS), (IND + f"without {gene('BRAF')} V600", trow("no_BRAF_V600", "SLC6A8"), C_RAS),
        (f"CPTAC, {gene('CKB')} RNA", crow("RNA", "CKB", "all"), PAL["blue"]), (IND + f"without {gene('BRAF')} V600", crow("RNA", "CKB", "no_BRAF_V600"), PAL["blue"]),
        (f"CPTAC, {gene('SLC6A8')} RNA", crow("RNA", "SLC6A8", "all"), PAL["blue"]),
        ("CPTAC, CKB protein", crow("protein", "CKB", "all"), PAL["blue"]), (IND + f"without {gene('BRAF')} V600", crow("protein", "CKB", "no_BRAF_V600"), PAL["blue"]),
        (f"DepMap, {gene('SLC6A8')} effect", drow("ge_SLC6A8"), PAL["sage"]), (f"DepMap, {gene('KRAS')} effect", drow("ge_KRAS"), PAL["ink2"])]
y = np.arange(len(rows))[::-1]
for yy, (lab, (r, lo, hi), col) in zip(y, rows):
    ax.plot([lo, hi], [yy, yy], color=col, lw=0.9)
    ax.scatter([r], [yy], s=12, color=col, zorder=3, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], ha="left")
ax.tick_params(axis="y", pad=70)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-1, 0.6)
ax.set_xticks([-1, -0.5, 0, 0.5])
ax.set_xticklabels(["−1", "−0.5", "0", "0.5"])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Correlation with RAS mutation")
panel_letter(fig, ax, "A", dx_mm=-28)


def strip(ax, groups, col_of, ycol, data, ylabel):
    style_axes(ax)
    for i, g in enumerate(groups):
        v = data.loc[data.group == g, ycol].dropna().to_numpy()
        ax.scatter(i + rng.uniform(-0.22, 0.22, len(v)), v, s=2.2, color=col_of[g], lw=0, alpha=0.8, zorder=2)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([i - 0.3, i + 0.3], [med, med], color=PAL["ink"], lw=0.9, zorder=3)
        ax.plot([i, i], [q1, q3], color=PAL["ink"], lw=0.6, zorder=3)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([{"RAS": "RAS", "BRAF V600": gene("BRAF") + "\nV600", "Neither": "Neither"}[g] for g in groups])
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylabel(ylabel)


cols = {"RAS": C_RAS, "BRAF V600": C_BRAF, "Neither": C_OTH}
ax = mm_axes(fig, 99, top, 26, h)
strip(ax, ["RAS", "Neither", "BRAF V600"], cols, "CKB", tab, f"{gene('CKB')} RNA, TCGA (log2)")
panel_letter(fig, ax, "B", dx_mm=-11)
ax = mm_axes(fig, 143, top, 26, h)
strip(ax, ["RAS", "Neither", "BRAF V600"], cols, "SLC6A8", tab, f"{gene('SLC6A8')} RNA, TCGA (log2)")
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) DepMap Bowel models: KRAS and SLC6A8 gene effect by RAS status
ax = mm_axes(fig, 14, bot, 40, h)
style_axes(ax)
for j, g in enumerate(["ge_KRAS", "ge_SLC6A8"]):
    for k, (ras, col) in enumerate(((1, C_RAS), (0, C_OTH))):
        v = bow.loc[bow.RAS == ras, g].to_numpy()
        x0 = j * 2.4 + k
        ax.scatter(x0 + rng.uniform(-0.25, 0.25, len(v)), v, s=4, color=col, lw=0, zorder=2)
        ax.plot([x0 - 0.32, x0 + 0.32], [np.median(v)] * 2, color=PAL["ink"], lw=0.9, zorder=3)
ax.axhline(-0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks([0, 1, 2.4, 3.4])
ax.set_xticklabels(["RAS", "Other", "RAS", "Other"])
ax.text(0.5, 0.75, gene("KRAS"), ha="center", fontsize=6)
ax.text(2.9, 0.75, gene("SLC6A8"), ha="center", fontsize=6)
ax.set_ylim(-3.0, 0.95)
ax.set_xlim(-0.6, 4.0)
ax.set_ylabel("Gene effect, colorectal lines")
panel_letter(fig, ax, "D", dx_mm=-11)

# (E) phosphocreatine against SLC6A8 RNA, all lines
ax = mm_axes(fig, 72, bot, 38, h)
style_axes(ax)
for ras, col, z in ((0, C_OTH, 2), (1, C_RAS, 3)):
    s = pcr[pcr.RAS == ras]
    ax.scatter(s.rna_SLC6A8, s.phosphocreatine, s=2.0, color=col, lw=0, alpha=0.75, zorder=z)
ax.set_xlabel(f"{gene('SLC6A8')} RNA (log2 TPM + 1)")
ax.set_ylabel("Phosphocreatine (log10 level)")
panel_letter(fig, ax, "E", dx_mm=-11)

# (F) randomized response, RAS-mutant patients only
ax = mm_axes(fig, 135, bot, 34, h)
style_axes(ax)
for i, (arm, col) in enumerate((("ompenaclid", C_RAS), ("placebo", C_OTH))):
    x, n = Tr[arm]
    lo, hi = Tr[f"wilson_{arm}"]
    ax.bar(i, 100 * x / n, 0.6, color=col, lw=0)
    ax.plot([i, i], [100 * lo, 100 * hi], color=PAL["ink"], lw=0.6)
    ax.text(i + 0.06, 100 * hi + 1.5, f"{x}/{n}", ha="center", fontsize=5.5)
ax.axhline(35, color=C_RAS, lw=0.6, ls=(0, (2, 2)))
ax.axhline(10, color=PAL["ink2"], lw=0.6, ls=(0, (2, 2)))
ax.set_xticks([0, 1])
ax.set_xticklabels(["Ompenaclid", "Placebo"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 50)
ax.set_ylabel("Objective response (%)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
out = A / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "ras-creatine-selection"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
