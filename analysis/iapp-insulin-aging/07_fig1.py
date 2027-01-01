"""Figure 1: in GTEx pancreas, IAPP RNA falls with age relative to INS while other beta-cell transcripts keep pace.

Reads results/gtex_donors.tsv and results/gtex_models.tsv. Writes figures/fig1.{pdf,png} and copies fig1.png to
site/assets/figures/iapp-insulin-aging/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as T

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
SITE = A.parents[1] / "site" / "assets" / "figures" / "iapp-insulin-aging"
dn = pd.read_csv(RES / "gtex_donors.tsv", sep="\t")
mods = pd.read_csv(RES / "gtex_models.tsv", sep="\t")
base = mods[mods.model == "base"].set_index("feature")
bins = sorted(dn.age_bin.unique())
rng = np.random.default_rng(11)
C_IAPP, C_INS, C_CTL = PAL["magenta"], PAL["blue"], PAL["mid"]


def mean_ci(v):
    v = np.asarray(v, float)
    m = v.mean()
    h = T.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
    return m, m - h, m + h


def ratio_label(r):
    a, b = r.split("/") if "/" in r else (r, None)
    return gene(a) + ("/" + gene(b) if b else "")


fig = new_figure(height_mm=66)

# A. log2 IAPP/INS per donor by age bin.
ax = mm_axes(fig, 13, 12, 48, 46)
style_axes(ax)
for i, b in enumerate(bins):
    v = dn.loc[dn.age_bin == b, "log2_IAPP_INS"]
    ax.scatter(i + (rng.random(len(v)) - 0.5) * 0.5, v, s=3, color=C_CTL, lw=0, zorder=2)
    m, lo, hi = mean_ci(v)
    ax.plot([i, i], [lo, hi], color=C_IAPP, lw=1.0, zorder=3)
    ax.plot([i - 0.25, i + 0.25], [m, m], color=C_IAPP, lw=1.2, zorder=3)
    ax.text(i, -13.6, f"n = {len(v)}" if i == 0 else f"{len(v)}", ha="center", va="bottom", fontsize=6, color=INK)
ax.set_xticks(range(len(bins)))
ax.set_xticklabels([b.replace("-", "–") for b in bins], fontsize=6)
ax.set_xlabel("Age (years)")
ax.set_ylabel(f"{gene('IAPP')}/{gene('INS')} RNA (log2)")
ax.set_ylim(-14, 0.5)
ax.set_xlim(-0.6, len(bins) - 0.4)
panel_letter(fig, ax, "A", dx_mm=-11)

# B. IAPP and INS separately: bin means relative to the youngest bin.
ax = mm_axes(fig, 76, 12, 38, 46)
style_axes(ax)
for col, lab, c, dx in [("log2_IAPP", gene("IAPP"), C_IAPP, -0.08), ("log2_INS", gene("INS"), C_INS, 0.08)]:
    ref = dn.loc[dn.age_bin == bins[0], col].mean()
    ms, los, his = [], [], []
    for b in bins:
        m, lo, hi = mean_ci(dn.loc[dn.age_bin == b, col] - ref)
        ms.append(m), los.append(lo), his.append(hi)
    x = np.arange(len(bins)) + dx
    ax.vlines(x, los, his, color=c, lw=0.8, zorder=2)
    ax.plot(x, ms, "o-", color=c, ms=2.5, lw=0.9, zorder=3, label=lab)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks(range(len(bins)))
ax.set_xticklabels([b.replace("-", "–") for b in bins], fontsize=6)
ax.set_xlabel("Age (years)")
ax.set_ylabel("RNA relative to ages 20–29 (log2)")
ax.legend(loc="lower left", fontsize=6, handlelength=1.2, frameon=False)
panel_letter(fig, ax, "B", dx_mm=-11)

# C. Change per decade (adjusted), with 95% intervals.
ax = mm_axes(fig, 136, 12, 33, 46)
style_axes(ax)
order = ["IAPP", "INS", "IAPP/INS", "IAPP/PCSK1", "IAPP/CPE", "IAPP/CHGA", "PCSK1/INS", "G6PC2/INS", "SLC30A8/INS",
         "ABCC8/INS"]
for k, f in enumerate(order):
    r = base.loc[f]
    y = len(order) - 1 - k
    c = C_IAPP if f.startswith("IAPP") else (C_INS if f == "INS" else C_CTL)
    ax.plot([r.ci_lo, r.ci_hi], [y, y], color=c, lw=1.0, zorder=2)
    ax.scatter([r.beta_per_decade], [y], s=10, color=c, lw=0, zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([ratio_label(f) for f in order[::-1]], fontsize=6)
ax.set_xlim(-0.55, 0.25)
ax.set_xticks([-0.4, -0.2, 0, 0.2])
ax.set_xticklabels(["−0.4", "−0.2", "0", "0.2"])
ax.set_xlabel("Change per decade (log2)")
ax.set_ylim(-0.7, len(order) - 0.3)
panel_letter(fig, ax, "C", dx_mm=-20)

audit_text(fig)
(A / "figures").mkdir(exist_ok=True)
save(fig, str(A / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
