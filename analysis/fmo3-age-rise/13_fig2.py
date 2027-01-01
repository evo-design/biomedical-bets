"""Figure 2 (protein: FMO3 against age in tumor-adjacent lung from two CPTAC cohorts, the proteome-wide distribution of
the pooled age correlation, and the smallest adult adrenal correlation allowed by the published lifespan statistic)
from results/ and numbers.json."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
F.mkdir(exist_ok=True)
SITE = A.parents[1] / "site" / "assets" / "figures" / "fmo3-age-rise"
N = json.load(open(A / "numbers.json"))

fig = new_figure(52)
C = pd.read_csv(R / "cptac_fmo3_age.tsv", sep="\t")

# A, B: FMO3 protein against age, one cohort per panel, with a least-squares line for orientation
for x0, cohort, label, col, letter in [(14, "LUAD", "adenocarcinoma", PAL["blue"], "A"),
                                       (58, "LSCC", "squamous carcinoma", PAL["dusty_dark"], "B")]:
    ax = mm_axes(fig, x0, 11, 30, 34)
    style_axes(ax)
    d = C[C.cohort == cohort]
    ax.scatter(d.age, d.FMO3, s=5, color=col, lw=0, alpha=0.85)
    b = np.polyfit(d.age, d.FMO3, 1)
    xx = np.array([d.age.min(), d.age.max()])
    ax.plot(xx, np.polyval(b, xx), color=INK, lw=0.7)
    ax.set_xlim(30, 92)
    ax.set_ylim(22.4, 25.1)
    ax.set_xlabel("Patient age (years)")
    if letter == "A":
        ax.set_ylabel("FMO3 protein\n(log2 abundance)")
    ax.set_title("Lung next to " + label, fontsize=6, pad=2)
    panel_letter(fig, ax, letter, dx_mm=-11, dy_mm=2)

# C: pooled age correlation of every quantified protein
ax = mm_axes(fig, 104, 11, 30, 34)
style_axes(ax)
P = pd.read_csv(R / "cptac_age_all_proteins.tsv.gz", sep="\t")
ax.hist(P.rho_pooled, bins=np.arange(-0.6, 0.62, 0.02), color=PAL["mid"], lw=0)
f3 = float(P.loc[P.protein == "FMO3", "rho_pooled"].iloc[0])
ax.annotate("FMO3", xy=(f3, 15), xytext=(f3 + 0.1, 520), ha="center", fontsize=6, color=INK,
            arrowprops=dict(arrowstyle="-|>", color=PAL["magenta"], lw=0.7, mutation_scale=6))
ax.set_xlim(-0.6, 0.62)
ax.set_xlabel("Age correlation (Spearman)")
ax.set_ylabel("Proteins")
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=2)

# D: smallest adrenal correlation among adults compatible with the published all-donor statistic
ax = mm_axes(fig, 148, 11, 22, 34)
style_axes(ax)
Bd = pd.read_csv(R / "ding_bounds.tsv", sep="\t")
ax.axhline(0, color=INK, lw=0.5)
ax.plot(Bd.cutoff, Bd.min_rho, color=PAL["violet"], lw=0.8, zorder=1)
ax.scatter(Bd.cutoff, Bd.min_rho, s=10, color=PAL["violet"], lw=0, zorder=2)
ax.scatter([14], [N["ding"]["rho"]], s=10, color="white", edgecolor=PAL["violet"], lw=0.7, zorder=2)
ax.set_xticks([14, 18, 25, 35])
ax.set_xlim(11, 38)
ax.set_ylim(-0.2, 0.6)
ax.set_xlabel("Age cutoff (years)")
ax.set_ylabel("Adrenal FMO3 age\ncorrelation, lowest possible")
panel_letter(fig, ax, "D", dx_mm=-12, dy_mm=2)

audit_text(fig)
save(fig, str(F / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(F / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
