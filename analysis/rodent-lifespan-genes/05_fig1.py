"""Figure 1: lifespan-correlated gene counts per tissue against traits simulated on the tree, the number of observations
behind the published p values, and species-level counts. Reads results/ only."""
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, RES, SITE, TISSUES  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text  # noqa: E402

c = pd.read_csv(RES / "counts.tsv", sep="\t").set_index("tissue")
nl = pd.read_csv(RES / "null_counts.tsv", sep="\t")
L = pd.read_csv(RES / "lu_table.tsv", sep="\t").set_index("tissue")

fig = new_figure(height_mm=100)

# ---------------------------------------------------------------- A: published, reproduced, and null counts
ax = style_axes(mm_axes(fig, 16, 56, 86, 38), grid=True)
rng = np.random.default_rng(3)
for i, t in enumerate(TISSUES):
    d = nl[nl["tissue"] == t]["sample_hits"].values
    ax.scatter(i + rng.uniform(-0.22, 0.22, len(d)), d, s=2.5, color=PAL["mid2"], lw=0, zorder=2)
    lo, hi = np.quantile(d, [0.05, 0.95])
    ax.plot([i + 0.3, i + 0.3], [lo, hi], color=PAL["ink2"], lw=0.6, zorder=3)
    ax.plot([i - 0.26, i + 0.26], [np.median(d)] * 2, color=PAL["ink2"], lw=1.0, zorder=3)
    ax.scatter(i - 0.06, L.loc[t, "hits"], s=26, marker="D", color=PAL["blue"], lw=0, zorder=4)
    ax.scatter(i + 0.06, c.loc[t, "hits"], s=22, facecolor="none", edgecolor=INK, lw=0.7, zorder=5)
ax.set_xticks(range(len(TISSUES)))
ax.set_xticklabels(TISSUES)
ax.set_xlim(-0.5, len(TISSUES) - 0.5)
ax.set_ylim(0, 4200)
ax.set_ylabel("Genes passing the rule")
ax.scatter([], [], s=26, marker="D", color=PAL["blue"], lw=0, label="Published")
ax.scatter([], [], s=22, facecolor="none", edgecolor=INK, lw=0.7, label="Recomputed")
ax.scatter([], [], s=6, color=PAL["mid2"], lw=0, label="Random traits on the tree")
ax.legend(loc="upper left", ncol=3, fontsize=5.5, columnspacing=0.8)
panel_letter(fig, ax, "A", dx_mm=-14, dy_mm=0.5)

# ---------------------------------------------------------------- B: observations implied by the published p values
ax = style_axes(mm_axes(fig, 124, 56, 40, 38))
xs, ys = c.loc[TISSUES, "n_samples"], L.loc[TISSUES, "fitted_n_spearman"]
xp, yp = c.loc[TISSUES, "n_species"], L.loc[TISSUES, "fitted_n_pic"]
ax.plot([0, 120], [0, 120], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.scatter(xs, ys, s=14, color=PAL["blue"], lw=0, zorder=2, label="Spearman, vs samples")
ax.scatter(xp, yp, s=14, color=PAL["magenta"], lw=0, zorder=2, label="Contrasts, vs species")
ax.set_xlim(0, 120)
ax.set_ylim(0, 120)
ax.set_xlabel("Samples or species in the tissue")
ax.set_ylabel("Observations implied by P values")
ax.legend(loc="upper left", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-12, dy_mm=0.5)

# ---------------------------------------------------------------- C: false-positive rate for random traits
ax = style_axes(mm_axes(fig, 16, 10, 50, 32), grid=True)
fp = nl.groupby("tissue")[["sample_frac_p05", "species_frac_p05"]].mean().loc[TISSUES]
x = np.arange(len(TISSUES))
ax.bar(x - 0.19, fp["sample_frac_p05"], 0.36, color=PAL["blue_light"], lw=0, zorder=2, label="Samples as units")
ax.bar(x + 0.19, fp["species_frac_p05"], 0.36, color=PAL["ink2"], lw=0, zorder=2, label="Species means")
ax.axhline(0.05, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=3)
ax.set_xticks(x)
ax.set_xticklabels(TISSUES, fontsize=5.5)
ax.set_ylim(0, 0.5)
ax.set_ylabel("Fraction of genes at P < 0.05")
ax.legend(loc="upper left", ncol=2, fontsize=5.5, columnspacing=0.8)
panel_letter(fig, ax, "C", dx_mm=-14, dy_mm=0.5)

# ---------------------------------------------------------------- D: species-level counts
ax = style_axes(mm_axes(fig, 90, 10, 74, 32), grid=True)
w = 0.2
vals = [("species_q90", "Species means, random traits (90th pct.)", PAL["mid2"]),
        ("species_hits", "Species means, lifespan", PAL["ink2"]),
        ("pgls_mls_q10", "Phylogenetic regression, lifespan", PAL["violet"]),
        ("pgls_mls_mass_q10", "Phylogenetic regression, lifespan + mass", PAL["lavender"])]
q90 = nl.groupby("tissue")["species_hits"].quantile(0.9)
for k, (col, lab, colr) in enumerate(vals):
    v = q90.loc[TISSUES].values if col == "species_q90" else c.loc[TISSUES, col].values
    ax.bar(x + (k - 1.5) * w, np.log10(v + 1), w, color=colr, lw=0, zorder=2, label=lab)
ax.set_xticks(x)
ax.set_xticklabels(TISSUES, fontsize=5.5)
ax.set_yticks(np.log10(np.array([0, 10, 100, 1000]) + 1))
ax.set_yticklabels(["0", "10", "100", "1,000"])
ax.set_ylim(0, np.log10(1001))
ax.set_ylabel("Genes")
ax.legend(loc="upper left", ncol=2, fontsize=5.2, columnspacing=0.8)
panel_letter(fig, ax, "D", dx_mm=-10, dy_mm=0.5)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
