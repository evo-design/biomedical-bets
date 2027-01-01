"""Figure 1: homozygotes for an FBXW8 frameshift occur at the expected frequency in people, while Fbxw8-null mice
are depleted. Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, REPO, RES, SITE  # noqa: E402

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(HERE / "numbers.json"))
SITE.mkdir(parents=True, exist_ok=True)
C_H, C_H2, C_M = PAL["blue"], PAL["blue_light"], PAL["magenta"]
fig = new_figure(62)
B, Hh = 11, 44

# ------------------------------------------------------------------ (A) observed / expected, people and mice
H = pd.read_csv(RES / "homozygotes.tsv", sep="\t").set_index("cohort")
ax = mm_axes(fig, 24, B, 62, Hh)
style_axes(ax)
rows = [("gnomAD v4.1", "gnomAD", C_H, "s"), ("All of Us", "All of Us", C_H, "s"),
        ("gnomAD v4.1 + All of Us", "gnomAD and\nAll of Us", C_H, "D"), ("FinnGen R12", "FinnGen\n(imputed)", C_H2, "s")]
n = len(rows) + 2
for i, (k, lab, col, mk) in enumerate(rows):
    r = H.loc[k]
    y = n - 1 - i
    ax.plot([r.lo95, r.hi95], [y, y], color=col, lw=1.0, solid_capstyle="butt")
    ax.scatter([r.ratio], [y], marker=mk, s=16 if mk == "D" else 12, color=col, lw=0, zorder=3)
imp = NUM["impc"]["hom_over_expected"]
ax.scatter([imp], [0], marker="o", s=14, color=C_M, lw=0, zorder=3)
# published Fbxw8-null alleles: about 30% (Tsutsumi et al. 2008) and one-third (Tsunematsu et al. 2006) born alive
ax.plot([0.30, 1 / 3], [1, 1], color=C_M, lw=2.2, solid_capstyle="butt", zorder=3)
ax.axvline(1, color=PAL["ink2"], lw=0.4, zorder=1)
ax.set_xscale("log")
ax.set_xlim(0.008, 3.5)
ax.set_xticks([0.01, 0.1, 1])
ax.set_xticklabels(["0.01", "0.1", "1"])
ax.set_yticks(range(n))
ax.set_yticklabels(["Mice, IMPC\ncolony", "Mice, published\nnull alleles"] + [r[1] for r in rows][::-1], fontsize=6)
ax.set_ylim(-0.6, n - 0.4)
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Homozygotes, observed / expected")
panel_letter(fig, ax, "A", dx_mm=-22)

# ------------------------------------------------------------------ (B) IMPC colony genotypes
I = pd.read_csv(RES / "impc_viability.tsv", sep="\t")
ax = mm_axes(fig, 102, B, 30, Hh)
style_axes(ax)
x = np.arange(3)
ax.bar(x - 0.19, I.expected, width=0.36, color=PAL["mid2"], lw=0, label="Mendelian")
ax.bar(x + 0.19, I.observed, width=0.36, color=C_M, lw=0, label="Observed")
ax.set_xticks(x)
ax.set_xticklabels(["+/+", "+/−", "−/−"])
ax.set_ylabel("Pups")
ax.legend(loc="upper right", bbox_to_anchor=(1.05, 1.08), fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-9)

# ------------------------------------------------------------------ (C) Genebass burden tests, quantile-quantile
G = pd.read_csv(RES / "genebass_fbxw8_plof.tsv", sep="\t").dropna(subset=["Pvalue_Burden"])
G = G.sort_values("Pvalue_Burden").reset_index(drop=True)
m = len(G)
exp = -np.log10((np.arange(1, m + 1) - 0.5) / m)
obs = -np.log10(G.Pvalue_Burden.values)
sel = G.label.fillna("") != ""
ax = mm_axes(fig, 145, B, 25, Hh)
style_axes(ax)
lim = max(exp.max(), obs.max()) * 1.05
ax.plot([0, lim], [0, lim], color=PAL["ink2"], lw=0.4)
ax.scatter(exp[~sel], obs[~sel], s=2.2, color=PAL["mid"], lw=0)
ax.scatter(exp[sel], obs[sel], s=10, color=C_H, lw=0, zorder=3)
ax.set_xlim(0, lim)
ax.set_ylim(0, lim)
ax.set_xlabel(r"Expected $-\log_{10}$ p")
ax.set_ylabel(r"Observed $-\log_{10}$ p")
panel_letter(fig, ax, "C", dx_mm=-9)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
