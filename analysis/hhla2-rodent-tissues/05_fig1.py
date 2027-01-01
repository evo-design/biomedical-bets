"""Figure 1: HHLA2 across eleven tissues of guinea pigs and naked mole-rats (Bens et al. 2018), animal by animal, and
the tissue-choice search over all shared genes. Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and
copies the PNG to site/assets/figures/<slug>/."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, HERE, PC, RES, TISSUE_NAMES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
M = pd.read_csv(RES / "bens_tissue_medians.tsv", sep="\t")
S = pd.read_csv(RES / "bens_hhla2_samples.tsv", sep="\t", dtype={"animal": str})
scores = np.loadtxt(RES / "bens_search_scores.txt")
GPC, NMC = PAL["blue"], PAL["magenta"]
H = gene("HHLA2")
fig = new_figure(66)


def logy(ax, lo=0.03, hi=100):
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_yticks([0.1, 1, 10, 100])
    ax.set_yticklabels(["0.1", "1", "10", "100"])


# (A) tissue medians
ax = mm_axes(fig, 12, 17, 62, 42)
style_axes(ax)
m = M[M.gene == "HHLA2"].pivot(index="tissue", columns="species", values="median_cpm")
order = ["CER", "HYP", "PIT", "ADR", "THY", "HRT", "KID", "LVR", "SKN", "OVR", "TES"]
x = np.arange(len(order))
for sp, c, lab, dx in (("GP", GPC, "guinea pig", -0.12), ("NMR", NMC, "naked mole-rat", 0.12)):
    v = m.loc[order, sp].values + PC / 5
    ax.plot(x + dx, v, "o", color=c, ms=3.5, label=lab)
    ax.vlines(x + dx, 0.03, v, color=c, lw=0.8)
logy(ax)
ax.set_xticks(x)
ax.set_xticklabels([TISSUE_NAMES[t] for t in order], rotation=50, ha="right")
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel(f"{H} median CPM")
ax.legend(loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.08))
panel_letter(fig, ax, "A", dx_mm=-10)

# (B) per animal, brain against liver and skin
ax = mm_axes(fig, 88, 17, 40, 42)
style_axes(ax)
pairs = [("CER", "LVR"), ("HYP", "SKN")]
pos = {("GP", 0): 0, ("GP", 1): 1, ("NMR", 0): 2.4, ("NMR", 1): 3.4}
for sp, c in (("GP", GPC), ("NMR", NMC)):
    s = S[S.species == sp].pivot(index="animal", columns="tissue", values="hhla2_cpm")
    for j, (a, b) in enumerate(pairs):
        v = s[[a, b]].dropna() + PC / 5
        x0 = pos[(sp, j)]
        for _, r in v.iterrows():
            ax.plot([x0 - 0.22, x0 + 0.22], [r[a], r[b]], color=c, lw=0.4, alpha=0.6)
        n = N[f"paired_{sp}_{a}_{b}_n"]
        k = N[f"paired_{sp}_{a}_{b}_brain_higher"] if sp == "GP" else N[f"paired_{sp}_{a}_{b}_periphery_higher"]
        ax.text(x0, 140, f"{k}/{n}", ha="center", fontsize=6)
logy(ax, hi=200)
ax.set_xticks([p - d for p in pos.values() for d in (0.22, -0.22)])
ax.set_xticklabels(["cer", "liv", "hyp", "skin"] * 2, fontsize=5.5)
ax.set_xlim(-0.5, 3.9)
ax.text(0.5, -0.24, "guinea pig", transform=ax.get_xaxis_transform(), ha="center", fontsize=6)
ax.text(2.9, -0.24, "naked mole-rat", transform=ax.get_xaxis_transform(), ha="center", fontsize=6)
ax.set_ylabel(f"{H} CPM")
panel_letter(fig, ax, "B", dx_mm=-10)

# (C) tissue-choice search
ax = mm_axes(fig, 142, 17, 26, 42)
style_axes(ax)
ax.hist(scores[np.isfinite(scores)], bins=np.arange(-3, 4.6, 0.25), color=PAL["mid"], lw=0)
ax.set_yscale("log")
ax.set_ylim(0.7, 1e4)
ax.set_xlim(-3, 5)
ax.annotate(f"{H}\nrank {N['search_main_rank']}", xy=(N["search_main_score"], 1.2), xytext=(N["search_main_score"], 60),
            ha="center", fontsize=6, arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["ink"]))
ax.set_xlabel("Best reversal score (log2)")
ax.set_ylabel("Genes")
ax.text(-2.8, 1e4, f"{N['search_main_genes']:,} genes", fontsize=6, va="top")
panel_letter(fig, ax, "C", dx_mm=-10)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", site / "fig1.png")
print("wrote", FIG / "fig1.png")
