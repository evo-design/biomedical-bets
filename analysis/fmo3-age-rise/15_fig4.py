"""Figure 4 (two candidate drivers lower FMO3: TGF-beta in lung fibroblasts, IL-13 in airway epithelium) from results/
and numbers.json."""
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
rng = np.random.default_rng(1)  # fixed horizontal jitter

fig = new_figure(56)

# A: TGF-beta against untreated, lung fibroblast lines (26 comparisons; medium-change pairs left out)
ax = mm_axes(fig, 15, 12, 40, 38)
style_axes(ax)
T = pd.read_csv(R / "tgfb_comparisons.tsv", sep="\t")
T = T[T.kind != "medium"]
genes = [("FMO3", PAL["magenta"]), ("FMO2", PAL["blue"]), ("ACTA2", PAL["ink2"]), ("SERPINE1", PAL["ink2"])]
ax.axhline(0, color=INK, lw=0.5, zorder=0)
for i, (g, c) in enumerate(genes):
    v = T.loc[T.gene == g, "log2fc"].values
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=5, color=c, lw=0, alpha=0.85, zorder=1)
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=INK, lw=1.0, zorder=2)
ax.set_xticks(range(len(genes)))
ax.set_xticklabels([gene(g) for g, _ in genes], fontsize=5.5)
ax.set_xlim(-0.6, len(genes) - 0.4)
ax.set_ylabel("TGF-\u03b2 against untreated\n(log2 fold change)")
ax.set_title("Lung fibroblasts", fontsize=6, pad=2)
panel_letter(fig, ax, "A", dx_mm=-13, dy_mm=2)

# B: IL-13 in differentiated airway epithelium, eight donor series
ax = mm_axes(fig, 69, 12, 26, 38)
style_axes(ax)
E = pd.read_csv(R / "il13_gse240741.tsv", sep="\t")
E = E[E.gene == "FMO3"]
for _, r in E.iterrows():
    ax.plot([0, 1, 2], [r.DMSO, r.IL13_2d, r.IL13_3w], color=PAL["magenta"], lw=0.6, alpha=0.9)
    ax.scatter([0, 1, 2], [r.DMSO, r.IL13_2d, r.IL13_3w], s=5, color=PAL["magenta"], lw=0, zorder=2)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["None", "2 days", "3 weeks"], fontsize=5.5)
ax.set_xlim(-0.3, 2.3)
ax.set_ylim(0, max(4.5, float(E[["DMSO", "IL13_2d", "IL13_3w"]].values.max()) + 0.2))
ax.set_xlabel("IL-13")
ax.set_ylabel(gene("FMO3") + " (log2 of 1 + TPM)")
ax.set_title("Airway cultures", fontsize=6, pad=2)
panel_letter(fig, ax, "B", dx_mm=-13, dy_mm=2)

# C: nasal brushings, FMO3 against a three-gene IL-13 response score
ax = mm_axes(fig, 109, 12, 28, 38)
style_axes(ax)
G = pd.read_csv(R / "il13_gala.tsv", sep="\t")
ax.scatter(G.t2_score, G.FMO3, s=2, color=PAL["magenta"], lw=0, alpha=0.6)
ax.set_xlabel("IL-13 response score")
ax.set_ylabel(gene("FMO3") + " (log2 normalized)")
ax.set_title("Nasal brushings", fontsize=6, pad=2)
panel_letter(fig, ax, "C", dx_mm=-13, dy_mm=2)

# D: change in nasal FMO3 over 24 weeks of dupilumab or placebo
ax = mm_axes(fig, 150, 12, 20, 38)
style_axes(ax)
S = pd.read_csv(R / "il13_sinus52_pairs.tsv", sep="\t")
ax.axhline(0, color=INK, lw=0.5, zorder=0)
for i, (arm, c) in enumerate([("Placebo", PAL["mid"]), ("Dupilumab", PAL["violet"])]):
    v = S.loc[S.arm == arm, "chg"].values
    ax.scatter(i + rng.uniform(-0.22, 0.22, len(v)), v, s=5, color=c, lw=0, alpha=0.9, zorder=1)
    ax.plot([i - 0.3, i + 0.3], [np.mean(v)] * 2, color=INK, lw=1.0, zorder=2)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Placebo", "Dupilumab"], fontsize=5.5)
ax.set_xlim(-0.6, 1.6)
ax.set_ylabel("Change in " + gene("FMO3") + "\n(log2 signal)")
ax.set_title("Nasal polyps", fontsize=6, pad=2)
panel_letter(fig, ax, "D", dx_mm=-13, dy_mm=2)

audit_text(fig)
save(fig, str(F / "fig4"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(F / "fig4.png", SITE / "fig4.png")
print("wrote fig4")
