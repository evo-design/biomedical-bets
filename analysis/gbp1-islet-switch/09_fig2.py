"""Figure 2: what opens the GBP1 gate. Reads results/ only; writes figures/fig2.{pdf,png} and the site copy."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import shutil

import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter, NullFormatter

from common import A, REPO, RES
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

rng = np.random.default_rng(7)
plain = FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}")
fig = new_figure(height_mm=62)
H = 62


def jitter(n, w=0.18):
    return rng.uniform(-w, w, n)


# ---------------- A: adult beta cells, fold over control per stimulus
F = pd.read_csv(RES / "maestas_folds.tsv", sep="\t")
F = F[F.gene == "GBP1"]
conds = [("IFNG", "IFN-γ", PAL["blue"]), ("IL1BIFNG", "IL-1β + IFN-γ", PAL["blue"]), ("CM", "Cytokine mix", PAL["blue"]),
         ("TNFA", "TNF", PAL["violet_mid"]), ("IL1B", "IL-1β", PAL["violet_mid"]),
         ("TG", "Thapsigargin", PAL["peach"]), ("BFA", "Brefeldin A", PAL["peach"])]
ax = mm_axes(fig, 14, 17, 50, H - 24)
style_axes(ax)
for i, (c, lab, col) in enumerate(conds):
    v = F[F.condition == c].sort_values("patient").fold.to_numpy()
    ax.scatter(i + jitter(len(v)), v, s=9, color=col, edgecolor=PAL["ink"], linewidth=0.3, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=0.8, zorder=4)
ax.axhline(1, color=PAL["mid"], lw=0.5, zorder=1)
ax.axhline(3, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_yscale("log")
ax.yaxis.set_major_formatter(plain)
ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_ylim(0.3, 1500)
ax.set_xlim(-0.6, len(conds) - 0.4)
ax.set_xticks(range(len(conds)))
ax.set_xticklabels([c[1] for c in conds], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylabel(f"Beta-cell {gene('GBP1')} fold vs control")
panel_letter(fig, ax, "A", dx_mm=-12)

# ---------------- B: viral stimuli (48 h), beta-cell GBP1 CPM per patient
V = pd.read_csv(RES / "viral_beta.tsv", sep="\t")
V = V[(V.time == "48 h") & V.evaluable]
order = ["control", "poly(I:C)", "CVB3"]
ax = mm_axes(fig, 76, 17, 24, H - 24)
style_axes(ax)
for p, g in V.groupby("patient"):
    if set(g.condition) != set(order):
        continue  # patient 4 has no time-labelled control or poly(I:C) sample
    y = [g.loc[g.condition == c, "GBP1_cpm"].iloc[0] + 1 for c in order]
    ax.plot(range(3), y, color=PAL["mid"], lw=0.6, zorder=2)
    ax.scatter(range(3), y, s=9, color=[PAL["light"], PAL["blue"], PAL["sage"]], edgecolor=PAL["ink"], linewidth=0.3,
               zorder=3)
ax.set_yscale("log")
ax.yaxis.set_major_formatter(plain)
ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_ylim(1, 40)
ax.set_xlim(-0.5, 2.5)
ax.set_xticks(range(3))
ax.set_xticklabels(["Water", "Poly(I:C)", "CVB3"], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylabel(f"Beta-cell {gene('GBP1')} (CPM + 1)")
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------- C: whole islets, per-donor log2 change
D = pd.read_csv(RES / "bulk_gbp1_per_donor.tsv", sep="\t")
sets = [("GSE310965", "Cytokines (1)", PAL["blue"]), ("GSE205853", "Cytokines (2)", PAL["blue"]),
        ("GSE251911 IL-1beta + IFN-gamma vs untreated", "Cytokines (3)", PAL["blue"]),
        ("GSE251911 thapsigargin vs DMSO", "Thapsigargin (3)", PAL["peach"])]
ax = mm_axes(fig, 113, 17, 24, H - 24)
style_axes(ax)
for i, (ds, lab, col) in enumerate(sets):
    g = D[D.dataset == ds]
    if ds == "GSE310965" or ds == "GSE205853":
        v = (g.trt - g.ctrl).to_numpy()
    else:
        v = (np.log2(g.trt + 1) - np.log2(g.ctrl + 1)).to_numpy()
    ax.scatter(i + jitter(len(v), 0.2), v, s=6, color=col, edgecolor=PAL["ink"], linewidth=0.25, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [np.mean(v)] * 2, color=PAL["ink"], lw=0.8, zorder=4)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
ax.set_xlim(-0.6, len(sets) - 0.4)
ax.set_ylim(-2.5, 9)
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s[1] for s in sets], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylabel(f"Islet {gene('GBP1')} change (log2)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D: thapsigargin in whole islets also raises interferon genes
G = pd.read_csv(RES / "bulk_gse251911_genes_per_donor.tsv", sep="\t")
G = G[G.contrast == "thapsigargin vs DMSO"]
genes = [("HSPA5", PAL["peach"]), ("DDIT3", PAL["peach"]), ("GBP1", PAL["magenta"]), ("GBP5", PAL["blue"]),
         ("CXCL10", PAL["blue"]), ("STAT1", PAL["blue"])]
ax = mm_axes(fig, 148, 17, 22, H - 24)
style_axes(ax)
for i, (g_, col) in enumerate(genes):
    v = G[G.gene == g_].log2fc.to_numpy()
    ax.bar(i, v.mean(), width=0.65, color=col, edgecolor="none", zorder=2)
    ax.scatter(i + jitter(len(v), 0.15), v, s=3, color=PAL["ink"], linewidth=0, zorder=3)
ax.axhline(0, color=PAL["ink"], lw=0.5, zorder=1)
ax.set_xlim(-0.6, len(genes) - 0.4)
ax.set_xticks(range(len(genes)))
ax.set_xticklabels([gene(g_) for g_, _ in genes], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylabel("Thapsigargin vs DMSO (log2)")
panel_letter(fig, ax, "D", dx_mm=-10)

audit_text(fig)
out = A / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "gbp1-islet-switch"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
