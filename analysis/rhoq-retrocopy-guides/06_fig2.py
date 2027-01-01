"""Figure 2: controls for the guide comparison (cutting toxicity, weak guides against essential genes, TP53, liver lines)."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
OUT = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "rhoq-retrocopy-guides"
CLEAN = "ACCGTCTTCGACCACTACGC"

S = pd.read_csv(RES / "guide_scores.tsv", sep="\t")
C = pd.read_csv(RES / "guide_copy_summary.tsv", sep="\t")
cons = C.drop_duplicates(["library", "construct"]).set_index("construct").construct_copies_cut
S["copies"] = S.guide.map(cons).astype(int)
inert = pd.read_csv(RES / "inert_guides_Avana.tsv", sep="\t")
ctl = pd.read_csv(RES / "control_guides_Avana.tsv", sep="\t")
tp = pd.read_csv(RES / "tp53_per_model.tsv", sep="\t", index_col=0)
d2 = pd.read_csv(RES / "demeter2_rhoq.tsv", sep="\t", index_col=0)
PM = pd.read_csv(RES / "guide_per_model_Avana.tsv", sep="\t", index_col=0)

fig = new_figure(height_mm=55)

# ---------------------------------------------------------------- A: inert multi-site guides
ax = mm_axes(fig, 11, 12, 34, 38)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-9)
inert["k"] = inert.n_alignments.clip(upper=5).astype(int)
for k in range(1, 6):
    v = inert[inert.k == k].global_scaled.values
    if not len(v):
        continue
    q1, q2, q3 = np.percentile(v, [25, 50, 75])
    ax.add_patch(Rectangle((k - 0.3, q1), 0.6, q3 - q1, color=PAL["light"], lw=0))
    ax.plot([k - 0.3, k + 0.3], [q2, q2], color=INK, lw=0.8)
av = S[S.library == "Avana"]
for _, r in av.iterrows():
    col = PAL["magenta"] if r.copies == 3 else PAL["lavender"] if r.copies == 1 else PAL["mid"]
    ax.scatter([r.n_alignments + 0.0], [r.global_scaled], s=16, color=col, edgecolor=INK, linewidth=0.3, zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.axhline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.set_xticks(range(1, 6))
ax.set_xticklabels(["1", "2", "3", "4", "5+"])
ax.set_xlim(0.4, 5.6)
ax.set_ylim(-0.4, 2.6)
ax.set_xlabel("Perfect-match genome sites")
ax.set_ylabel("Depletion")

# ---------------------------------------------------------------- B: single guides against essential genes
ax = mm_axes(fig, 57, 12, 34, 38)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-9)
bins = np.linspace(-1.0, 2.5, 36)
for st, col in (("nonessential", PAL["mid"]), ("essential", PAL["blue"])):
    v = ctl[ctl.set == st].global_scaled.clip(-1.0, 2.5)
    ax.hist(v, bins=bins, color=col, alpha=0.7, lw=0, density=True)
x0 = float(S.loc[S.guide == CLEAN, "global_scaled"].iloc[0])
ax.axvline(x0, color=PAL["magenta"], lw=1.0)
ax.set_xlabel("Depletion of single-site guides")
ax.set_ylabel("Density")
ax.set_xlim(-1.0, 2.5)
ax.scatter([], [], marker="s", s=10, color=PAL["blue"], label="essential genes")
ax.scatter([], [], marker="s", s=10, color=PAL["mid"], label="nonessential genes")
ax.plot([], [], color=PAL["magenta"], lw=1.0, label=f"{gene('RHOQ')} unique guide")
ax.legend(loc="upper right", fontsize=5.5, borderaxespad=0.0)

# ---------------------------------------------------------------- C: TP53
ax = mm_axes(fig, 103, 12, 28, 38)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-9)
pos = {("cutting", False): 0, ("cutting", True): 1, ("non", False): 2.6, ("non", True): 3.6}
for (kind, mut), x in pos.items():
    v = tp[tp.tp53_mutant == mut]["cutting_mean" if kind == "cutting" else "non_cutting"].values
    col = PAL["magenta"] if kind == "cutting" else PAL["mid"]
    q1, q2, q3 = np.percentile(v, [25, 50, 75])
    ax.add_patch(Rectangle((x - 0.32, q1), 0.64, q3 - q1, color=col, alpha=0.5 if mut else 0.9, lw=0))
    ax.plot([x - 0.32, x + 0.32], [q2, q2], color=INK, lw=0.8)
ax.set_xticks(list(pos.values()))
ax.set_xticklabels(["WT", "mut", "WT", "mut"])
ax.annotate("cut copies", xy=(0.5, -0.13), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=6)
ax.annotate("unique", xy=(3.1, -0.13), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=6)
ax.set_xlim(-0.6, 4.2)
ax.set_ylim(-0.2, 1.6)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.axhline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.set_ylabel("Depletion (Avana guides)")
ax.tick_params(axis="x", length=0)

# ---------------------------------------------------------------- D: liver cancer lines
ax = mm_axes(fig, 142, 12, 28, 38)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-9)
liv = [c for c in d2.index if c.endswith("_LIVER")]
cut = S[(S.library == "Avana") & (S.copies > 0)].guide.tolist()
sets = [("RNAi", d2.loc[liv, "scaled"].values, PAL["blue"])]
# Avana-screened liver cancer models (written by 03_gene_level.py)
lvm = pd.read_csv(RES / "liver_models.tsv", sep="\t").ModelID.tolist()
sets.append(("Avana\nunique", PM.loc[CLEAN, lvm].dropna().values, PAL["mid"]))
sets.append(("Avana\ncut copies", PM.loc[cut, lvm].mean().dropna().values, PAL["magenta"]))
for i, (lab, v, col) in enumerate(sets):
    xs = i + np.linspace(-0.22, 0.22, len(v))
    ax.scatter(xs, np.clip(v, -0.6, 1.9), s=5, color=col, lw=0, alpha=0.9)
    ax.plot([i - 0.32, i + 0.32], [np.median(v)] * 2, color=INK, lw=0.8)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.axhline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([s[0] for s in sets], fontsize=5.5)
ax.set_ylim(-0.65, 1.95)
ax.set_ylabel("Depletion, liver cancer lines")
ax.tick_params(axis="x", length=0)

audit_text(fig)
OUT.mkdir(exist_ok=True)
save(fig, str(OUT / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(OUT / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
