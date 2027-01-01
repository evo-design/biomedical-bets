"""Figure 2: what switches the IL18BP gate on, how much it leaks at rest, and how little IL-18 there is to neutralise.
Reads results/ only; writes figures/fig2.{pdf,png} and copies fig2.png to site/assets/figures/il18bp-attack-locus/."""
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import numpy as np
import pandas as pd

from common import A, REPO, RES
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

rs = np.random.RandomState(1)
F = pd.read_csv(RES / "single_stimuli_folds.tsv", sep="\t")
V = pd.read_csv(RES / "viral_pairs.tsv", sep="\t")
D = pd.read_csv(RES / "adult_rest_by_donor.tsv", sep="\t")
G = pd.read_csv(RES / "graft_by_class.tsv", sep="\t")
K = pd.read_csv(RES / "bulk_per_donor.tsv", sep="\t")

fig = new_figure(height_mm=90.5)
C_IL, C_GB = PAL["magenta"], PAL["blue"]

# ---------------------------------------------------------------- A: single stimuli, fold over control (GSE237448)
conds = [("IFNG", "IFN-γ"), ("IL1BIFNG", "IL-1β +\nIFN-γ"), ("CM", "Cytokine\nmix"), ("TNFA", "TNF"), ("IL1B", "IL-1β"),
         ("TG", "Thapsi-\ngargin"), ("BFA", "Brefel-\ndin A")]
ax = mm_axes(fig, 13, 52, 62, 33)
style_axes(ax)
for i, (c, lab) in enumerate(conds):
    for g, dx, colr in [("IL18BP", -0.17, C_IL), ("GBP1", 0.17, C_GB)]:
        v = F[(F.gene == g) & (F.condition == c)].fold.to_numpy()
        x = i + dx + rs.uniform(-0.06, 0.06, len(v))
        ax.scatter(x, v, s=8, color=colr, edgecolor=INK, linewidth=0.3, zorder=3)
        ax.plot([i + dx - 0.13, i + dx + 0.13], [np.median(v)] * 2, color=INK, lw=0.8, zorder=4)
ax.axhline(1, color=INK, lw=0.5)
ax.set_yscale("log")
ax.set_ylim(0.3, 1000)
ax.set_xticks(range(len(conds)))
ax.set_xticklabels([l for _, l in conds], fontsize=5.5)
ax.set_xlim(-0.6, len(conds) - 0.4)
ax.set_ylabel("Fold over control (beta cells)")
ax.scatter([], [], s=8, color=C_IL, edgecolor=INK, linewidth=0.3, label=gene("IL18BP"))
ax.scatter([], [], s=8, color=C_GB, edgecolor=INK, linewidth=0.3, label=gene("GBP1"))
ax.legend(loc="upper right", fontsize=6, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------------------------------------------------------- B: poly(I:C) pairs (GSE274264)
P = V[V.condition == "PolyIC"].copy()
P["lab"] = P.patient.str.replace("patient", "") + np.where(P.time == "untimed", "", " " + P.time.str.replace("hr", " h"))
P = P.sort_values(["time", "patient"])
ax = mm_axes(fig, 89, 52, 30, 33)
style_axes(ax)
for k, (_, r) in enumerate(P.iterrows()):
    ax.plot([0, 1], [r.IL18BP_l2fc, r.GBP1_l2fc], color=PAL["mid2"], lw=0.5, zorder=2)
ax.scatter(np.zeros(len(P)) + rs.uniform(-0.05, 0.05, len(P)), P.IL18BP_l2fc, s=10, color=C_IL, edgecolor=INK,
           linewidth=0.3, zorder=3)
ax.scatter(np.ones(len(P)) + rs.uniform(-0.05, 0.05, len(P)), P.GBP1_l2fc, s=10, color=C_GB, edgecolor=INK,
           linewidth=0.3, zorder=3)
ax.axhline(1, color=INK, lw=0.5, ls=(0, (3, 2)))
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks([0, 1])
ax.set_xticklabels([gene("IL18BP"), gene("GBP1")])
ax.set_xlim(-0.45, 1.45)
ax.set_ylim(-1, 3)
ax.set_ylabel("Change with poly(I:C) (log2)")
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: resting expression per donor
E = D[(D.n_cells >= 20) & (D.group != "HPAP type 1 diabetes")]
ctl = G[(G.group == "graft_control") & (G.cls == "beta")]
ax = mm_axes(fig, 133, 52, 37, 33)
style_axes(ax)
cats = [(E.IL18BP_cpm, 0, C_IL), (E.GBP1_cpm, 1, C_GB), (ctl.IL18BP_cpm, 2.5, C_IL), (ctl.GBP1_cpm, 3.5, C_GB)]
for v, x0, colr in cats:
    v = v.to_numpy()
    x = x0 + rs.uniform(-0.22, 0.22, len(v))
    ax.scatter(x, v + 0.1, s=5, color=colr, edgecolor=INK, linewidth=0.25, zorder=3)
    ax.plot([x0 - 0.32, x0 + 0.32], [np.median(v) + 0.1] * 2, color=INK, lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.08, 20)
ax.set_xticks([0, 1, 2.5, 3.5])
ax.set_xticklabels([gene("IL18BP"), gene("GBP1"), gene("IL18BP"), gene("GBP1")], fontsize=5.5)
ax.set_xlim(-0.6, 4.1)
ax.text(0.5, -0.13, "Adult donors", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.text(3.0, -0.13, "SC control grafts", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.tick_params(axis="x", pad=1)
ax.set_ylabel("Beta cells at rest (CPM + 0.1)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: bulk islets per donor
ax = mm_axes(fig, 13, 11, 62, 28)
style_axes(ax)
sets = [("GSE310965", "Study 1 (20 donors)", 0), ("GSE205853", "Study 2 (4 donors)", 4)]
genes = [("IL18BP", C_IL), ("IL18", PAL["peach"]), ("GBP1", C_GB)]
ticks, labs = [], []
for ds, lab, x0 in sets:
    for j, (g, colr) in enumerate(genes):
        v = K[(K.dataset == ds) & (K.gene == g)]["diff"].to_numpy()
        x = x0 + j + rs.uniform(-0.18, 0.18, len(v))
        ax.scatter(x, v, s=7, color=colr, edgecolor=INK, linewidth=0.3, zorder=3)
        ax.plot([x0 + j - 0.3, x0 + j + 0.3], [v.mean()] * 2, color=INK, lw=0.8, zorder=4)
        ticks.append(x0 + j)
        labs.append(gene(g))
    ax.text(x0 + 1, -0.15, lab, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(ticks)
ax.set_xticklabels(labs, fontsize=6)
ax.set_xlim(-0.6, 6.6)
ax.set_ylabel("Change with cytokines (log2)")
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: ligand and receptor in graft immune cells
imm = G[(G.group == "graft_infiltrated") & (G.cls == "immune")]
gl = [("IL18", "IL18"), ("IL18R1", "IL18R1"), ("IL18RAP", "IL18RAP"), ("IL18BP", "IL18BP"), ("IFNG", "IFNG")]
ecol = {"IL18": PAL["peach"], "IL18R1": PAL["sage"], "IL18RAP": PAL["sage"], "IL18BP": C_IL, "IFNG": PAL["violet"]}
ax = mm_axes(fig, 99, 11, 71, 28)
style_axes(ax)
for i, (g, lab) in enumerate(gl):
    v = imm[f"{g}_cpm"].to_numpy()
    x = i + rs.uniform(-0.18, 0.18, len(v))
    ax.scatter(x, v + 0.01, s=8, color=ecol[g], edgecolor=INK, linewidth=0.3, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [np.median(v) + 0.01] * 2, color=INK, lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.005, 3000)
ax.set_xticks(range(len(gl)))
ax.set_xticklabels([gene(l) for _, l in gl], fontsize=6)
ax.set_xlim(-0.6, len(gl) - 0.4)
ax.set_ylabel("Immune cells (CPM + 0.01)")
panel_letter(fig, ax, "E", dx_mm=-13)

audit_text(fig)
out = A / "figures" / "fig2"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "il18bp-attack-locus"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
