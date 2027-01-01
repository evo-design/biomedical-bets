"""Figure 1: GBP1 is silent at rest and the top-induced SC-beta gene under immune attack. Reads results/ only;
writes figures/fig1.{pdf,png} and the site copy."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import shutil

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

from common import A, REPO, RES
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

rng = np.random.default_rng(11)
H = 112
fig = new_figure(height_mm=H)
plain = FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}")


def jitter(n, w=0.16):
    return rng.uniform(-w, w, n)


def logaxis(ax):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.yaxis.set_major_formatter(plain)
    ax.yaxis.set_minor_formatter(NullFormatter())


S = pd.read_csv(RES / "scislet_by_sample.tsv", sep="\t")
W = pd.read_csv(RES / "scislet_genomewide.tsv", sep="\t", index_col=0)
Dn = pd.read_csv(RES / "adult_beta_by_donor.tsv", sep="\t")
L = pd.read_csv(RES / "locus_selection.tsv", sep="\t", index_col=0)

# ---------------- A: schematic of the proposed knock-in (payload-P2A-GBP1: the payload and P2A go in front of the
# GBP1 coding sequence, so that GBP1 keeps its C-terminal CaaX prenylation motif)
ax = mm_axes(fig, 3, 60, 60, 44)
ax.set_xlim(0, 60)
ax.set_ylim(0, 44)
ax.axis("off")
ax.plot([2, 58], [20, 20], color=INK, lw=0.8, zorder=0)
ax.add_patch(Rectangle((9, 17.5), 12, 5, facecolor=PAL["magenta_light"], edgecolor=INK, lw=0.5, ls=(0, (2, 1.5))))
ax.add_patch(Rectangle((21, 17.5), 5, 5, facecolor=PAL["faint"], edgecolor=INK, lw=0.5, ls=(0, (2, 1.5))))
for x0, w in [(26, 3), (33, 3), (40, 3), (47, 4)]:
    ax.add_patch(Rectangle((x0, 17.5), w, 5, facecolor=PAL["blue_light"], edgecolor=INK, lw=0.5))
ax.text(15, 20, "payload", ha="center", va="center", fontsize=5.5)
ax.text(23.5, 20, "P2A", ha="center", va="center", fontsize=5.5)
ax.text(38.5, 25, gene("GBP1") + " exons", ha="center", va="bottom", fontsize=6)
ax.text(49, 15.5, "CaaX", ha="center", va="top", fontsize=5.5)
ax.text(3, 37, "Interferon", ha="left", va="center", fontsize=6.5)
ax.text(3, 32.5, "STAT1, IRF1", ha="left", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((8.5, 30.5), (7.5, 23.5), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
ax.text(11, 9, "GBP1 protein", ha="left", va="center", fontsize=6)
ax.text(11, 4, "PD-L1, IL-10, or another tolerance payload", ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((6.5, 2.6), 3, 2.8, facecolor=PAL["magenta_light"], edgecolor=INK, lw=0.4, ls=(0, (2, 1.5))))
ax.add_patch(Rectangle((6.5, 7.6), 3, 2.8, facecolor=PAL["blue_light"], edgecolor=INK, lw=0.4))
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=1.5)

# ---------------- B: SC-beta GBP1 per graft or culture
groups = [("Control graft", (S.gse == "GSE200083") & (S.infiltration == "No") & (S.n_scbeta >= 5), PAL["light"]),
          ("Attacked graft", (S.gse == "GSE200083") & (S.infiltration == "Yes") & (S.n_scbeta >= 5), PAL["magenta"]),
          ("Alone", (S.gse == "GSE200084") & (S.sample_type == "SCb"), PAL["light"]),
          ("With PBMCs", (S.gse == "GSE200084") & (S.sample_type == "SCb + PBMC"), PAL["blue"])]
ax = mm_axes(fig, 79, 68, 34, 36)
style_axes(ax)
for i, (lab, m, col) in enumerate(groups):
    v = S.loc[m, "GBP1_cpm"].to_numpy() + 1
    ax.scatter(i + jitter(len(v)), v, s=10, color=col, edgecolor=PAL["ink"], linewidth=0.3, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=0.8, zorder=4)
logaxis(ax)
ax.set_ylim(0.8, 3000)
ax.set_xlim(-0.6, 3.6)
ax.set_xticks(range(4))
ax.set_xticklabels([g[0] for g in groups], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylabel(f"SC-beta {gene('GBP1')} (CPM + 1)")
ax.axvline(1.5, color=PAL["light"], lw=0.5)
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------- C: genome-wide, median control vs median attacked graft
T = W[W.graft_tested]
ax = mm_axes(fig, 131, 68, 36, 36)
style_axes(ax)
x, y = np.log10(T.graft_ctl_median + 1), np.log10(T.graft_inf_median + 1)
ax.scatter(x, y, s=1.2, color=PAL["mid"], linewidth=0, zorder=2, rasterized=True)
hi = max(4.6, float(max(x.max(), y.max())) + 0.2)  # cover every gene (INS is the highest)
ax.plot([0, hi], [0, hi], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
for g_, col, tx, ty in [("GBP1", PAL["magenta"], 0.9, 2.35), ("PSMB9", PAL["blue"], 0.9, 3.35),
                        ("BST2", PAL["blue"], 0.9, 2.85)]:
    xx, yy = np.log10(T.loc[g_, "graft_ctl_median"] + 1), np.log10(T.loc[g_, "graft_inf_median"] + 1)
    ax.scatter([xx], [yy], s=12, color=col, edgecolor=PAL["ink"], linewidth=0.3, zorder=5 if g_ == "GBP1" else 4)
    ax.plot([xx, tx - 0.05], [yy, ty], color=PAL["ink2"], lw=0.4, zorder=3)
    ax.text(tx, ty, g_, ha="left", va="center", fontsize=6, style="italic")
ax.set_xlim(-0.1, hi)
ax.set_ylim(-0.1, hi)
ticks = list(range(int(np.floor(hi)) + 1))
ax.set_xticks(ticks)
ax.set_yticks(ticks)
ax.set_xticklabels([f"{10 ** t:,}" if t % 2 == 0 else "" for t in ticks])  # odd decades unlabeled to avoid overlap
ax.set_yticklabels([f"{10 ** t:,}" for t in ticks])
ax.set_xlabel("Control grafts, median CPM + 1")
ax.set_ylabel("Attacked grafts, median CPM + 1")
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------------- D: resting adult beta cells, per donor
E = Dn[Dn.evaluable]
dg = [("HPAP no diabetes", "No diabetes"), ("HPAP autoantibody+", "Autoantibody+"),
      ("T2D48 no diabetes", "No diabetes"), ("T2D48 prediabetes", "Prediabetes"),
      ("T2D48 type 2 diabetes", "Type 2 diabetes"), ("HPAP type 1 diabetes", "Type 1 diabetes")]
ax = mm_axes(fig, 14, 14, 50, 36)
style_axes(ax)
for i, (k, lab) in enumerate(dg):
    v = E.loc[E.group == k, "GBP1_cpm"].to_numpy()
    open_ = k == "HPAP type 1 diabetes"
    ax.scatter(i + jitter(len(v)), v, s=9, color="white" if open_ else PAL["sage"], edgecolor=PAL["ink"],
               linewidth=0.4, zorder=3)
    if len(v) > 1:
        ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=0.8, zorder=4)
ax.set_xlim(-0.6, len(dg) - 0.4)
ax.set_ylim(-0.3, max(10, E.GBP1_cpm.max() * 1.15))
ax.set_xticks(range(len(dg)))
ax.set_xticklabels([d[1] for d in dg], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylabel(f"Adult beta-cell {gene('GBP1')} (CPM)")
ax.axvline(1.5, color=PAL["light"], lw=0.5)
ax.axvline(4.5, color=PAL["light"], lw=0.5)
ax.text(0.5, ax.get_ylim()[1], "HPAP", ha="center", va="top", fontsize=6)
ax.text(3, ax.get_ylim()[1], "T2D48", ha="center", va="top", fontsize=6)
ax.text(5, ax.get_ylim()[1], "HPAP", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------- E: locus selection
ax = mm_axes(fig, 79, 14, 36, 36)
style_axes(ax)
xv = np.log10(L.adult_max_group_median + 0.01)
cols = np.where(L.passes, PAL["blue"], PAL["mid"])
ax.scatter(xv, L.log2_graft, s=8, color=cols, edgecolor=PAL["ink"], linewidth=0.25, zorder=3)
ax.axvline(np.log10(1 + 0.01), color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
for g_ in ["GBP1", "PSMB9", "BST2", "IFI27", "PLAAT4", "HLA-B"]:
    if g_ in L.index:
        xx, yy = np.log10(L.loc[g_, "adult_max_group_median"] + 0.01), L.loc[g_, "log2_graft"]
        if g_ == "GBP1":
            ax.scatter([xx], [yy], s=14, color=PAL["magenta"], edgecolor=PAL["ink"], linewidth=0.3, zorder=4)
            ax.text(xx - 0.1, yy + 0.2, g_, ha="center", va="bottom", fontsize=5.5, style="italic")
        elif g_ == "BST2":
            ax.text(xx + 0.1, yy + 0.1, g_, ha="left", va="bottom", fontsize=5.5, style="italic")
        else:
            ax.text(xx + 0.12, yy, g_, ha="left", va="center", fontsize=5.5, style="italic")
ax.set_xticks(np.log10(np.array([0, 0.1, 1, 10, 100, 1000]) + 0.01))  # same offset as the points
ax.set_xticklabels(["0", "0.1", "1", "10", "100", "1,000"])
ax.set_xlim(-2.2, 3.6)
ax.set_ylim(4.8, 9.8)
ax.set_xlabel("Resting adult beta cells, CPM")
ax.set_ylabel("Induction in attacked grafts (log2)")
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------------- F: payload dose, GBP1 vs CD274 in the same SC-beta cells
ax = mm_axes(fig, 132, 14, 35, 36)
style_axes(ax)
att = S[((S.gse == "GSE200083") & (S.infiltration == "Yes") & (S.n_scbeta >= 5))
        | ((S.gse == "GSE200084") & (S.sample_type == "SCb + PBMC"))].reset_index(drop=True)
for i, r in att.iterrows():
    col = PAL["magenta"] if r.gse == "GSE200083" else PAL["blue"]
    ax.plot([0, 1], [r.CD274_cpm, r.GBP1_cpm], color=PAL["mid"], lw=0.5, zorder=2)
    ax.scatter([0, 1], [r.CD274_cpm, r.GBP1_cpm], s=9, color=col, edgecolor=PAL["ink"], linewidth=0.3, zorder=3)
logaxis(ax)
ax.set_ylim(5, 3000)
ax.set_xlim(-0.5, 1.5)
ax.set_xticks([0, 1])
ax.set_xticklabels([gene("CD274"), gene("GBP1")])
ax.set_ylabel("SC-beta CPM under attack")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
out = A / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "gbp1-islet-switch"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
