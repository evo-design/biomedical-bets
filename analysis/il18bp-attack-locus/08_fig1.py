"""Figure 1: IL18BP is switched on inside stem-cell beta cells under immune attack and in adult beta cells by IFN-gamma.
Reads results/ only; writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/il18bp-attack-locus/."""
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import matplotlib.patches as mp
import numpy as np
import pandas as pd

from common import A, REPO, RES
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

rs = np.random.RandomState(0)
G = pd.read_csv(RES / "graft_by_class.tsv", sep="\t")
S = pd.read_csv(RES / "adult_cytokines_by_sample.tsv", sep="\t", dtype={"prep": str})

fig = new_figure(height_mm=102)
COL = {"graft_control": PAL["mid"], "graft_infiltrated": PAL["magenta"], "alone": PAL["mid"], "coculture": PAL["violet"]}

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 3, 56, 62, 42)
ax.set_xlim(0, 62)
ax.set_ylim(0, 42)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=-1.0)
y0 = 25
ax.plot([2, 60], [y0, y0], color=INK, lw=0.6)
ax.add_patch(mp.FancyBboxPatch((6, y0 - 2.2), 7, 4.4, boxstyle="square,pad=0", fc=PAL["light"], ec=INK, lw=0.5))
ax.text(9.5, y0 - 4.5, "promoter", ha="center", va="top", fontsize=6)
ax.add_patch(mp.Rectangle((17, y0 - 2.5), 15, 5, fc=PAL["magenta_light"], ec=INK, lw=0.5))
ax.text(24.5, y0, gene("IL18BP"), ha="center", va="center", fontsize=6.5)
ax.add_patch(mp.Rectangle((32, y0 - 2.5), 5, 5, fc="white", ec=INK, lw=0.5))
ax.text(34.5, y0, "2A", ha="center", va="center", fontsize=6)
ax.add_patch(mp.Rectangle((37, y0 - 2.5), 14, 5, fc="white", ec=INK, lw=0.6, ls=(0, (2, 1.5))))
ax.text(44, y0, "payload", ha="center", va="center", fontsize=6)
ax.text(2, 39.5, "IFN-γ from attacking T cells", ha="left", va="center", fontsize=6)
ax.annotate("", xy=(9.5, y0 + 2.6), xytext=(9.5, 37.5), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK,
                                                                       mutation_scale=6))
ax.text(11, 32, "IRF1, C/EBPβ", ha="left", va="center", fontsize=6)
# products
ax.annotate("", xy=(24.5, 11.5), xytext=(24.5, y0 - 3), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK,
                                                                         mutation_scale=6))
ax.annotate("", xy=(44, 11.5), xytext=(44, y0 - 3), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK,
                                                                     mutation_scale=6, ls=(0, (2, 1.5))))
ax.text(24.5, 9.5, "IL-18BP\n(IL-18 decoy)", ha="center", va="top", fontsize=6, linespacing=1.1)
ax.text(44, 9.5, "payload made\nduring attack", ha="center", va="top", fontsize=6, linespacing=1.1)

# ---------------------------------------------------------------- B: SC-beta IL18BP per sample
order = [("graft_control", "Control\ngrafts"), ("graft_infiltrated", "Attacked\ngrafts"), ("alone", "Cells\nalone"),
         ("coculture", "With\nPBMCs")]
b = G[(G.cls == "beta") & (G.n_cells > 0)]
ax = mm_axes(fig, 79, 64, 40, 33)
style_axes(ax)
for i, (grp, lab) in enumerate(order):
    v = b[b.group == grp].IL18BP_cpm.to_numpy() + 1
    x = i + rs.uniform(-0.15, 0.15, len(v))
    ax.scatter(x, v, s=11, color=COL[grp], edgecolor=INK, linewidth=0.3, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.8, 600)
ax.set_xticks(range(len(order)))
ax.set_xticklabels([l for _, l in order], fontsize=6)
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel(f"SC-beta {gene('IL18BP')} (CPM + 1)")
panel_letter(fig, ax, "B", dx_mm=-11)

# ---------------------------------------------------------------- C: fraction of SC-beta cells positive
ax = mm_axes(fig, 131, 64, 38, 33)
style_axes(ax)
for i, (grp, lab) in enumerate(order):
    v = 100 * b[b.group == grp].IL18BP_pos.to_numpy()
    x = i + rs.uniform(-0.15, 0.15, len(v))
    ax.scatter(x, v, s=11, color=COL[grp], edgecolor=INK, linewidth=0.3, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=0.8, zorder=4)
ax.set_ylim(0, 100)
ax.set_xticks(range(len(order)))
ax.set_xticklabels([l for _, l in order], fontsize=6)
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel(f"SC-beta cells with {gene('IL18BP')} (%)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: per class in attacked grafts
inf = G[G.group == "graft_infiltrated"]
grafts = inf[(inf.cls == "beta") & (inf.n_cells > 0)].sort_values("gsm").gsm.tolist()
classes = [("beta", "SC-beta"), ("beta_clean", "Clean\nSC-beta"), ("endocrine_other", "Other\nendocrine"),
           ("immune", "Immune"), ("ambient", "Ambient\nexpected")]
ax = mm_axes(fig, 14, 17, 52, 31)
style_axes(ax)
ccol = {"beta": PAL["magenta"], "beta_clean": PAL["magenta_light"], "endocrine_other": PAL["lavender"],
        "immune": PAL["blue_light"], "ambient": "white"}
for i, (cl, lab) in enumerate(classes):
    if cl == "ambient":
        v = inf[(inf.cls == "beta") & inf.gsm.isin(grafts)].sort_values("gsm").IL18BP_ambient_expected_cpm.to_numpy()
    else:
        v = inf[(inf.cls == cl) & inf.gsm.isin(grafts)].sort_values("gsm").IL18BP_cpm.to_numpy()
    x = i + np.linspace(-0.18, 0.18, len(v))
    ax.scatter(x, v + 0.01, s=11, color=ccol[cl], edgecolor=INK, linewidth=0.3, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [np.median(v) + 0.01] * 2, color=INK, lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.008, 300)
ax.set_xticks(range(len(classes)))
ax.set_xticklabels([l for _, l in classes], fontsize=6)
ax.set_xlim(-0.6, len(classes) - 0.4)
ax.set_ylabel(f"{gene('IL18BP')} (CPM + 0.01)")
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: share of IL18BP UMIs by class, per attacked graft
ax = mm_axes(fig, 80, 17, 36, 31)
style_axes(ax)
sh = inf[inf.cls.isin(["beta", "endocrine_other", "immune", "stromal", "other"])].pivot(
    index="gsm", columns="cls", values="IL18BP_share_of_sample").fillna(0)
sh = sh.loc[sh["immune"].sort_values().index]
parts = [("beta", PAL["magenta"], "SC-beta"), ("endocrine_other", PAL["lavender"], "Other endocrine"),
         ("immune", PAL["blue_light"], "Immune"), ("other", PAL["light"], "Other")]
sh["other"] = sh["other"] + sh.get("stromal", 0)
left = np.zeros(len(sh))
yy = np.arange(len(sh))[::-1]
for cl, colr, lab in parts:
    ax.barh(yy, 100 * sh[cl].to_numpy(), left=left, color=colr, edgecolor=INK, linewidth=0.3, height=0.7, label=lab)
    left += 100 * sh[cl].to_numpy()
ax.set_yticks(yy)
ax.set_yticklabels([f"Graft {k + 1}" for k in range(len(sh))], fontsize=6)
ax.set_xlim(0, 100)
ax.set_xlabel(f"Share of {gene('IL18BP')} reads (%)")
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.legend(loc="upper center", bbox_to_anchor=(0.42, -0.24), ncol=2, fontsize=6, handlelength=0.8, columnspacing=0.8)
panel_letter(fig, ax, "E", dx_mm=-12)

# ---------------------------------------------------------------- F: adult beta cells, GSE251730
arms = [("untreated", "None"), ("6hr_IL-1b", "IL-1β\n6 h"), ("6hr_IFN-g", "IFN-γ\n6 h"),
        ("6hr_IL-1b+IFN-g", "Both\n6 h"), ("18hr_IL-1b", "IL-1β\n18 h"), ("18hr_IL-1b+IFN-g", "Both\n18 h")]
acol = {"untreated": PAL["mid"], "6hr_IL-1b": PAL["blue_light"], "18hr_IL-1b": PAL["blue_light"],
        "6hr_IFN-g": PAL["magenta"], "6hr_IL-1b+IFN-g": PAL["magenta"], "18hr_IL-1b+IFN-g": PAL["magenta"]}
bb = S[S.cls == "beta"]
ax = mm_axes(fig, 131, 17, 38, 31)
style_axes(ax)
for i, (arm, lab) in enumerate(arms):
    r = bb[bb.arm == arm].sort_values("prep")
    v = r.IL18BP_cpm.to_numpy() + 1
    ax.scatter(i + 0.12 * (r.prep.astype(int).to_numpy() - 2), v, s=11, color=acol[arm], edgecolor=INK, linewidth=0.3, zorder=3)
ax.set_yscale("log")
ax.set_ylim(1, 400)
ax.set_xticks(range(len(arms)))
ax.set_xticklabels([l for _, l in arms], fontsize=5.5)
ax.set_xlim(-0.5, len(arms) - 0.5)
ax.set_ylabel(f"Adult beta {gene('IL18BP')} (CPM + 1)")
panel_letter(fig, ax, "F", dx_mm=-10)

audit_text(fig)
out = A / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "il18bp-attack-locus"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
