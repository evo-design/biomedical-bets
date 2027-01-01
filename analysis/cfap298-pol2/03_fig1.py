#!/usr/bin/env python3
"""Figure 1: CFAP298 loss resembles loss of RNA polymerase II and its assembly factors in CRISPR screens and,
in an exploratory check, in K562 Perturb-seq; the RNAi screen does not agree."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

sys.path.insert(0, str(HERE))
from common import LABEL, PSEQ_SETS, SETS  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
C_ASM, C_POL, C_MED, GREY = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
SETCOL = {"POL2ASM": C_ASM, "POL2": C_POL, "MEDIATOR": C_MED}
ROWS = ["POL2ASM", "POL2", "PREFOLDIN", "MEDIATOR", "SF3B_U2", "RIBO_LARGE", "PROTEASOME", "DNAAF"]

fig = new_figure(height_mm=118)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 3, 64, 70, 50)
ax.set_xlim(0, 70)
ax.set_ylim(0, 50)
ax.axis("off")


def box(x, y, w, label, col, alpha=0.4, fs=6.2):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - 2.7), w, 5.4, boxstyle="round,pad=0,rounding_size=2.5", fc=col,
                                ec="none", alpha=alpha))
    ax.text(x, y, label, ha="center", va="center", fontsize=fs)


def arrow(x0, x1, y, dashed=False):
    ax.annotate("", xy=(x1, y), xytext=(x0, y),
                arrowprops=dict(arrowstyle="-|>", lw=0.5, color=INK, mutation_scale=5,
                                linestyle=(0, (2, 1.5)) if dashed else "-"))


ax.text(1, 47, "Known: cells with motile cilia", ha="left", va="center", fontsize=6.5)
box(9, 39, 15, "CFAP298", C_ASM)
box(27, 39, 17, "RUVBL1/2", PAL["mid"])
arrow(36.5, 46, 39)
ax.text(47.5, 39, "axonemal dyneins", ha="left", va="center", fontsize=6.2)
ax.text(1, 31.5, "primary ciliary dyskinesia when mutated", ha="left", va="center", fontsize=5.5)

ax.text(1, 21, "Proposed: dividing cells", ha="left", va="center", fontsize=6.5)
box(9, 13, 15, "CFAP298", C_ASM)
box(31.25, 13, 25.5, "RUVBL1/2, URI1, UXT,", PAL["mid"], fs=5.8)
box(31.25, 6.4, 25.5, "PDRG1, RPAP3, GPN1–3", PAL["mid"], fs=5.8)
arrow(45, 51.5, 9.7, dashed=True)
ax.text(53, 11.4, "RNA", ha="left", va="center", fontsize=6.2)
ax.text(53, 7.9, "polymerase II", ha="left", va="center", fontsize=6.2)
ax.text(31.25, 1.0, "Pol II assembly factors", ha="center", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-2.0)

# ---------------------------------------------------------------- B: K562 Perturb-seq neighbours (exploratory)
nb = pd.read_csv(RES / "pseq_neighbours.tsv", sep="\t")
# each gene at the knockdown with the most changed genes (ties broken by name), as in the set z and peer rank
g = nb.sort_values(["anderson_darling_counts", "perturbation"], ascending=[False, True]).drop_duplicates("gene")
g = g.set_index("gene")[["r", "rank"]]
ax = mm_axes(fig, 90, 72, 76, 40)
ax.plot(nb["rank"].values, nb["r"].values, color=GREY, lw=0.9, zorder=2)
for s, col, mk in [("MEDIATOR", C_MED, "o"), ("POL2", C_POL, "o"), ("POL2ASM", C_ASM, "o")]:
    m = [x for x in PSEQ_SETS[s] if x in g.index]
    ax.scatter(g.loc[m, "rank"], g.loc[m, "r"], s=11, color=col, ec="white", lw=0.4, zorder=4, label=LABEL[s])
for name, tx, ty in [("UXT", 3.2, 0.305), ("GPN3", 9.0, 0.29), ("PDRG1", 22.0, 0.275)]:
    ax.annotate(gene(name), xy=(g.loc[name, "rank"], g.loc[name, "r"]), xytext=(tx, ty), fontsize=6, ha="left",
                va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0.5, shrinkB=2.0))
ax.set_xscale("log")
ax.set_xlim(0.7, 2e4)
ax.set_ylim(-0.12, 0.33)
ax.set_xticks([1, 10, 100, 1000, 10000])
ax.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xlabel(f"Rank among {N['pseq_n_others']:,} K562 knockdowns")
ax.set_ylabel("Similarity to " + gene("CFAP298") + " knockdown (r)")
ax.legend(loc="lower left", fontsize=6, handletextpad=0.2, borderaxespad=0.6)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- C: set z in four data sets
cs = pd.read_csv(RES / "codep_sets.tsv", sep="\t")
pz = pd.read_csv(RES / "pseq_sets.tsv", sep="\t").set_index("set")
panels = [("ProjectScore", f"Project Score\nCRISPR, {N['ps_n_lines']:,} lines"),
          ("DepMap26Q1", f"DepMap 26Q1\nCRISPR, {N['dm_n_lines']:,} lines"),
          ("DEMETER2", "DEMETER2\nRNAi"), ("K562", "K562 Perturb-seq\n(exploratory)")]
y = np.arange(len(ROWS))[::-1]
x0, w, gap = 33, 23, 3.2
axes_c = []
for k, (scr, title) in enumerate(panels):
    ax = mm_axes(fig, x0 + k * (w + gap), 9, w, 44)
    if scr == "K562":
        z = pz["z"].reindex(ROWS)
    else:
        z = cs[cs["screen"] == scr].set_index("set")["z"].reindex(ROWS)
    cols = [SETCOL.get(s, GREY) for s in ROWS]
    ax.barh(y, z.values, height=0.62, color=cols, zorder=3)
    ax.axvline(0, color=INK, lw=0.5, zorder=4)
    ax.axvline(2, color=INK, lw=0.5, ls=(0, (2, 1.5)), zorder=2)
    ax.set_xlim(-4.5, 11)
    ax.set_xticks([0, 5, 10])
    ax.set_ylim(-0.6, len(ROWS) - 0.4)
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[s] for s in ROWS] if k == 0 else [])
    if k > 0:
        ax.tick_params(axis="y", length=0)
    ax.set_title(title, fontsize=6, pad=3, linespacing=1.15)
    style_axes(ax)
    axes_c.append(ax)
fig.text((x0 + 2 * (w + gap) - gap / 2) / 171.9, 2.0 / 118, "Co-dependency with each set (z against matched random sets)",
         ha="center", va="bottom", fontsize=7)
panel_letter(fig, axes_c[0], "C", dx_mm=-30, dy_mm=4.5)

# ---------------------------------------------------------------- D: peer rank (top %)
pk = pd.read_csv(RES / "peer_rank_crispr.tsv", sep="\t")
pp = pd.read_csv(RES / "pseq_peer_rank.tsv", sep="\t").set_index("set")
ax = mm_axes(fig, 142, 9, 26, 44)
mk = {"ProjectScore": ("o", "white", PAL["ink2"]), "DepMap26Q1": ("s", PAL["ink2"], PAL["ink2"]), "K562": ("D", INK, INK)}
lab = {"ProjectScore": "Project Score", "DepMap26Q1": "DepMap", "K562": "K562 (exploratory)"}
for scr in ("ProjectScore", "DepMap26Q1", "K562"):
    if scr == "K562":
        t = pp["top_pct"].reindex(ROWS)
    else:
        t = pk[pk["screen"] == scr].set_index("set")["top_pct"].reindex(ROWS)
    m, fc, ec = mk[scr]
    ax.scatter(t.values, y, marker=m, s=13 if m != "D" else 10, facecolor=fc, edgecolor=ec, lw=0.6, zorder=4,
               label=lab[scr])
for yy in y:
    ax.axhline(yy, color=PAL["faint"], lw=0.5, zorder=0)
ax.set_xscale("log")
ax.set_xlim(0.4, 150)
ax.set_xticks([1, 10, 100])
ax.set_xticklabels(["1", "10", "100"])
ax.set_ylim(-0.6, len(ROWS) - 0.4)
ax.set_yticks(y)
ax.set_yticklabels([])
ax.tick_params(axis="y", length=0)
ax.invert_xaxis()
ax.set_xlabel("Peer rank (top %)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=5.5, handletextpad=0.1, ncol=1,
          borderaxespad=0.3, labelspacing=0.15)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-6, dy_mm=4.5)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
dst = HERE.parents[1] / "site" / "assets" / "figures" / "cfap298-pol2"
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig1.png")
print("wrote fig1")
