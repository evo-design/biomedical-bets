"""Figure 2: hamsters, whose eggs were used in the antibody block, lack an FCRL3 gene (reads results/ only)."""
import shutil
import sys

import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator

from common import FIG, HERE, RES, SITE

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import MM, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

fig = new_figure(height_mm=74)
Y0, H = 9, 58
W, HH = fig.get_size_inches() / MM

# A: Ensembl Compara orthologues of human FCRL3 and FCRL5 in rodents
sp = pd.read_csv(RES / "ensembl_rodents.tsv", sep="\t").set_index("species")
rows = [("cavia_porcellus", "Guinea pig"), ("chinchilla_lanigera", "Chinchilla"), ("sciurus_vulgaris", "Red squirrel"),
        ("mus_musculus", "Mouse"), ("rattus_norvegicus", "Rat"), ("mesocricetus_auratus", "Golden hamster"),
        ("cricetulus_griseus_picr", "Chinese hamster"), ("microtus_ochrogaster", "Prairie vole"),
        ("peromyscus_maniculatus_bairdii", "Deer mouse")]
ax = mm_axes(fig, 30, Y0 + 14, 9, H - 22)
for i, (k, lab) in enumerate(rows):
    y = len(rows) - i
    for j, g in enumerate(["FCRL3", "FCRL5"]):
        col = PAL["magenta"] if g == "FCRL3" else PAL["blue"]
        on = bool(sp.loc[k, g])
        ax.scatter(j, y, s=16, facecolor=col if on else "white", edgecolor=col, lw=0.7, zorder=3)
    ax.text(-0.75, y, lab, ha="right", va="center", fontsize=5.5)
ax.axhline(6.5, xmin=-3.0, xmax=1, color=PAL["light"], lw=0.5, clip_on=False)
ax.text(-5.3, 8, "Other\nrodents", rotation=90, ha="center", va="center", fontsize=5.5)
ax.text(-5.3, 3.5, "Mouse-like\nrodents", rotation=90, ha="center", va="center", fontsize=5.5)
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(0.4, len(rows) + 0.6)
ax.set_xticks([0, 1])
ax.set_xticklabels(["FCRL3", "FCRL5"], rotation=90, fontsize=5.5)
ax.xaxis.set_ticks_position("top")
ax.tick_params(length=0, pad=2)
ax.set_yticks([])
for s_ in ax.spines.values():
    s_.set_visible(False)
fig.text(2 / W, (Y0 + H + 2) / HH, "A", fontsize=9, fontweight="bold", ha="left", va="bottom")

# B: maximum-likelihood tree of FCRL proteins
NAME = {"Hsa": "Human", "Mmu": "Mouse", "Cpo": "Guinea pig", "Itr": "Ground squirrel", "Mau": "Golden hamster",
        "Cgr": "Chinese hamster"}
full = Phylo.read(RES / "fcrl_tree.nwk", "newick")
tree = next(c for c in full.find_clades() if len(c.get_terminals()) == 19)  # everything but the outgroup, FCRL6
tree = Phylo.BaseTree.Tree(root=tree)
tips = tree.get_terminals()
depth = tree.depths()
d0 = depth[tree.root]
depth = {k: v - d0 for k, v in depth.items()}
ypos = {t: i for i, t in enumerate(reversed(tips))}


def y_of(c):
    if c.is_terminal():
        return ypos[c]
    ys = [y_of(k) for k in c.clades]
    ypos[c] = (min(ys) + max(ys)) / 2
    return ypos[c]


y_of(tree.root)
ax = mm_axes(fig, 50, Y0 + 2, 34, H - 2)
hamster = {"Mau_LOC101842634", "Cgr_LOC100760293"}
for c in tree.find_clades(order="preorder"):
    x0 = depth[c]
    for k in c.clades:
        col = PAL["magenta"] if (k.is_terminal() and k.name in hamster) else PAL["ink2"]
        ax.plot([x0, x0], [ypos[c], ypos[k]], color=PAL["ink2"], lw=0.6)
        ax.plot([x0, depth[k]], [ypos[k], ypos[k]], color=col, lw=0.6 if col == PAL["ink2"] else 1.0)
        if not k.is_terminal() and k.confidence is not None and k.confidence >= 90 :
            ax.text(depth[k] - 0.02, ypos[k] + 0.25, f"{int(k.confidence)}", ha="right", va="bottom", fontsize=5)
for t in tips:
    sp_, nm = t.name.split("_", 1)
    nm = nm if nm.startswith("LOC") else nm.upper() if sp_ in ("Hsa", "Cpo", "Itr") else nm
    ax.text(depth[t] + 0.03, ypos[t], f"{NAME[sp_]} {nm}", va="center", fontsize=5.5)
ax.set_ylim(-0.8, len(tips) - 0.2)
ax.set_xlim(-0.05, max(depth.values()) + 0.05)
ax.plot([0.0, 0.2], [-0.6, -0.6], color=PAL["ink"], lw=0.6)
ax.text(0.1, -0.9, "0.2 substitutions per site", ha="center", va="top", fontsize=5)
ax.axis("off")
fig.text(46 / W, (Y0 + H + 2) / HH, "B", fontsize=9, fontweight="bold", ha="left", va="bottom")

# C: golden hamster GV oocytes (CPM)
ho = pd.read_csv(RES / "hamster_oocytes.tsv", sep="\t").set_index("human_gene")
order = [("ZP2", "Zp2"), ("ZP3", "Zp3"), ("IZUMO1R", "Izumo1r"), ("FCGR2B", "Fcgr2b"), ("FCRL5", "Fcrl5"),
         ("FCGR3A", "Fcgr4"), ("FCRL1", "Fcrl1"), ("FCGRT", "Fcgrt")]
ax = mm_axes(fig, 141, Y0 + 37, 26, H - 37)
style_axes(ax)
for i, (k, lab) in enumerate(order):
    v = ho.loc[k, "mean_cpm"]
    col = PAL["blue"] if k in ("ZP2", "ZP3", "IZUMO1R") else PAL["magenta"] if k == "FCRL5" else PAL["mid"]
    ax.barh(len(order) - i, v + 0.01, left=0, color=col, height=0.7)
ax.set_xscale("log")
ax.set_xlim(0.01, 5000)
ax.set_xticks([0.01, 1, 100])
ax.set_xticklabels(["0", "1", "100"])
ax.xaxis.set_minor_locator(NullLocator())
ax.set_yticks(range(len(order), 0, -1))
ax.set_yticklabels([gene(x) + (" (Juno)" if x == "Izumo1r" else "") for _, x in order], fontsize=5.5)
ax.set_xlabel("Hamster oocytes (CPM)")
panel_letter(fig, ax, "C", dx_mm=-20, dy_mm=1.5)

# D: identity of the antibody's immunogen (human FCRL3 residues 14-569) to other proteins
im = pd.read_csv(RES / "immunogen_identity.tsv", sep="\t")
im = im[im.protein.isin(["FCRL5", "FCRL2", "FCRL1", "FCGR1A", "FCGR2A", "FCGR3A", "LOC101842634", "Fcrl6"])]
im = im.sort_values("immunogen_identity_pct", ascending=True)
ax = mm_axes(fig, 141, Y0, 26, 24)
style_axes(ax)
for i, r in enumerate(im.itertuples()):
    col = PAL["magenta"] if r.species == "golden hamster" else PAL["blue"]
    ax.barh(i, r.immunogen_identity_pct, color=col, height=0.7)
    ax.scatter(r.max_domain_pct, i, s=6, color=PAL["ink"], lw=0, zorder=3)
labels = [("Human " if r.species == "human" else "Hamster ") + r.protein for r in im.itertuples()]
ax.set_yticks(range(len(im)))
ax.set_yticklabels(labels, fontsize=5)
ax.set_xlim(0, 100)
ax.set_xlabel("Identity to the immunogen (%)")
ax.legend(handles=[Patch(color=PAL["ink2"], label="Overall"),
                   Line2D([], [], ls="", marker="o", ms=2.5, mew=0, color=PAL["ink"], label="Best domain")],
          loc="lower right", fontsize=5, frameon=False, handlelength=1.0, borderaxespad=0.2)
panel_letter(fig, ax, "D", dx_mm=-20, dy_mm=1.5)

FIG.mkdir(exist_ok=True)
audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("wrote figures/fig2")
