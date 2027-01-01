"""Figure 1: misfiled zoo names in the public Compton 2025 records, and what dropping the affected species does.

Reads only results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil

import matplotlib.patches as mp
import numpy as np
import pandas as pd

from common import FIG, HERE, RES
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save

N = json.load(open(HERE / "numbers.json"))
SP = pd.read_csv(RES / "species_misfiled.tsv", sep="\t", index_col=0)
PR = pd.read_csv(RES / "pairs.tsv", sep="\t")
NU = pd.read_csv(RES / "pgls_null.tsv", sep="\t")
C_BAD, C_OWN = PAL["magenta"], PAL["light"]

H = 96
fig = new_figure(height_mm=H)

# ---- A: the 19 species with at least 10% clearly misfiled public records ------------------------------------------
top = SP[SP.frac_clear >= 0.10].sort_values(["frac_clear", "n"], ascending=[True, True])
ax = mm_axes(fig, 38, 9, 26, 74)
y = np.arange(len(top))
ax.barh(y, top.n_clear / top.n * 100, height=0.72, color=C_BAD, lw=0)
ax.barh(y, (top.n - top.n_clear) / top.n * 100, left=top.n_clear / top.n * 100, height=0.72, color=C_OWN, lw=0)
ax.set_yticks(y)
ax.set_yticklabels([r"$\it{" + s.replace(" ", r"\ ") + "}$" for s in top.index], fontsize=5.8)
ax.tick_params(axis="y", length=0, pad=1.5)
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_xlabel("Public records (%)")
ax.set_ylim(-0.6, len(top) - 0.4)
ax.spines["left"].set_visible(False)


def main_name(sp):
    g = PR[(PR.Species == sp) & (PR["cat"] == "clear")].sort_values("n", ascending=False)
    nm = g.src_norm.iloc[0].lower()
    for w in ["american", "virginia", "matschies", "guam", "obi", "timor", "argentine", "grays", "brazilian",
              "asiatic", "colombian", "surinam"]:
        nm = nm.replace(w, {"matschies": "Matschie's", "grays": "Gray's"}.get(w, w.capitalize()))
    nm = (nm.replace("white faced", "white-faced").replace("cotton headed", "cotton-headed")
          .replace("blue streaked", "blue-streaked"))
    extra = len(g) - 1
    return nm + (f" +{extra}" if extra else "")


for i, (sp, r) in enumerate(top.iterrows()):
    ax.text(102, i, f"{int(r.n_clear)}/{int(r.n)}  {main_name(sp)}", va="center", ha="left", fontsize=5.5)
ax.text(0, len(top) + 0.2, "Filed under", fontsize=6, ha="right", va="bottom", transform=ax.transData)
ax.text(102, len(top) + 0.2, "Misfiled/all, main zoo name", fontsize=6, ha="left", va="bottom")
lx = mm_axes(fig, 38, 88, 62, 3.5)
lx.axis("off")
lx.add_patch(mp.Rectangle((0, 0.15), 0.035, 0.7, color=C_BAD, lw=0))
lx.text(0.05, 0.5, "another species' common name", va="center", fontsize=6)
lx.add_patch(mp.Rectangle((0.58, 0.15), 0.035, 0.7, color=C_OWN, lw=0))
lx.text(0.63, 0.5, "own or ambiguous name", va="center", fontsize=6)
lx.set_xlim(0, 1)
lx.set_ylim(0, 1)
panel_letter(fig, ax, "A", dx_mm=-36, dy_mm=8.5)

# ---- B: phylogenetic refits after dropping misfiled species --------------------------------------------------------
sets = [("published", "Published fit"), ("seal_only", "Ringed seal dropped"),
        ("ge50", "\u226550% misfiled dropped"), ("ge10", "\u226510% misfiled dropped"),
        ("ge10_jaguar", "\u226510% plus jaguar*")]
bx = mm_axes(fig, 134, 56, 34, 27)
for i, (k, lab) in enumerate(sets):
    pm = N["pgls"][k]["mal_gest_mass"]["p"]
    pn = N["pgls"][k]["neo_mass"]["p"]
    bx.plot([pn, pm], [i, i], color=PAL["mid2"], lw=0.6, zorder=1)
    bx.scatter([pm], [i], s=14, color=C_BAD, lw=0, zorder=3)
    bx.scatter([pn], [i], s=14, facecolor="white", edgecolor=PAL["ink"], lw=0.6, zorder=3)
bx.axvline(0.05, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
bx.set_yticks(range(len(sets)))
bx.set_yticklabels([lab for _, lab in sets], fontsize=5.8)
bx.set_ylim(len(sets) - 0.4, -0.6)
bx.set_xlim(0, 0.07)
bx.set_xticks([0, 0.02, 0.04, 0.06])
bx.set_xticklabels(["0", "0.02", "0.04", "0.06"])
bx.set_xlabel("P for the body-mass term")
bx.tick_params(axis="y", length=0, pad=1.5)
bx.spines["left"].set_visible(False)
gx = mm_axes(fig, 104, 88, 64, 3.5)
gx.axis("off")
gx.set_xlim(0, 1)
gx.set_ylim(0, 1)
gx.scatter([0.02], [0.5], s=14, color=C_BAD, lw=0)
gx.text(0.05, 0.5, "malignancy ~ gestation + mass", va="center", fontsize=5.8)
gx.scatter([0.62], [0.5], s=14, facecolor="white", edgecolor=PAL["ink"], lw=0.6)
gx.text(0.65, 0.5, "neoplasia ~ mass", va="center", fontsize=5.8)
panel_letter(fig, bx, "B", dx_mm=-31, dy_mm=8.5)

# ---- C: random-drop null for the malignancy model -----------------------------------------------------------------
cx = mm_axes(fig, 128, 9, 40, 26)
obs = N["pgls"]["ge10"]["mal_gest_mass"]["p"]
bins = np.arange(0, NU.p_mass.max() + 0.005, 0.005)
cx.hist(NU.p_mass, bins=bins, color=PAL["mid"], lw=0)
cx.axvline(obs, color=C_BAD, lw=0.9)
cx.axvline(0.05, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
cx.set_xlabel("P for the body-mass term")
cx.set_ylabel("Random drops")
xmax = max(0.105, bins[-1])
cx.set_xlim(0, xmax)
cx.set_xticks([0, 0.025, 0.05, 0.075, 0.1])
cx.set_xticklabels(["0", "0.025", "0.05", "0.075", "0.1"])
top_y = cx.get_ylim()[1]
cx.text(0.058, top_y * 0.95, f"\u226510% set dropped\nP = {obs}\n{N['null']['pct_p_ge_ge10']}% of random\ndrops reach it",
        fontsize=5.5, va="top")
panel_letter(fig, cx, "C", dx_mm=-25, dy_mm=4.5)
fig.text(109 / 171.9, 39.5 / H, f"{N['null']['draws']} drops of {N['null']['k']} random species from the malignancy model",
         fontsize=6, ha="left", va="bottom")
fig.text(113 / 171.9, 45.5 / H, "* the jaguar row has two debatable \u201cblack leopard\u201d records out of 20", fontsize=5.5, ha="left",
         va="bottom")

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
dst = HERE.parents[1] / "site" / "assets" / "figures" / HERE.name
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", dst / "fig1.png")
print("wrote", FIG / "fig1.png")
