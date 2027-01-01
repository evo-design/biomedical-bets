"""Figure 1: CFD in human and mouse fibroblasts (atlases, same-study pairs, bulk organs, other human tissues).

Reads results/*.tsv only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/factor-d-fibroblasts/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import figstyle as fs  # noqa: E402
from common import AN, REPO, RES, SLUG  # noqa: E402

HUM, MOU, CTL = fs.PAL["magenta"], fs.PAL["blue"], fs.PAL["sage"]
G = pd.read_csv(RES / "atlas_fibroblast_groups.tsv", sep="\t")
P = pd.read_csv(RES / "pairs.tsv", sep="\t").set_index("key")
D = pd.read_csv(RES / "pairs_by_donor.tsv", sep="\t")
B = pd.read_csv(RES / "bulk_cfd_samples.tsv", sep="\t")

fig = fs.new_figure(108)

# ------------------------------------------------------------------ A: organs, Tabula Sapiens vs mouse datasets
ax = fs.mm_axes(fig, 12, 65, 104, 38)
fs.style_axes(ax, grid=True)
organs = ["heart", "lung", "skeletal muscle", "skin", "prostate", "trachea", "mammary gland"]
labels = ["Heart", "Lung", "Skeletal\nmuscle", "Skin", "Prostate", "Trachea", "Mammary\ngland", "Fat\n(control)"]
rng = np.random.default_rng(0)
MARK = {"ts": "o", "tms10x": "o", "tmsss2": "s", "other": "D"}
for i, org in enumerate(organs + ["adipose (control)"]):
    h = G[(G.atlas == "ts") & (G.organ == org)]
    m = G[(G.atlas != "ts") & (G.organ == org)]
    for _, row in h.iterrows():
        ax.scatter(i - 0.17 + rng.uniform(-0.06, 0.06), 100 * row.fraction, s=13, marker="o", color=HUM,
                   edgecolor="white", lw=0.3, zorder=3)
    for _, row in m.iterrows():
        col = CTL if org == "adipose (control)" else MOU
        ax.scatter(i + 0.17 + rng.uniform(-0.06, 0.06), 100 * row.fraction, s=13, marker=MARK[row.atlas], color=col,
                   edgecolor="white", lw=0.3, zorder=3)
# studies outside the two atlases
extra = [("prostate", "prostate_human", HUM, -0.17), ("prostate", "prostate_mouse", MOU, 0.17),
         ("skeletal muscle", "muscle_human", HUM, -0.17), ("skeletal muscle", "muscle_mouse", MOU, 0.17),
         ("skin", "skin_mouse", MOU, 0.17), ("heart", "heart_mouse_mi_study", MOU, 0.17),
         ("heart", "heart_human_cells", HUM, -0.17), ("heart", "heart_human_nuclei", HUM, -0.17)]
for org, key, col, dx in extra:
    i = organs.index(org)
    ax.scatter(i + dx + 0.09, 100 * P.at[key, "fraction"], s=13, marker="D", color=col, edgecolor="white", lw=0.3,
               zorder=3)
ax.set_xticks(range(len(labels)))
ax.set_xticklabels(labels)
ax.set_xlim(-0.6, len(labels) - 0.4)
ax.set_ylim(-4, 104)
ax.set_ylabel(f"Fibroblasts with {fs.gene('CFD')} (%)")
ax.tick_params(axis="x", length=0)
hs = [ax.scatter([], [], s=13, marker="o", color=HUM), ax.scatter([], [], s=13, marker="o", color=MOU),
      ax.scatter([], [], s=13, marker="s", color=MOU), ax.scatter([], [], s=13, marker="D", color=fs.PAL["ink2"])]
ax.legend(hs, ["Human, Tabula Sapiens", "Mouse, Tabula Muris Senis (droplet)", "Mouse, Tabula Muris Senis (plate)",
               "Other studies"], loc="center left", bbox_to_anchor=(0.005, 0.37), ncol=1, fontsize=5.5)
fs.panel_letter(fig, ax, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: same-study pairs with donors
ax = fs.mm_axes(fig, 132, 65, 37, 38)
fs.style_axes(ax, grid=True)
bars = [("prostate_human", 0, HUM), ("prostate_mouse", 1, MOU), ("muscle_human", 2.6, HUM), ("muscle_mouse", 3.6, MOU),
        ("muscle_mouse_adipocyte", 4.6, CTL)]
for key, x, col in bars:
    ax.bar(x, 100 * P.at[key, "fraction"], width=0.75, color=col, alpha=0.55, zorder=2, lw=0)
    d = D[(D.key == key) & (D.n_cells >= 20)]
    ax.scatter(x + rng.uniform(-0.18, 0.18, len(d)), 100 * d.fraction, s=4, color=fs.INK, lw=0, zorder=3)
ax.set_xticks([0, 1, 2.6, 3.6, 4.6])
ax.set_xticklabels(["Human", "Mouse", "Human", "Mouse", "Mouse\nadipocytes"], rotation=90)
ax.tick_params(axis="x", length=0)
ax.set_ylim(0, 104)
ax.set_xlim(-0.6, 5.2)
ax.set_ylabel(f"Cells with {fs.gene('CFD')} (%)")
ax.text(0.5, 106, "Prostate", ha="center", va="bottom", fontsize=6)
ax.text(3.6, 106, "Skeletal muscle", ha="center", va="bottom", fontsize=6)
fs.panel_letter(fig, ax, "B", dx_mm=-10)

# ------------------------------------------------------------------ C: bulk organs
ax = fs.mm_axes(fig, 12, 18, 62, 33)
fs.style_axes(ax, grid=True)
sp_order = ["human", "macaque", "rat", "mouse"]
cols = {"human": HUM, "macaque": fs.PAL["violet_mid"], "rat": fs.PAL["dusty"], "mouse": MOU}
xt, xl = [], []
for j, organ in enumerate(["heart", "kidney"]):
    for k, sp in enumerate(sp_order):
        s = B[(B.organ == organ) & (B.species == sp)]
        x = j * 5 + k
        if len(s) == 0:
            ax.text(x, 0.12, "n/a", ha="center", va="bottom", fontsize=5.5)
        else:
            y = np.maximum(s.rpkm.values, 0.1)
            ax.scatter(x + rng.uniform(-0.15, 0.15, len(y)), y, s=7, color=cols[sp], lw=0, zorder=3)
            ax.plot([x - 0.3, x + 0.3], [np.median(s.rpkm)] * 2, color=fs.INK, lw=0.8, zorder=4)
        xt.append(x)
        xl.append(sp.capitalize())
ax.set_yscale("log")
ax.set_ylim(0.1, 2000)
ax.set_xticks(xt)
ax.set_xticklabels(xl, rotation=90)
ax.tick_params(axis="x", length=0)
ax.set_ylabel(f"{fs.gene('CFD')} in bulk tissue (RPKM)")
ax.text(1.5, 2300, "Adult heart", ha="center", va="bottom", fontsize=6)
ax.text(6.5, 2300, "Adult kidney", ha="center", va="bottom", fontsize=6)
fs.panel_letter(fig, ax, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: other human tissues
ax = fs.mm_axes(fig, 88, 18, 81, 33)
fs.style_axes(ax, grid=True)
ts = G[(G.atlas == "ts") & (G.organ.isna() | (G.organ == "bladder"))].copy()  # tissues not in A
order = ts.groupby("tissue").fraction.max().sort_values().index.tolist()
for i, t in enumerate(order):
    s = ts[ts.tissue == t]
    ax.scatter([i] * len(s), 100 * s.fraction, s=9, color=HUM, edgecolor="white", lw=0.3, zorder=3)
ax.set_xticks(range(len(order)))
SHORT = {"bladder organ": "Bladder", "anterior part of tongue": "Tongue, front",
         "posterior part of tongue": "Tongue, back",
         "subcutaneous adipose tissue": "Subcutaneous fat", "adipose tissue": "Fat"}
ax.set_xticklabels([SHORT.get(t, t[0].upper() + t[1:]) for t in order], rotation=90, fontsize=5.5)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.7, len(order) - 0.3)
ax.set_ylim(-4, 104)
ax.set_ylabel(f"Fibroblasts with {fs.gene('CFD')} (%)")
fs.panel_letter(fig, ax, "D", dx_mm=-10)

fs.audit_text(fig)
out = AN / "figures" / "fig1"
fs.save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
