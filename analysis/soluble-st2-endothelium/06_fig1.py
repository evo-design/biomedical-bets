"""Figure 1: human lung capillary and glomerular endothelial cells carry IL1RL1 RNA; the same mouse cells do not."""
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mp
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, REPO, RES, SLUG  # noqa: E402

HUM, MOU = PAL["magenta"], PAL["blue"]
key = pd.read_csv(RES / "sc_key.tsv", sep="\t")
ds = pd.read_csv(RES / "sc_datasets.tsv", sep="\t")
mast = pd.read_csv(RES / "sc_mast_mouse.tsv", sep="\t")

fig = new_figure(height_mm=66)

# (A) schematic of IL1RL1 isoforms
ax = mm_axes(fig, 6, 6, 52, 52)
ax.set_xlim(0, 50)
ax.set_ylim(0, 52)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-5, dy_mm=0.5)
ax.text(0, 49, gene("IL1RL1"), fontsize=7, va="center")
shared = [(1, 3), (5, 3), (9, 3), (13, 3), (17, 3), (21, 3), (25, 3), (29, 3)]
for y0, label in [(38, "soluble ST2"), (22, "ST2L")]:
    ax.plot([1, 33 if y0 == 38 else 47], [y0 + 1.5, y0 + 1.5], color=PAL["ink2"], lw=0.5, zorder=1)
    for x, w in shared:
        ax.add_patch(mp.Rectangle((x, y0), w, 3, fc=PAL["mid"], ec="none", zorder=2))
    if y0 == 38:
        ax.add_patch(mp.Rectangle((33, y0), 3.5, 3, fc=HUM, ec="none", zorder=2))
        ax.text(1, y0 + 5, "soluble ST2: secreted decoy", fontsize=6, va="bottom")
    else:
        for x, w, c in [(35, 2.5, PAL["violet_mid"]), (39, 2.5, PAL["violet_mid"]), (43, 4, PAL["violet_mid"])]:
            ax.add_patch(mp.Rectangle((x, y0), w, 3, fc=c, ec="none", zorder=2))
        ax.text(1, y0 + 5, "ST2L: membrane receptor", fontsize=6, va="bottom")
        ax.annotate("", xy=(35.2, y0 + 3.4), xytext=(31.8, y0 + 3.4),
                    arrowprops=dict(arrowstyle="-", color=PAL["ink"], lw=0.5, connectionstyle="arc3,rad=-0.6"))
        ax.text(30.5, y0 + 5.6, "ST2L-only junction", fontsize=5.5, ha="left", va="bottom")
        ax.text(47, y0 - 1.2, "membrane and signaling exons", fontsize=5.5, ha="right", va="top")
ax.text(1, 36.8, "shared exons", fontsize=5.5, va="top")
# lung capillary cartoon: human vs mouse
for x0, lab, has in [(2, "human aerocyte", True), (27, "mouse aerocyte", False)]:
    ax.add_patch(mp.FancyBboxPatch((x0, 4), 19, 7, boxstyle="round,pad=0.3,rounding_size=3", fc=PAL["faint"],
                                   ec=PAL["mid"], lw=0.5))
    ax.text(x0 + 9.5, 1.2, lab, fontsize=6, ha="center", va="top")
    if has:
        for dx, dy in [(4, 13.5), (8, 15), (12, 13), (16, 14.8), (6.5, 17), (13.5, 17.3)]:
            ax.add_patch(mp.Circle((x0 + dx, dy), 0.7, fc=HUM, ec="none"))
ax.text(25, 7.5, "vs", fontsize=6, ha="center", va="center")

# (B) share of IL1RL1+ cells, human vs mouse, by cell type
ax = mm_axes(fig, 84, 9, 38, 49)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-17)
rows = [("CL:4028003", "Aerocyte"), ("CL:4028002", "General capillary"), ("CL:0002188", "Glomerular\nendothelium"),
        ("CL:0000097", "Mast cell\n(control)")]
for i, (cl, lab) in enumerate(rows):
    y = len(rows) - 1 - i
    h = key[(key.cl == cl) & (key.species == "human")].iloc[0]
    if cl == "CL:0000097":
        mfrac = mast.positive.sum() / mast.cells.sum()
    else:
        mfrac = key[(key.cl == cl) & (key.species == "mouse")].iloc[0].frac
    ax.barh(y + 0.19, 100 * h.frac, height=0.36, color=HUM, lw=0)
    ax.barh(y - 0.19, 100 * mfrac, height=0.36, color=MOU, lw=0)
    ax.text(100 * mfrac + 1.5, y - 0.19, f"{100 * mfrac:.1f}%" if mfrac < 0.05 else "", fontsize=5.5, va="center")
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([lab for _, lab in rows][::-1])
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 100)
ax.set_xlabel(f"Cells with {gene('IL1RL1')} reads (%)")
ax.legend(handles=[mp.Patch(color=HUM, label="Human"), mp.Patch(color=MOU, label="Mouse")], loc="lower right",
          bbox_to_anchor=(1.02, 0.2))

# (C) single datasets
ax = mm_axes(fig, 151, 9, 19, 49)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-29)
items = [
    ("human", "LungMAP CellRef", "alveolar capillary type 2 endothelial cell", "Lung aCap, CellRef"),
    ("human", "LungMAP CellRef", "alveolar capillary type 1 endothelial cell", "Lung gCap, CellRef"),
    ("human", "Tabula Sapiens", "capillary endothelial cell", "Lung capillary, TS"),
    ("human", "Human Lung Cell Atlas (surgical, 10x)", "capillary endothelial cell", "Lung capillary, HLCA"),
    ("human", "Human Lung Cell Atlas (surgical, 10x)", "endothelial cell, generic label only", "Lung aCap, HLCA"),
    ("human", "Mature kidney (deceased donors)", "glomerular endothelial cell", "Kidney GEC, deceased"),
    ("human", "Normal adult kidney", "endothelial cell", "Kidney EC, normal"),
    ("human", "Adult human kidney v1.5", "endothelial cell", "Kidney EC, adult v1.5"),
    ("human", "Living donor kidney", "kidney capillary endothelial cell", "Kidney EC, living donor"),
    ("mouse", "Murine lung development", "capillary endothelial cell", "Lung capillary"),
    ("mouse", "Healthy mouse kidney", "glomerular endothelial cell", "Kidney GEC"),
]
for i, (sp, dname, ct, lab) in enumerate(items):
    r = ds[(ds.dataset == dname) & (ds.cell_type == ct)].iloc[0]
    y = len(items) - 1 - i
    ax.plot([0, 100 * r.frac], [y, y], color=PAL["light"], lw=0.6, zorder=1)
    ax.scatter(100 * r.frac, y, s=10, color=HUM if sp == "human" else MOU, lw=0, zorder=2)
ax.set_yticks(range(len(items)))
ax.set_yticklabels([it[3] for it in items][::-1], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-3, 100)
ax.set_ylim(-0.6, len(items) - 0.4)
ax.axhline(1.5, color=PAL["mid"], lw=0.4, ls=(0, (2, 2)))
ax.set_xlabel("Cells with reads (%)")

audit_text(fig)
out = AN / "figures" / "fig1"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", dst / "fig1.png")
