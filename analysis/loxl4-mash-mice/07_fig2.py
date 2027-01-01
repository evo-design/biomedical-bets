"""Figure 2: which liver cells carry LOXL4 in each species, and Loxl4 across every mouse model.
Reads results/ and numbers.json; writes figures/fig2.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "loxl4-mash-mice" / "fig2.png"
C_H, C_M = PAL["blue"], PAL["magenta"]
C_HL, C_ML = PAL["blue_light"], PAL["magenta_light"]

sc = pd.read_csv(RES / "sc_lineage_summary.tsv", sep="\t")
LIN = ["cholangiocyte", "hepatocyte", "mesenchyme", "endothelial", "myeloid", "lymphoid"]
LAB = {"cholangiocyte": "Cholangiocyte", "hepatocyte": "Hepatocyte-like", "mesenchyme": "Mesenchyme",
       "endothelial": "Endothelial", "myeloid": "Myeloid", "lymphoid": "Lymphoid"}

fig = new_figure(height_mm=62)


def bars(ax, species, gname, conds, cols):
    for i, ln in enumerate(LIN):
        for j, (cond, col) in enumerate(zip(conds, cols)):
            row = sc[(sc.species == species) & (sc.lineage == ln) & (sc.cond == cond)].iloc[0]
            ax.barh(i + (j - 0.5) * 0.38, 100 * row[f"frac_{gname}"], height=0.36, color=col, edgecolor="none")
    ax.set_yticks(range(len(LIN)))
    ax.set_yticklabels([LAB[x] for x in LIN])
    ax.set_ylim(len(LIN) - 0.4, -0.6)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 7)
    ax.set_xticks([0, 2, 4, 6])


# ------------------------------------------------------------------ A: human LOXL4 by lineage
axA = mm_axes(fig, 23, 12, 24, 42)
style_axes(axA)
bars(axA, "human", "LOXL4", ["healthy", "cirrhotic"], [C_HL, C_H])
axA.set_xlabel(f"Cells with {gene('LOXL4')} (%)")
axA.legend(handles=[Patch(color=C_HL, label="Healthy"), Patch(color=C_H, label="Cirrhotic")],
           loc="lower right", bbox_to_anchor=(1.0, 0.0))
panel_letter(fig, axA, "A", dx_mm=-21)

# ------------------------------------------------------------------ B: mouse Loxl4 by lineage
axB = mm_axes(fig, 73, 12, 24, 42)
style_axes(axB)
bars(axB, "mouse", "Loxl4", ["chow", "NASH"], [C_ML, C_M])
axB.set_xlabel(f"Cells with {gene('Loxl4')} (%)")
axB.legend(handles=[Patch(color=C_ML, label="Chow"), Patch(color=C_M, label="NASH diet")],
           loc="lower right", bbox_to_anchor=(1.0, 0.0))
panel_letter(fig, axB, "B", dx_mm=-21)

# ------------------------------------------------------------------ C: fibrogenic genes in mesenchyme, both species
axC = mm_axes(fig, 107, 12, 20, 42)
style_axes(axC)
genes = ["COL1A1", "LOXL1", "LOXL2", "LOXL4"]
for k, g in enumerate(genes):
    for sp_, conds, col, dx in (("human", ["healthy", "cirrhotic"], C_H, -0.15), ("mouse", ["chow", "NASH"], C_M, 0.15)):
        gg = g if sp_ == "human" else g[0] + g[1:].lower()
        v = [100 * sc[(sc.species == sp_) & (sc.lineage == "mesenchyme") & (sc.cond == c)].iloc[0][f"frac_{gg}"]
             for c in conds]
        axC.plot([k + dx, k + dx], v, color=col, lw=0.8, zorder=2)
        axC.scatter([k + dx], [v[0]], s=7, facecolor="white", edgecolor=col, linewidth=0.6, zorder=3)
        axC.scatter([k + dx], [v[1]], s=7, color=col, edgecolor="white", linewidth=0.3, zorder=4)
axC.set_xticks(range(len(genes)))
axC.set_xticklabels([gene(g) for g in genes], rotation=45, ha="right", rotation_mode="anchor")
axC.set_xlim(-0.5, len(genes) - 0.5)
axC.set_ylim(0, 70)
axC.set_ylabel("Mesenchymal cells with RNA (%)")
axC.legend(handles=[Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=PAL["ink2"], ms=3,
                           label="Control"),
                    Line2D([], [], marker="o", ls="", color=PAL["ink2"], ms=3, label="Disease"),
                    Line2D([], [], ls="-", lw=0.8, color=C_H, label="Human"),
                    Line2D([], [], ls="-", lw=0.8, color=C_M, label="Mouse")],
           loc="upper right", bbox_to_anchor=(1.05, 1.02))
panel_letter(fig, axC, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: Loxl4 ratio to collagen in every mouse model
axD = mm_axes(fig, 138, 12, 30, 42)
style_axes(axD)
mp = pd.read_csv(RES / "mouse_panel.tsv", sep="\t")
mc = pd.read_csv(RES / "mouse_contrasts.tsv", sep="\t")
vp = pd.read_csv(RES / "vacca_panel.tsv", sep="\t")
vm = pd.read_csv(RES / "vacca_models.tsv", sep="\t")
a = mp[mp.gene == "Loxl4"][["model", "ratio_col"]].assign(src="rebuilt", sig=np.nan)
b = vp[(vp.gene == "Loxl4") & vp.model.isin(vm[vm.fibrotic].model)][["model", "ratio_col", "padj"]]
b = b.rename(columns={"padj": "sig"}).assign(src="second")
d = pd.concat([a, b]).sort_values("ratio_col").reset_index(drop=True)
d["gan"] = d.model.str.contains("GAN")
d["amln"] = d.model.str.contains("AMLN") | (d.model == "dietNASH_GSE119340")   # GSE119340 fed the AMLN diet
hp = pd.read_csv(RES / "human_panel.tsv", sep="\t")
y = np.arange(len(d))
axD.axvspan(N["h_loxl4_ratio_min"], N["h_loxl4_ratio_max"], color=PAL["blue_light"], alpha=0.5, lw=0, zorder=0)
axD.axvline(N["h_loxl4_ratio_med"], color=C_H, lw=0.7, ls=(0, (3, 2)), zorder=1)
axD.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
for i, r in d.iterrows():
    col = C_M if r.gan else (PAL["violet"] if r.amln else PAL["mid"])
    filled = r.src == "rebuilt"
    axD.plot([0, r.ratio_col], [i, i], color=col, lw=0.5, zorder=2)
    axD.scatter([r.ratio_col], [i], s=6, facecolor=col if filled else "white", edgecolor=col, linewidth=0.5, zorder=3)
axD.legend(handles=[Line2D([], [], marker="o", ls="", color=C_M, ms=3, label="GAN diet"),
                    Line2D([], [], marker="o", ls="", color=PAL["violet"], ms=3, label="AMLN diet"),
                    Line2D([], [], marker="o", ls="", color=PAL["mid"], ms=3, label="Other"),
                    Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=PAL["ink2"], ms=3,
                           label="Second set")],
           loc="upper left", bbox_to_anchor=(0.0, 1.02))
axD.set_yticks([])
axD.spines["left"].set_visible(False)
axD.set_ylim(-1, len(d))
axD.set_xlim(-2.3, 1.4)
axD.set_xticks([-2, -1, 0, 1])
axD.set_xlabel(f"{gene('Loxl4')} change relative to collagen")
panel_letter(fig, axD, "D", dx_mm=-4)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
