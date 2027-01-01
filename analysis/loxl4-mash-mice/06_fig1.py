"""Figure 1: human LOXL4 rises with collagen in MASH livers, mouse Loxl4 does not, and the gap is rare genome-wide.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "loxl4-mash-mice" / "fig1.png"
C_H, C_M, C_V = PAL["blue"], PAL["magenta"], PAL["magenta_light"]

PRIMARY = [("GSE135251", "A_NASH_vs_ctrlNAFL"), ("GSE126848", "A_NASH_vs_healthyObese"),
           ("GSE130970", "A_NAS4orF2_vs_NAS2F0"), ("GSE167523", "A_NASH_vs_NAFL"),
           ("GSE48452", "A_NASH_vs_ctrlObese"), ("GSE193066", "B_F2plus_vs_F01"),
           ("GSE162694", "A_F2plus_vs_normal"), ("GSE213621", "A_F34_vs_control"),
           ("GSE49541", "B_advanced_vs_mild")]
hc = pd.read_csv(RES / "human_contrasts.tsv", sep="\t")
hp = pd.read_csv(RES / "human_panel.tsv", sep="\t")
mc = pd.read_csv(RES / "mouse_contrasts.tsv", sep="\t")
mp = pd.read_csv(RES / "mouse_panel.tsv", sep="\t")
vp = pd.read_csv(RES / "vacca_panel.tsv", sep="\t")
vm = pd.read_csv(RES / "vacca_models.tsv", sep="\t")
key = pd.DataFrame(PRIMARY, columns=["cohort", "contrast"])
hpp = hp.merge(key, on=["cohort", "contrast"])
hcp = hc.merge(key, on=["cohort", "contrast"])

fig = new_figure(height_mm=62)
rng = np.random.default_rng(1)

# ------------------------------------------------------------------ A: LOX family, ratio to collagen
axA = mm_axes(fig, 13, 12, 33, 42)
style_axes(axA)
fam = ["LOXL4", "LOXL1", "LOXL2", "LOX", "LOXL3"]
for i, g in enumerate(fam):
    hv = hpp[hpp.gene == g].ratio_col.dropna().values
    mv = mp[mp.gene == g[0] + g[1:].lower()].ratio_col.dropna().values
    for vals, dx, col in ((hv, -0.18, C_H), (mv, 0.18, C_M)):
        x = i + dx + rng.uniform(-0.07, 0.07, len(vals))
        axA.scatter(x, vals, s=5, color=col, edgecolor="white", linewidth=0.25, zorder=3)
        axA.plot([i + dx - 0.13, i + dx + 0.13], [np.median(vals)] * 2, color=PAL["ink"], lw=0.8, zorder=4)
axA.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
axA.set_xticks(range(len(fam)))
axA.set_xticklabels([gene(g) for g in fam], rotation=45, ha="right", rotation_mode="anchor")
axA.set_xlim(-0.6, len(fam) - 0.4)
axA.set_ylim(-0.9, 1.45)
axA.set_ylabel("Change relative to collagen")
axA.legend(handles=[Line2D([], [], marker="o", ls="", color=C_H, ms=3, label="Human cohorts"),
                    Line2D([], [], marker="o", ls="", color=C_M, ms=3, label="Mouse models")],
           loc="upper right", bbox_to_anchor=(1.0, 1.02), ncol=1)
panel_letter(fig, axA, "A", dx_mm=-11)

# ------------------------------------------------------------------ B: LOXL4 change against collagen change
axB = mm_axes(fig, 57, 12, 33, 42)
style_axes(axB)
hl = hpp[hpp.gene == "LOXL4"].merge(hcp[["cohort", "contrast", "collagen_lfc"]], on=["cohort", "contrast"])
ml = mp[mp.gene == "Loxl4"].merge(mc[["model", "collagen_lfc"]], on="model")
vl = vp[vp.gene == "Loxl4"].merge(vm, on="model")
vl = vl[vl.fibrotic]
x = np.linspace(0, 5.8, 10)
axB.plot(x, N["h_loxl4_ratio_med"] * x, color=C_H, lw=0.6, ls=(0, (3, 2)), zorder=1)
axB.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
axB.scatter(vl.collagen_lfc, vl.lfc, s=7, facecolor="white", edgecolor=C_M, linewidth=0.5, zorder=2)
axB.scatter(ml.collagen_lfc, ml.lfc, s=10, color=C_M, edgecolor="white", linewidth=0.3, zorder=3)
axB.scatter(hl.collagen_lfc, hl.lfc, s=10, color=C_H, edgecolor="white", linewidth=0.3, zorder=4)
for mdl, off in (("GAN1_GSE301751", (8, -12)), ("GAN2_GSE310507", (-10, -12))):
    r = ml[ml.model == mdl].iloc[0]
    axB.annotate("GAN", (r.collagen_lfc, r.lfc), xytext=off, textcoords="offset points", fontsize=5.5,
                 ha="center", va="top", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
axB.set_xlim(0, 5.8)
axB.set_ylim(-2.9, 2.4)
axB.set_xlabel("Collagen log$_2$ fold change")
axB.set_ylabel(f"{gene('LOXL4')} log$_2$ fold change")
axB.legend(handles=[Line2D([], [], marker="o", ls="", color=C_H, ms=3, label="Human"),
                    Line2D([], [], marker="o", ls="", color=C_M, ms=3, label="Mouse"),
                    Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=C_M, ms=3,
                           label="Mouse, second set")],
           loc="lower right", bbox_to_anchor=(1.02, 0.0), ncol=1)
panel_letter(fig, axB, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: every ortholog, slope on collagen
axC = mm_axes(fig, 102, 12, 28, 42)
style_axes(axC)
S = pd.read_csv(RES / "ortholog_summary.tsv.gz", sep="\t", index_col=0)
bg = pd.read_csv(RES / "background_gaps.tsv.gz", sep="\t", index_col=0)
S = S.loc[bg.index]
axC.scatter(S.H_slope_med, S.M_slope_med, s=0.6, color=PAL["mid"], linewidth=0, rasterized=True, zorder=1)
lim = (-1.0, 1.6)
axC.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=2)
for g, col, xy in (("LOXL1", PAL["violet_mid"], (-0.25, 1.25)), ("LOXL2", PAL["violet_mid"], (-0.25, 1.0)),
                   ("LOXL4", C_M, (0.75, -0.45))):
    r = S.loc[g]
    axC.scatter([r.H_slope_med], [r.M_slope_med], s=12 if g == "LOXL4" else 7, color=col, edgecolor="white",
                linewidth=0.3, zorder=4)
    axC.annotate(gene(g), (r.H_slope_med, r.M_slope_med), xytext=xy, textcoords="data", fontsize=5.5,
                 ha="right" if g != "LOXL4" else "center", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=1, shrinkB=2))
axC.set_xlim(*lim)
axC.set_ylim(*lim)
axC.set_xticks([-1, 0, 1])
axC.set_yticks([-1, 0, 1])
axC.set_xlabel("Slope on collagen, human")
axC.set_ylabel("Slope on collagen, mouse")
panel_letter(fig, axC, "C", dx_mm=-11)

# ------------------------------------------------------------------ D: background of human-over-mouse gaps
axD = mm_axes(fig, 142, 12, 25, 42)
style_axes(axD)
gaps = bg.gap_slope.dropna().values
bins = np.arange(-1.45, 1.65 + 1e-9, 0.05)   # covers every gap (-1.41 to 1.58)
axD.hist(gaps, bins=bins, color=PAL["mid2"], edgecolor="none", zorder=1)
axD.set_yscale("log")
axD.set_ylim(0.7, 40000)
marks = [("LOXL4", C_M), ("DDR1", C_V), ("LOXL2", C_V)]
for g, col in marks:
    v = bg.loc[g, "gap_slope"]
    axD.axvline(v, color=C_M if g == "LOXL4" else PAL["violet_mid"], lw=0.7, zorder=2)
ypos = {"LOXL4": 3000, "DDR1": 3000, "LOXL2": 20000}
for g, _ in marks:
    v = bg.loc[g, "gap_slope"]
    right = g == "LOXL2"
    axD.text(v + (0.04 if right else -0.04), ypos[g], gene(g), fontsize=5.5, ha="left" if right else "right",
             va="center")
axD.set_xlim(-1.5, 1.7)
axD.set_xticks([-1, 0, 1])
axD.set_xlabel("Human minus mouse slope")
axD.set_ylabel("Orthologs")
panel_letter(fig, axD, "D", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
