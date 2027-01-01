#!/usr/bin/env python3
"""Figure 2 for littoral-cd8: the CD8α-positive sinus lining is restricted to the spleen of humans (and chimpanzees),
so macaque and mouse studies cannot show it. Reads results/ tables and numbers.json only; writes
analysis/littoral-cd8/figures/fig2.{pdf,png} and copies fig2.png to site/assets/figures/littoral-cd8/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
NUM = json.loads((HERE / "numbers.json").read_text())
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "littoral-cd8" / "fig2.png"
RNG = np.random.default_rng(11)
C_LC, C_AMB = PAL["magenta"], PAL["mid"]

fig = new_figure(height_mm=58)

# ------------------------------------------------------------------ A: spleen-over-lymph-node ratio by species
sp = pd.read_csv(RES / "bgee_species.tsv", sep="\t")
sp = pd.concat([sp[sp["species"] == "human"], sp[sp["species"] == "chimpanzee"],
                sp[sp["species"] == "cynomolgus"].sort_values("study")]).reset_index(drop=True)
labs, k = [], 0
for s in sp["species"]:
    if s == "cynomolgus":
        k += 1
        labs.append(f"Cynomolgus {k}")
    else:
        labs.append(s.capitalize())
cols = [C_LC if s in ("human", "chimpanzee") else C_AMB for s in sp["species"]]
axA = mm_axes(fig, 13, 17, 27, 34)
style_axes(axA)
x = np.arange(len(sp))
axA.bar(x, sp["spleen_over_ln"], width=0.62, color=cols, edgecolor="none", zorder=2)
axA.axhline(1, color=PAL["mid"], lw=0.5, zorder=1)
axA.set_xticks(x)
axA.set_xticklabels(labs, rotation=40, ha="right", rotation_mode="anchor", fontsize=6)
axA.set_ylabel(f"{gene('CD8A')}:{gene('CD8B')}, spleen / lymph node")
axA.set_ylim(0, 10)
panel_letter(fig, axA, "A", dx_mm=-11.0)

# ------------------------------------------------------------------ B: per-library ratios in spleen and lymph node
lib = pd.read_csv(RES / "bgee_libraries.tsv", sep="\t")
axB = mm_axes(fig, 55, 17, 28, 34)
style_axes(axB)
for i, r in sp.iterrows():
    d = lib[(lib["species"] == r["species"]) & (lib["study"] == r["study"])]
    col = cols[i]
    s_ = d[d["tissue"] == "spleen"]["ratio"]
    l_ = d[d["tissue"] == "lymph node"]["ratio"]
    axB.scatter(np.full(len(s_), i - 0.17) + RNG.uniform(-0.06, 0.06, len(s_)), s_, s=7, facecolor=col,
                edgecolor="none", zorder=3)
    axB.scatter(np.full(len(l_), i + 0.17) + RNG.uniform(-0.06, 0.06, len(l_)), l_, s=7, facecolor="white",
                edgecolor=col, lw=0.6, zorder=3)
axB.set_yscale("log")
axB.set_ylim(0.3, 30)
axB.set_yticks([0.3, 1, 3, 10, 30])
axB.set_yticklabels(["0.3", "1", "3", "10", "30"])
axB.minorticks_off()
axB.set_xticks(x)
axB.set_xticklabels(labs, rotation=40, ha="right", rotation_mode="anchor", fontsize=6)
axB.set_xlim(-0.6, len(sp) - 0.4)
axB.set_ylabel(f"{gene('CD8A')}:{gene('CD8B')} per library")
axB.scatter([], [], s=7, facecolor=INK, edgecolor="none", label="Spleen")
axB.scatter([], [], s=7, facecolor="white", edgecolor=INK, lw=0.6, label="Lymph node")
axB.legend(loc="upper right", bbox_to_anchor=(1.04, 1.08), fontsize=6, handletextpad=0.1)
panel_letter(fig, axB, "B", dx_mm=-11.0)

# ------------------------------------------------------------------ C: human endothelial clusters across tissues (HPA)
endo = pd.read_csv(RES / "hpa_endothelial_clusters.tsv", sep="\t")
is_lc = (endo["Tissue"] == "spleen") & (endo["Cluster"] == NUM["hpa"]["lc_cluster"])
axC = mm_axes(fig, 99, 17, 28, 34)
style_axes(axC)
axC.scatter(endo.loc[~is_lc, "STAB2"] + 1, endo.loc[~is_lc, "CD8A"] + 1, s=6, facecolor=C_AMB, edgecolor="none",
            alpha=0.8, zorder=2)
axC.scatter(endo.loc[is_lc, "STAB2"] + 1, endo.loc[is_lc, "CD8A"] + 1, s=12, facecolor=C_LC, edgecolor="none",
            zorder=3)
lc = endo[is_lc].iloc[0]
axC.text(lc["STAB2"] + 1, (lc["CD8A"] + 1) * 1.6, "Spleen\nlittoral", ha="center", va="bottom", fontsize=6)
ln = endo[(endo["Tissue"] == "lymph node") & (endo["CD8A"] >= 20)].iloc[0]
axC.text((ln["STAB2"] + 1) * 1.4, ln["CD8A"] + 1, "Lymph node", ha="left", va="center", fontsize=6)
axC.set_xscale("log")
axC.set_yscale("log")
axC.set_xlim(0.8, 3000)
axC.set_ylim(0.8, 2000)
axC.set_xticks([1, 11, 101, 1001])
axC.set_xticklabels(["0", "10", "100", "1,000"])
axC.set_yticks([1, 11, 101, 1001])
axC.set_yticklabels(["0", "10", "100", "1,000"])
axC.minorticks_off()
axC.set_xlabel(f"{gene('STAB2')} (nCPM)")
axC.set_ylabel(f"{gene('CD8A')} (nCPM)")
panel_letter(fig, axC, "C", dx_mm=-11.0)

# ------------------------------------------------------------------ D: mouse endothelial cells by organ
mo = pd.read_csv(RES / "mouse_ec_organs.tsv", sep="\t").sort_values("frac_Stab2").reset_index(drop=True)
names = {"extensor digitorum longus": "Muscle (EDL)", "soleus muscle": "Muscle (soleus)",
         "small intestine": "Small intestine"}
axD = mm_axes(fig, 150, 17, 19, 34)
style_axes(axD)
for i, r in mo.iterrows():
    col = C_LC if r["organ"] == "spleen" else C_AMB
    axD.scatter([100 * r["frac_Stab2"]], [i], s=7, facecolor="white", edgecolor=col, lw=0.6, zorder=3)
    axD.scatter([100 * r["frac_Cd8a"]], [i], s=7, facecolor=col, edgecolor="none", zorder=3)
axD.set_yticks(range(len(mo)))
axD.set_yticklabels([names.get(o, o.capitalize()) for o in mo["organ"]], fontsize=6)
axD.set_ylim(-0.6, len(mo) - 0.4)
axD.set_xlim(-5, 105)
axD.set_xticks([0, 50, 100])
axD.set_xlabel("Mouse ECs (%)")
axD.scatter([], [], s=7, facecolor=INK, edgecolor="none", label=gene("Cd8a"))
axD.scatter([], [], s=7, facecolor="white", edgecolor=INK, lw=0.6, label=gene("Stab2"))
axD.legend(loc="lower right", bbox_to_anchor=(1.08, 0.0), fontsize=6, handletextpad=0.1)
panel_letter(fig, axD, "D", dx_mm=-22.0)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, "and", SITE)
