#!/usr/bin/env python3
"""Figure 2 for rasgef1c-microglia: bulk RNA-seq of fresh, cultured and stem-cell-derived microglia against resting and
stimulated monocytes and macrophages, and the direction of the Alzheimer's risk allele.
Reads results/ only; writes figures/fig2.{pdf,png} and site/assets/figures/rasgef1c-microglia/fig2.png."""
import shutil
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "rasgef1c-microglia" / "fig2.png"
COL = {"fresh microglia": PAL["magenta"], "peripheral resting": PAL["blue"], "peripheral stimulated": PAL["violet"],
       "cultured or derived microglia": PAL["peach"]}
PSEUDO = 0.1

bs = pd.read_csv(RES / "bulk_samples.tsv", sep="\t")
bc = pd.read_csv(RES / "bulk_cohorts.tsv", sep="\t")
gt = pd.read_csv(RES / "gtex_rs113706587.tsv", sep="\t")
eq = pd.read_csv(RES / "microglia_eqtl_RASGEF1C.tsv", sep="\t")

fig = new_figure(height_mm=96)

# ------------------------------------------------------------------ A: bulk cohorts, per 10^9 bases
axA = mm_axes(fig, 56, 12, 50, 76)
style_axes(axA)
order = ["fresh microglia", "peripheral resting", "peripheral stimulated", "cultured or derived microglia"]
short = {"mg_galatro": "adult cortex, Galatro", "mg_vanderpoel": "adult white and gray matter, van der Poel",
         "mg_ormel_primary": "adult cortex, Ormel",
         "mac_douvaras_m0": "blood macrophages, Douvaras", "mac_douvaras_hepatic": "liver macrophages, Douvaras",
         "mono_gpbar1_unstim": "blood monocytes, SRP041826", "mdm_srebp_ctl": "blood macrophages, SRP190161",
         "mac_douvaras_ifng_lps": "IFN-γ and LPS, Douvaras", "mac_douvaras_il4": "IL-4 and IL-13, Douvaras",
         "mac_douvaras_il10": "IL-10, Douvaras", "mono_gpbar1_stim": "IFN-γ and LPS, SRP041826",
         "mdm_srebp_tnf": "TNF, SRP190161", "mg_douvaras_fetal": "fetal, cultured, Douvaras",
         "mg_douvaras_ipsc": "stem-cell-derived, Douvaras", "mg_mcquade_ipsc": "stem-cell-derived, McQuade",
         "mg_ormel_organoid": "grown in organoids, Ormel"}
rng = np.random.default_rng(0)
y = 0
yt, yl, spans = [], [], []
for cls in order:
    sub = bc[bc["class"] == cls]
    y0 = y
    for c in sub.cohort:
        v = bs.loc[bs.cohort == c, "RASGEF1C_per1e9bases"].to_numpy()
        axA.scatter(v + PSEUDO, -y + rng.uniform(-0.2, 0.2, len(v)), s=4, color=COL[cls], edgecolor="none", alpha=0.85,
                    zorder=3)
        axA.plot([v.mean() + PSEUDO] * 2, [-y - 0.34, -y + 0.34], color=INK, lw=0.8, zorder=4)
        yt.append(-y)
        yl.append(f"{short[c]} ({len(v)})")
        y += 1
    spans.append((y0, y - 1, cls))
    y += 0.7
axA.set_xscale("log")
axA.set_xlim(0.07, 2000)
axA.set_xticks([v + PSEUDO for v in [0, 1, 10, 100, 1000]])
axA.set_xticklabels(["0", "1", "10", "100", "1,000"])
axA.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
axA.set_yticks(yt)
axA.set_yticklabels(yl, fontsize=5.5)
axA.set_ylim(-y + 0.4, 0.6)
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.set_xlabel(f"{gene('RASGEF1C')} junction reads per $10^9$ bases")
for a, b, cls in spans:
    axA.plot([0.075, 0.075], [-a + 0.4, -b - 0.4], color=COL[cls], lw=2.2, solid_capstyle="butt", clip_on=False)
legend_name = {"fresh microglia": "sorted from brain", "peripheral resting": "resting",
               "peripheral stimulated": "stimulated", "cultured or derived microglia": "cultured or derived"}
for cls in order:
    axA.plot([], [], color=COL[cls], lw=2.2, solid_capstyle="butt", label=legend_name[cls])
stim = [sp for sp in spans if sp[2] == "peripheral stimulated"][0]
axA.legend(loc="center right", bbox_to_anchor=(1.0, -(stim[0] + stim[1]) / 2),
           bbox_transform=matplotlib.transforms.blended_transform_factory(axA.transAxes, axA.transData), fontsize=5.5, handlelength=0.8, handletextpad=0.5,
           borderaxespad=0.0)
panel_letter(fig, axA, "A", dx_mm=-53)

# ------------------------------------------------------------------ B: GTEx v10, A allele, brain tissues
axB = mm_axes(fig, 137, 56, 31, 32)
style_axes(axB)
g = gt[gt.gene == "RASGEF1C"].sort_values("nes_alt_A", ascending=False)
tname = {"Brain_Caudate_basal_ganglia": "caudate", "Brain_Nucleus_accumbens_basal_ganglia": "nucleus accumbens",
         "Brain_Substantia_nigra": "substantia nigra", "Brain_Hippocampus": "hippocampus",
         "Brain_Hypothalamus": "hypothalamus", "Brain_Spinal_cord_cervical_c-1": "cervical spinal cord",
         "Brain_Putamen_basal_ganglia": "putamen"}
yy = np.arange(len(g))
axB.barh(yy, g.nes_alt_A, height=0.62, color=PAL["violet_mid"], edgecolor="none")
axB.set_yticks(yy)
axB.set_yticklabels([tname[t] for t in g.tissue], fontsize=5.5)
axB.axvline(0, color=INK, lw=0.5)
axB.set_xlim(-0.8, 0.05)
axB.set_xticks([-0.6, -0.3, 0])
axB.set_xticklabels(["−0.6", "−0.3", "0"])
axB.set_xlabel("risk allele effect, GTEx brain")
axB.spines["left"].set_visible(False)
axB.tick_params(axis="y", length=0)
panel_letter(fig, axB, "B", dx_mm=-26)

# ------------------------------------------------------------------ C: microglia eQTL along the locus
axC = mm_axes(fig, 120, 12, 48, 28)
style_axes(axC)
pos = eq.position / 1e6
lp = -np.log10(eq["p.value"])
axC.scatter(pos, lp, s=1.5, color=PAL["mid"], edgecolor="none", zorder=2)
hit = eq[eq.SNP == "rs113706587"].iloc[0]
axC.scatter([hit.position / 1e6], [-np.log10(hit["p.value"])], s=10, color=PAL["violet"], edgecolor="white", lw=0.3,
            zorder=4)
axC.text(hit.position / 1e6 + 0.08, -np.log10(hit["p.value"]), "rs113706587", ha="left", va="center", fontsize=5.5)
axC.set_xlabel("chromosome 5 position (Mb)")
axC.set_ylabel("$-log_{10}$ P, microglia")
axC.set_ylim(0, 29)
axC.set_xlim(pos.min() - 0.02, pos.max() + 0.02)
panel_letter(fig, axC, "C", dx_mm=-12)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT, SITE)
