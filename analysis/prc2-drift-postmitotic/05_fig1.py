"""Figure 1 for prc2-drift-postmitotic.

A  Example species (mouse): mean PRC2-target methylation against log(age + gestation) in blood and cerebral cortex.
B  Per species, median post-mitotic slope against median mitotic slope (9 species with both), with lines y = x and
   y = x / 2.
C  Median post-mitotic / mitotic ratio under alternative definitions, and the phylogenetic estimates.
D  Age-rising dispersion (Spearman rho of dispersion with age) per adult cohort, PRC2 and low-baseline non-PRC2 CpGs,
   mitotic and post-mitotic cohorts.
E  PRC2 dispersion rho per cohort by tissue group.
Writes figures/fig1.{pdf,png} and the site PNG. Reads only results/ and numbers.json.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = str(HERE / "figures" / "fig1")
SITE = REPO / "site" / "assets" / "figures" / "prc2-drift-postmitotic" / "fig1.png"
N = json.load(open(HERE / "numbers.json"))
S = pd.read_csv(RES / "samples_used.tsv.gz", sep="\t")
D = pd.read_csv(RES / "dispersion_cohorts.tsv", sep="\t")
CM, CP = PAL["magenta"], PAL["blue"]
SHORT = {"Chlorocebus sabaeus": "Vervet", "Heterocephalus glaber": "Naked mole-rat", "Homo sapiens": "Human",
         "Microtus ochrogaster": "Prairie vole", "Mus musculus": "Mouse", "Papio hamadryas": "Baboon",
         "Peromyscus maniculatus": "Deer mouse", "Rattus norvegicus": "Rat", "Sus scrofa domesticus": "Pig"}
rng = np.random.default_rng(7)

fig = new_figure(height_mm=104)

# ---------------- A: mouse example
axA = mm_axes(fig, 14, 60, 42, 38)
style_axes(axA)
for t, col, lab in [("Blood", CM, "Blood (mitotic)"), ("CerebralCortex", CP, "Cerebral cortex (post-mitotic)")]:
    g = S[(S.organism == "Mus musculus") & (S.tissue == t)]
    x = np.log(g.age + g.gest)
    axA.scatter(x, g.meanP, s=1.2, color=col, lw=0, alpha=0.6)
    k, b = np.polyfit(x, g.meanP, 1)
    xx = np.linspace(x.min(), x.max(), 10)
    axA.plot(xx, k * xx + b, color=col, lw=1.0, label=lab)
ticks = [0.05, 0.1, 0.25, 0.5, 1, 2, 3]
axA.set_xticks(np.log(ticks))
axA.set_xticklabels([f"{v:g}" for v in ticks], fontsize=5.5)
axA.set_xlabel("Age + gestation (years, log scale)")
axA.set_ylabel("Mean beta, PRC2 CpGs")
axA.legend(loc="upper left", fontsize=5.5, frameon=False, handlelength=1.2)
axA.set_title("Mouse", fontsize=6.5, pad=2)
panel_letter(fig, axA, "A", dx_mm=-12)

# ---------------- B: paired slopes
axB = mm_axes(fig, 72, 60, 38, 38)
style_axes(axB)
sp = N["main"]["species"]
mx = 0.02
axB.plot([0, mx], [0, mx], color=PAL["ink2"], lw=0.5, ls="--")
axB.plot([0, mx], [0, mx / 2], color=PAL["mid"], lw=0.5, ls=":")
axB.text(0.0185, 0.0186, "y = x", fontsize=5, ha="right", va="bottom")
axB.text(0.0195, 0.0091, "y = x/2", fontsize=5, ha="right", va="top")
for o, v in sp.items():
    axB.scatter(v["Mit"], v["PM"], s=9, color=PAL["violet"], lw=0, zorder=3)
    dx, dy, ha = 0.0004, 0.0, "left"
    if SHORT[o] in ("Rat", "Baboon", "Deer mouse", "Prairie vole"):
        dx, ha = -0.0004, "right"
    dy = {"Vervet": 0.0005, "Mouse": -0.0005}.get(SHORT[o], 0.0)
    if SHORT[o] == "Human":
        dx, dy, ha = 0.0, 0.0008, "center"
    axB.text(v["Mit"] + dx, v["PM"] + dy, SHORT[o], fontsize=5, ha=ha, va="center")
axB.set_xlim(0, mx)
axB.set_ylim(-0.0005, mx)
axB.set_xticks([0, 0.005, 0.01, 0.015, 0.02])
axB.set_xticklabels(["0", "0.005", "0.01", "0.015", "0.02"], fontsize=5.5)
axB.set_yticks([0, 0.005, 0.01, 0.015, 0.02])
axB.set_yticklabels(["0", "0.005", "0.01", "0.015", "0.02"], fontsize=5.5)
axB.set_xlabel("Mitotic slope (per log year)")
axB.set_ylabel("Post-mitotic slope (per log year)")
panel_letter(fig, axB, "B", dx_mm=-12)

# ---------------- C: ratio under alternative definitions
axC = mm_axes(fig, 136, 60, 27, 38)
style_axes(axC)
rows = [("Main (rising strata)", N["main"]["median_ratio"], f"{N['main']['n_lower']}/{N['main']['n_species']}"),
        ("All strata", N["all_strata"]["median_ratio"], f"{N['all_strata']['n_lower']}/{N['all_strata']['n_species']}"),
        ("Strict mitotic set", N["strict"]["median_ratio"], f"{N['strict']['n_lower']}/{N['strict']['n_species']}"),
        ("Shared age window", N["window"]["median_ratio"], f"{N['window']['n_lower']}/{N['window']['n_species']}"),
        ("Linear adult rate", N["arocm"]["median_ratio"], f"{N['arocm']['n_lower']}/{N['arocm']['n_species']}"),
        ("PGLS, lambda by ML", N["phylo"]["ratio_ML"], ""),
        ("PGLS, Brownian", N["phylo"]["ratio_BM"], "")]
for i, (lab, v, nl) in enumerate(rows):
    y = len(rows) - 1 - i
    axC.plot([0, v], [y, y], color=PAL["light"], lw=0.8, zorder=1)
    axC.scatter(v, y, s=10, color=PAL["violet"] if i < 5 else PAL["dusty_dark"], lw=0, zorder=3)
    if nl:
        axC.text(1.1, y, nl, fontsize=5, va="center", ha="left", clip_on=False)
axC.axvline(1, color=PAL["ink2"], lw=0.5, ls="--")
axC.axvline(0.5, color=PAL["mid"], lw=0.5, ls=":")
axC.set_yticks(range(len(rows)))
axC.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.5)
axC.tick_params(axis="y", length=0)
axC.set_xlim(0, 1.05)
axC.set_xticks([0, 0.5, 1])
axC.set_xlabel("Post-mitotic / mitotic")
panel_letter(fig, axC, "C", dx_mm=-30)

# ---------------- D: dispersion, PRC2 and non-PRC2
axD = mm_axes(fig, 14, 10, 62, 34)
style_axes(axD, grid=True)
groups = [("rho_disp_PRC2_M", "Mit", "PRC2\nmitotic", CM), ("rho_disp_PRC2_M", "PM", "PRC2\npost-mitotic", CP),
          ("rho_disp_NON_M", "Mit", "Other CpGs\nmitotic", CM), ("rho_disp_NON_M", "PM", "Other CpGs\npost-mitotic", CP)]
for i, (col, c, lab, colr) in enumerate(groups):
    v = D[D.cls == c][col].values
    axD.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=4, color=colr, lw=0, alpha=0.75)
    axD.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=1.0)
axD.axhline(0, color=PAL["ink2"], lw=0.5)
axD.set_xticks(range(len(groups)))
axD.set_xticklabels([g[2] for g in groups], fontsize=5.5)
axD.tick_params(axis="x", length=0)
axD.set_xlim(-0.6, 3.6)
axD.set_ylabel("Dispersion vs age (Spearman rho)")
panel_letter(fig, axD, "D", dx_mm=-12)

# ---------------- E: PRC2 dispersion by tissue group
axE = mm_axes(fig, 96, 10, 72, 34)
style_axes(axE, grid=True)
brain = ["CerebralCortex", "Brain", "Cerebellum", "Hippocampus", "Striatum", "WholeBrain", "NeoCerebralCortex",
         "FrontalCerebralCortex", "Hypothalamus", "Substantia nigra"]
tg = [("Blood", ["Blood"], CM), ("Skin", ["Skin"], CM), ("Liver", ["Liver"], CM),
      ("Other mitotic", ["Ear", "Tail", "Spleen", "Fibroblast", "BoneMarrow"], CM),
      ("Brain", brain, CP), ("Heart", ["Heart"], CP), ("Muscle", ["Muscle"], CP)]
for i, (lab, ts, colr) in enumerate(tg):
    v = D[D.tissue.isin(ts)]["rho_disp_PRC2_M"].values
    axE.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=5, color=colr, lw=0, alpha=0.8)
    axE.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=1.0)
    axE.text(i, -0.62, f"n = {len(v)}", fontsize=5, ha="center", va="bottom")
axE.axhline(0, color=PAL["ink2"], lw=0.5)
axE.set_xticks(range(len(tg)))
axE.set_xticklabels([t[0] for t in tg], fontsize=5.5)
axE.tick_params(axis="x", length=0)
axE.set_ylim(-0.65, 0.75)
axE.set_ylabel("PRC2 dispersion vs age (rho)")
panel_letter(fig, axE, "E", dx_mm=-12)

audit_text(fig)
save(fig, OUT)
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(OUT + ".png", SITE)
print("wrote", OUT)
