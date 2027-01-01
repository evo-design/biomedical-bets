"""Figure 1: two ADH1A alleles that weaken the enzyme each lower gluconate, and gluconate alone.

Reads results/ only. Writes figures/fig1.{pdf,png} and site/assets/figures/adh1a-gluconate/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle, FancyArrowPatch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, RES, SITE  # noqa: E402
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

C_SPL, C_GLY, C_B = PAL["magenta"], PAL["blue"], PAL["mid"]
rng = np.random.default_rng(7)

prof = pd.read_csv(RES / "profile_rows.tsv", sep="\t")
glu = pd.read_csv(RES / "gluconate_cohorts.tsv", sep="\t").set_index("cohort")
ms = pd.read_csv(RES / "metsim_rows.tsv", sep="\t")
reg = pd.read_csv(RES / "region_clsa_gluconate_ADH.tsv", sep="\t")
genes = pd.read_csv(RES / "region_genes.tsv", sep="\t")
gj = json.load(open(RES / "gene.json"))

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: where the two alleles sit
axA = mm_axes(fig, 6, 66, 78, 38)
axA.set_xlim(0, 100)
axA.set_ylim(0, 40)
axA.axis("off")
ex = {"6": (6, 26), "7": (40, 58), "8": (76, 94)}       # schematic, transcript orientation (5' left)
yb, h = 18, 7
axA.plot([0, 100], [yb + h / 2] * 2, color=PAL["ink2"], lw=0.8, zorder=0)
for k, (x0, x1) in ex.items():
    axA.add_patch(Rectangle((x0, yb), x1 - x0, h, facecolor=PAL["light"] if k != "7" else PAL["violet_light"],
                            edgecolor=INK, lw=0.6, zorder=2))
    axA.text((x0 + x1) / 2, yb + h / 2, f"Exon {k}" if k == "6" else k, ha="center", va="center", fontsize=6, zorder=3)
# normal splicing above, exon-7 skipping below
for (a, b) in ((ex["6"][1], ex["7"][0]), (ex["7"][1], ex["8"][0])):
    axA.add_patch(FancyArrowPatch((a, yb + h), (b, yb + h), connectionstyle="arc3,rad=-0.45", arrowstyle="-",
                                  color=PAL["ink2"], lw=0.6))
axA.add_patch(FancyArrowPatch((ex["6"][1], yb), (ex["8"][0], yb), connectionstyle="arc3,rad=0.35", arrowstyle="-",
                              color=C_SPL, lw=0.9, ls=(0, (2.5, 1.5))))
axA.text(50, 3.2, "Exon 7 skipped (136 nt, frameshift)", ha="center", va="center", fontsize=6)
# splice allele at intron position +6 after exon 7
xs = ex["7"][1] + 3
axA.plot([xs, xs], [yb + h / 2, yb + h + 9], color=C_SPL, lw=0.8)
axA.scatter([xs], [yb + h + 9], s=16, color=C_SPL, zorder=4, lw=0)
axA.text(xs + 1.5, yb + h + 9.5, "rs28364331 (+6)", ha="left", va="bottom", fontsize=6)
# Gly294Trp inside exon 7
xg = 52
axA.plot([xg, xg], [yb + h, yb + h + 9], color=C_GLY, lw=0.8)
axA.scatter([xg], [yb + h + 9], s=16, color=C_GLY, zorder=4, lw=0)
axA.text(xg - 1.5, yb + h + 9.5, "Gly294Trp (between NAD sites)", ha="right", va="bottom", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-4, dy_mm=-2)

# ------------------------------------------------------------------ B: regional association, CLSA gluconate
X0, X1 = 99.03, 99.53
axB = mm_axes(fig, 101, 75, 68, 30)
style_axes(axB)
lead = reg[reg["rsid"] == "rs28364331"]
b1 = reg[reg["rsid"] == "rs1229984"]
oth = reg[~reg["rsid"].isin(["rs28364331", "rs1229984"])]
axB.scatter(oth["base_pair_location"] / 1e6, oth["neglog10p"], s=2.5, color=PAL["mid"], lw=0, rasterized=True)
axB.scatter(b1["base_pair_location"] / 1e6, b1["neglog10p"], s=14, color=C_GLY, marker="s", lw=0, zorder=4)
axB.scatter(lead["base_pair_location"] / 1e6, lead["neglog10p"], s=22, color=C_SPL, marker="D", edgecolor=INK,
            lw=0.4, zorder=5)
axB.text(lead["base_pair_location"].iloc[0] / 1e6 + 0.012, lead["neglog10p"].iloc[0], "rs28364331", va="center",
         ha="left", fontsize=6)
xb_ = b1["base_pair_location"].iloc[0] / 1e6
axB.plot([xb_, xb_ + 0.02], [b1["neglog10p"].iloc[0] + 1.2, 27], color=PAL["ink2"], lw=0.4)
axB.text(xb_ + 0.022, 27.5, f"{gene('ADH1B')} His48", va="bottom", ha="left", fontsize=6)
axB.axhline(-np.log10(5e-8), color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0)
axB.set_xlim(X0, X1)
axB.set_ylim(0, 66)
axB.set_ylabel("−log10 P, gluconate")
axB.tick_params(axis="x", labelbottom=False)
panel_letter(fig, axB, "B", dx_mm=-11)
axG = mm_axes(fig, 101, 62, 68, 11)
axG.set_xlim(X0, X1)
axG.set_ylim(-2.2, 1)
for s_ in ("top", "right", "left"):
    axG.spines[s_].set_visible(False)
axG.set_yticks([])
axG.set_xlabel("Chromosome 4 (Mb, GRCh38)")
gl = genes[(genes["end"] / 1e6 > X0) & (genes["start"] / 1e6 < X1)].reset_index(drop=True)
for i, g in gl.iterrows():
    s0, e0 = max(g["start"] / 1e6, X0), min(g["end"] / 1e6, X1)
    y = 0.4 if i % 2 == 0 else -0.9
    isA = g["gene"] == "ADH1A"
    axG.plot([s0, e0], [y, y], color=C_SPL if isA else PAL["ink2"], lw=2.2 if isA else 1.4, solid_capstyle="butt")
    axG.text((s0 + e0) / 2, y - 0.35, gene(g["gene"]), ha="center", va="top", fontsize=5)

# ------------------------------------------------------------------ C: effect on gluconate, per allele and cohort
names = {"CLSA": "CLSA", "GCKD_plasma": "GCKD plasma", "GCKD_urine": "GCKD urine", "Yang_EUR": "Knight ADRC",
         "Tahir_JHS": "Jackson Heart (targeted)", "Wang_brain": "Brain tissue (Wang)"}
rows = []   # SD units: reported for CLSA, Jackson Heart, and METSIM; converted from z for log-scale cohorts
for c in ["CLSA", "GCKD_plasma", "GCKD_urine", "Yang_EUR", "Tahir_JHS", "Wang_brain"]:
    x = glu.loc[c]
    rows.append(("splice", names[c], x["beta_sd"], x["se_sd"]))
m = ms[(ms["metabolite"].str.lower() == "gluconate")].set_index("allele")
rows.append(("splice", "METSIM", m.loc["A", "beta"], m.loc["A", "se"]))
rows.append(("gly", "METSIM", m.loc["B", "beta"], m.loc["B", "se"]))
pb = prof[(prof["variant"] == "ADH1B") & (prof["key"] == "gluconate")].set_index("cohort")
for c in ["CLSA", "GCKD_plasma", "GCKD_urine"]:
    rows.append(("adh1b", names[c], pb.loc[c, "beta_sd"], pb.loc[c, "se_sd"]))
rows.append(("adh1b", "METSIM", m.loc["ADH1B", "beta"], m.loc["ADH1B", "se"]))
axC = mm_axes(fig, 36, 9, 44, 44)
style_axes(axC)
ypos, y, prev = [], 0, None
for g_, lab, b, se in rows:
    if prev is not None and g_ != prev:
        y += 0.7
    ypos.append(y)
    col = {"splice": C_SPL, "gly": C_GLY, "adh1b": C_B}[g_]
    axC.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=col, lw=0.9, solid_capstyle="butt")
    axC.scatter([b], [y], s=12, color=col, lw=0, zorder=3)
    y += 1
    prev = g_
axC.axvline(0, color=INK, lw=0.5)
axC.set_yticks(ypos)
axC.set_yticklabels([r[1] for r in rows], fontsize=6)
axC.set_ylim(max(ypos) + 0.7, -0.7)
axC.set_xlim(-1.8, 0.6)
axC.set_xticks([-1.5, -1, -0.5, 0, 0.5])
axC.set_xlabel("Effect on gluconate (SD per allele)")
axC.tick_params(axis="y", length=0)
for g_, txt in (("splice", "rs28364331-G"), ("gly", "Gly294Trp"), ("adh1b", f"{gene('ADH1B')} His48")):
    yy = [p for p, r in zip(ypos, rows) if r[0] == g_]
    axC.text(0.68, (min(yy) + max(yy)) / 2, txt, ha="left", va="center", fontsize=6, clip_on=False)
    axC.plot([0.64, 0.64], [min(yy) - 0.3, max(yy) + 0.3], color=PAL["ink2"], lw=0.5, clip_on=False)
panel_letter(fig, axC, "C", dx_mm=-30)

# ------------------------------------------------------------------ D: METSIM metabolome-wide, both alleles
axD = mm_axes(fig, 116, 9, 50, 44)
style_axes(axD)
for i, (al, col) in enumerate((("B", C_GLY), ("A", C_SPL))):
    d = ms[ms["allele"] == al].sort_values("metabolite")
    lp = -np.log10(d["p"].to_numpy())
    isg = (d["metabolite"].str.lower() == "gluconate").to_numpy()
    xj = i + rng.uniform(-0.28, 0.28, len(d))
    axD.scatter(xj[~isg], lp[~isg], s=2.5, color=PAL["mid"], lw=0, rasterized=True)
    axD.scatter([i], lp[isg], s=26, color=col, marker="D", edgecolor=INK, lw=0.4, zorder=4)
    axD.text(i + 0.12, lp[isg][0], "Gluconate", ha="left", va="center", fontsize=6)
axD.axhline(-np.log10(0.05 / ms[ms["allele"] == "B"].shape[0]), color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
axD.set_xticks([0, 1])
axD.set_xticklabels(["Gly294Trp", "rs28364331-G"])
axD.set_xlim(-0.6, 1.9)
axD.set_ylim(0, 29)
axD.set_ylabel("−log10 P, METSIM")
panel_letter(fig, axD, "D", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
