"""Figure 1: inherited STK10 truncating variants lower blood lymphocyte counts in people.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and the site copy."""
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import RES, REPO, STK10_LEN  # noqa: E402

KINASE = (36, 294)   # protein kinase domain of STK10 (UniProt O94804)
N = json.load(open(HERE / "numbers.json"))
V = pd.read_csv(RES / "ukb_hc_plof_variants.tsv", sep="\t")
B = pd.read_csv(RES / "ukb_burden_blood_traits.tsv", sep="\t", dtype={"phenocode": str})
UK = json.load(open(RES / "ukb_allelic_series.json"))
FIN = json.load(open(RES / "finngen_frameshift.json"))
GH = json.load(open(RES / "gh_stk10.json"))
BBJ = json.load(open(RES / "bbj_stk10.json"))["hc"][0]

C_UKB, C_FIN, C_GH, C_BBJ = PAL["blue"], PAL["violet"], PAL["sage"], PAL["peach"]
C_OTHER = PAL["mid"]
AA = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G", His="H", Ile="I", Leu="L", Lys="K",
          Met="M", Phe="F", Pro="P", Ser="S", Thr="T", Trp="W", Tyr="Y", Val="V", Ter="*")


def short(h):
    if h.startswith("p."):
        s = h[2:]
        s = re.sub(r"fsTer\d+", "fs", s)
        for k, v in AA.items():
            s = s.replace(k, v)
        return s
    return h  # splice variants keep their c. notation


fig = new_figure(height_mm=98)

# ---------------------------------------------------------------- A: protein map with every UK Biobank allele
axA = mm_axes(fig, 14, 74, 152, 20)
style_axes(axA)
for s in ("left", "bottom"):
    axA.spines[s].set_visible(False)
axA.set_xlim(-5, STK10_LEN + 5)
axA.set_ylim(-1.8, 1.75)
axA.set_xticks([])
axA.set_yticks([])
axA.add_patch(__import__("matplotlib").patches.Rectangle((1, -0.18), STK10_LEN - 1, 0.36, color=PAL["light"], lw=0))
axA.add_patch(__import__("matplotlib").patches.Rectangle((KINASE[0], -0.24), KINASE[1] - KINASE[0], 0.48,
                                                         color=PAL["blue_light"], lw=0))
axA.text(np.mean(KINASE), 0, "kinase domain", ha="center", va="center", fontsize=5.5)
axA.text(STK10_LEN + 8, 0, f"{STK10_LEN}", ha="left", va="center", fontsize=5.5)
axA.text(-8, 0, "1", ha="right", va="center", fontsize=5.5)
for r in V.itertuples():
    h = 0.3 + 0.4 * np.log2(r.AC + 1) / 2.0
    c = C_UKB if r.BETA < 0 else C_OTHER
    axA.plot([r.protein_pos, r.protein_pos], [0.22, 0.22 + h], color=c, lw=0.6, zorder=2)
    filled = r.Pvalue < 0.05
    axA.scatter([r.protein_pos], [0.22 + h], s=7, facecolor=c if filled else "white", edgecolor=c, lw=0.6, zorder=3)
others = [(FIN["vep"]["protein_start"], C_FIN, "P398Lfs (FinnGen)"), (GH["clean"]["protein_start"], C_GH, "R189* (Genes & Health)"),
          (BBJ["protein_start"], C_BBJ, "R156* (BioBank Japan)")]
for pos, c, lab in others:
    axA.plot([pos, pos], [-0.22, -0.75], color=c, lw=0.6)
    axA.scatter([pos], [-0.75], marker="v", s=12, color=c, lw=0, zorder=3)
axA.text(others[0][0] + 6, -1.05, others[0][2], ha="left", va="top", fontsize=5.5)
axA.text(others[1][0] + 6, -1.05, others[1][2], ha="left", va="top", fontsize=5.5)
axA.text(others[2][0] - 6, -1.05, others[2][2], ha="right", va="top", fontsize=5.5)
# in-cis pair in Genes & Health that restores the frame (not counted)
hs, he = GH["pair_haplotype"]["start"], GH["pair_haplotype"]["end"]
axA.scatter([(hs + he) / 2], [-0.75], marker="v", s=12, facecolor="white", edgecolor=C_GH, lw=0.6, zorder=3)
axA.plot([(hs + he) / 2] * 2, [-0.22, -0.68], color=C_GH, lw=0.6, ls=(0, (1.5, 1)))
# legend for stems (below the bar, right)
lx = 655
axA.plot([lx, lx], [-0.55, -0.95], color=C_UKB, lw=0.6)
axA.scatter([lx], [-0.55], s=7, color=C_UKB, lw=0.6, zorder=3)
axA.text(lx + 9, -0.72, "UK Biobank allele, lower count (filled, P < 0.05)", ha="left", va="center", fontsize=5.5)
axA.plot([lx, lx], [-1.25, -1.65], color=C_OTHER, lw=0.6)
axA.scatter([lx], [-1.25], s=7, facecolor="white", edgecolor=C_OTHER, lw=0.6, zorder=3)
axA.text(lx + 9, -1.42, "higher count; stem height grows with carriers", ha="left", va="center", fontsize=5.5)
panel_letter(fig, axA, "A", dx_mm=-12, dy_mm=-2.0)

# ---------------------------------------------------------------- B: forest of alleles with at least 3 carriers
v3 = V[V.AC >= 3].sort_values(["protein_pos", "variant_id"]).reset_index(drop=True)
nrow = len(v3)
pool = [("All alleles", UK["ivw_all"]), ("At least 3 carriers", UK["ivw_ac3"]), ("Without strongest", UK["ivw_ac3_leave_top_out"])]
axB = mm_axes(fig, 26, 9, 40, 58)
style_axes(axB)
axB.spines["left"].set_visible(False)
axB.set_yticks([])
ytot = nrow + 0.6 + len(pool)
axB.set_ylim(ytot, -0.8)
XL = (-2.6, 1.6)
axB.set_xlim(*XL)
for i, r in v3.iterrows():
    lo, hi = r.BETA - 1.96 * r.se, r.BETA + 1.96 * r.se
    axB.plot([max(lo, XL[0]), min(hi, XL[1])], [i, i], color=C_UKB, lw=0.6, zorder=2)
    filled = r.Pvalue < 0.05
    axB.scatter([r.BETA], [i], s=8, facecolor=C_UKB if filled else "white", edgecolor=C_UKB, lw=0.6, zorder=3)
    axB.text(XL[0] - 0.08, i, f"{short(r.hgvs)} ({int(round(r.AC))})", ha="right", va="center", fontsize=5)
for j, (lab, p) in enumerate(pool):
    y = nrow + 0.6 + j
    lo, hi = p["beta"] - 1.96 * p["se"], p["beta"] + 1.96 * p["se"]
    axB.fill([lo, p["beta"], hi, p["beta"]], [y, y - 0.35, y, y + 0.35], color=C_UKB, lw=0, zorder=3)
    axB.text(XL[0] - 0.08, y, lab, ha="right", va="center", fontsize=5.5)
axB.axhline(nrow - 0.2, color=PAL["mid2"], lw=0.4)
axB.axvline(0, color=INK, lw=0.5, zorder=1)
axB.set_xticks([-2, -1, 0, 1])
axB.set_xlabel("Lymphocyte count per allele (SD)")
panel_letter(fig, axB, "B", dx_mm=-24, dy_mm=0.5)

# ---------------------------------------------------------------- C: blood-count traits, gene burden
axC = mm_axes(fig, 96, 9, 26, 58)
style_axes(axC)
B = B.reset_index(drop=True)
y = np.arange(len(B))
sl = -np.log10(B.Pvalue_Burden) * np.sign(B.BETA_Burden)
cols = [C_UKB if t.startswith("Lymphocyte") else (PAL["mid2"] if "percentage" in t else C_OTHER) for t in B.trait]
axC.barh(y, sl, height=0.62, color=cols, lw=0)
axC.set_yticks(y)
axC.set_yticklabels([t[0] + t[1:].lower() for t in B.trait], fontsize=5.5)
axC.set_ylim(len(B) - 0.4, -0.6)
axC.axvline(0, color=INK, lw=0.5)
lim = np.ceil(sl.abs().max())
axC.set_xlim(-lim - 0.5, 6.5)
axC.set_xticks([-6, -3, 0, 3, 6])
axC.set_xticklabels(["6", "3", "0", "3", "6"])
axC.set_xlabel(r"$-$log$_{10}$ P, lower $\leftarrow$ $\rightarrow$ higher")
axC.spines["left"].set_visible(False)
axC.tick_params(axis="y", length=0)
panel_letter(fig, axC, "C", dx_mm=-24, dy_mm=0.5)

# ---------------------------------------------------------------- D: per-allele effect across cohorts
rowsD = [("UK Biobank, all alleles", UK["ivw_all"]["beta"], UK["ivw_all"]["se"], C_UKB, True),
         ("UK Biobank, without strongest\n(at least 3 carriers)", UK["ivw_ac3_leave_top_out"]["beta"], UK["ivw_ac3_leave_top_out"]["se"], C_UKB, True),
         ("FinnGen, P398Lfs", FIN["lymphocyte_count"]["beta"], FIN["lymphocyte_count"]["se"], C_FIN, True),
         ("UK Biobank, P398Lfs", UK["finngen_frameshift_in_ukb"]["beta"], UK["finngen_frameshift_in_ukb"]["se"], C_UKB, False),
         ("Genes & Health, R189*", GH["clean"]["beta"], GH["clean"]["se"], C_GH, False),
         ("BioBank Japan, R156*", BBJ["beta"], BBJ["se"], C_BBJ, False)]
axD = mm_axes(fig, 150, 9, 19, 58)
style_axes(axD)
axD.spines["left"].set_visible(False)
axD.set_yticks([])
axD.set_ylim(len(rowsD) - 0.4, -0.6)
XD = (-1.25, 0.55)
axD.set_xlim(*XD)
for i, (lab, b, se, c, filled) in enumerate(rowsD):
    lo, hi = b - 1.96 * se, b + 1.96 * se
    axD.plot([max(lo, XD[0]), min(hi, XD[1])], [i, i], color=c, lw=0.8)
    axD.scatter([b], [i], s=14, marker="s", facecolor=c if filled else "white", edgecolor=c, lw=0.8, zorder=3)
    axD.text(XD[0] - 0.06, i, lab, ha="right", va="center", fontsize=5.5)
axD.axvline(0, color=INK, lw=0.5)
axD.set_xticks([-1, -0.5, 0])
axD.set_xticklabels(["-1", "-0.5", "0"])
axD.set_xlabel("Per allele (SD)")
panel_letter(fig, axD, "D", dx_mm=-30, dy_mm=0.5)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "stk10-lymphocytes"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
