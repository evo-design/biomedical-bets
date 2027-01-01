"""Figure 2: R233W is a separate signal at a buried, conserved arginine; the common alanine-raising allele lowers
SLC25A34 RNA; R233W is enriched in Finland, where carriers have slightly lower odds of type 2 diabetes.
Reads results/ only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "slc25a34-alanine"
R233W, COMMON = 15738693, 15729869
GENE = (15736258, 15741392)

fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: regional alanine association, two studies
reg = pd.read_csv(RES / "region_alanine.tsv", sep="\t")
X0, X1 = 15.60, 15.90
tracks = [("ukb_gwas", "UK Biobank\n(−log$_{10}$ P)", COMMON, PAL["blue"]),
          ("meta", "33 cohorts\n(−log$_{10}$ P)", R233W, PAL["magenta"])]
axes = []
for i, (st, lab, hi, c) in enumerate(tracks):
    ax = mm_axes(fig, 14, 80 - i * 19, 56, 16)
    d = reg[reg.study == st]
    ax.scatter(d.pos / 1e6, d.mlog10p, s=2.2, c=PAL["mid"], lw=0, zorder=2)
    h = d[d.pos == hi]
    ax.scatter(h.pos / 1e6, h.mlog10p, s=14, c=c, lw=0, zorder=3)
    if st == "meta":
        o = d[d.pos == COMMON]
        ax.scatter(o.pos / 1e6, o.mlog10p, s=10, c=PAL["blue"], lw=0, zorder=3)
    ax.axvspan(GENE[0] / 1e6, GENE[1] / 1e6, color=PAL["faint"], zorder=0, lw=0)
    ax.set_xlim(X0, X1)
    ax.set_ylim(0, 12.5)
    ax.set_yticks([0, 5, 10])
    ax.set_ylabel(lab, fontsize=6)
    style_axes(ax)
    axes.append(ax)
axes[0].set_xticklabels([])
axes[0].annotate("rs3817269", (COMMON / 1e6, reg[(reg.study == "ukb_gwas") & (reg.pos == COMMON)].mlog10p.iloc[0]),
                 xytext=(-38, -2), textcoords="offset points", fontsize=6, va="center")
axes[1].annotate("R233W", (R233W / 1e6, reg[(reg.study == "meta") & (reg.pos == R233W)].mlog10p.iloc[0]),
                 xytext=(6, 0), textcoords="offset points", fontsize=6, va="center")
axes[1].set_xlabel("Chromosome 1 position (Mb)")
panel_letter(fig, axes[0], "A", dx_mm=-13)

# ---------------------------------------------------------------- B: conservation of Arg233
S = json.load(open(RES / "structure.json"))
axB = mm_axes(fig, 92, 64, 24, 32)
fam = S["family"]["counts"]
orth = S["orthologs"]["counts"]
groups = [("Human SLC25\ncarriers", fam), ("Mammalian\northologs", orth)]
for i, (lab, cnt) in enumerate(groups):
    n = sum(cnt.values())
    arg = cnt.get("R", 0)
    lys = cnt.get("K", 0)
    other = n - arg - lys
    axB.bar(i, arg / n, width=0.62, color=PAL["magenta"], lw=0)
    axB.bar(i, lys / n, bottom=arg / n, width=0.62, color=PAL["magenta_light"], lw=0)
    axB.bar(i, other / n, bottom=(arg + lys) / n, width=0.62, color=PAL["mid"], lw=0)
    axB.text(i, 1.03, f"{arg}/{n}", ha="center", va="bottom", fontsize=6)
axB.set_xticks([0, 1])
axB.set_xticklabels([g[0] for g in groups], fontsize=6)
axB.tick_params(axis="x", length=0)
axB.set_ylim(0, 1.15)
axB.set_yticks([0, 0.5, 1])
axB.set_ylabel("Share of sequences at\nthe position of Arg233")
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-13)

# ---------------------------------------------------------------- C: AlphaMissense by position
axC = mm_axes(fig, 130, 64, 38, 32)
am = pd.read_csv(RES / "alphamissense_by_position.tsv", sep="\t")
axC.plot(am.pos, am.mean_am, color=PAL["ink2"], lw=0.5)
r = am[am.pos == 233].iloc[0]
axC.scatter([233], [r.mean_am], s=16, color=PAL["magenta"], lw=0, zorder=3)
axC.annotate("Arg233", (233, r.mean_am), xytext=(233, 1.09), textcoords="data", fontsize=6, ha="center",
             arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=3))
axC.set_xlim(1, am.pos.max())
axC.set_ylim(0, 1.15)
axC.set_yticks([0, 0.5, 1])
axC.set_xticks([1, 100, 200, 300])
axC.set_xlabel("SLC25A34 residue")
axC.set_ylabel("Mean AlphaMissense score")
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: rs3817269-A and SLC25A34 RNA across GTEx tissues
E = json.load(open(RES / "expression.json"))
eq = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
s = eq[eq.geneSymbol == "SLC25A34"].sort_values("nes").reset_index(drop=True)
axD = mm_axes(fig, 14, 11, 56, 33)
axD.axhline(0, color=PAL["ink"], lw=0.4)
axD.scatter(np.arange(len(s)), s.nes, s=7, color=PAL["blue"], lw=0, zorder=3)
xm = len(s) + 3
axD.scatter([xm], [E["dyn_Muscle_Skeletal"]["nes"]], s=12, facecolor="white", edgecolor=PAL["magenta"], lw=0.8, zorder=3)
axD.scatter([xm + 10], [E["sqtl_slc25a34_muscle"]["nes"]], s=12, marker="D", color=PAL["magenta"], lw=0, zorder=3)
axD.set_xticks([len(s) / 2 - 0.5, xm, xm + 10])
axD.set_xticklabels([f"{len(s)} tissues", "Muscle,\ntotal", "Muscle,\nsplicing"], fontsize=6)
axD.tick_params(axis="x", length=0)
axD.set_xlim(-1.5, xm + 12)
axD.set_ylim(-1.05, 0.75)
axD.set_ylabel("Effect of rs3817269-A\n(normalized effect size)")
style_axes(axD)
panel_letter(fig, axD, "D", dx_mm=-13)

# ---------------------------------------------------------------- E: R233W frequency by gnomAD population
fr = pd.read_csv(RES / "r233w_freq.tsv", sep="\t")
names = {"gnomADe:fin": "Finnish", "gnomADe:nfe": "Non-Finnish\nEuropean", "gnomADe:amr": "Admixed\nAmerican",
         "gnomADe:afr": "African", "gnomADe:mid": "Middle\nEastern", "gnomADe:eas": "East Asian",
         "gnomADe:asj": "Ashkenazi"}
fr = fr[fr.population.isin(names)].copy()
fr["pct"] = 100 * fr.frequency
fr = fr.sort_values("pct", ascending=True).reset_index(drop=True)
axE = mm_axes(fig, 92, 11, 24, 33)
axE.barh(range(len(fr)), fr.pct, height=0.65,
         color=[PAL["magenta"] if p == "gnomADe:fin" else PAL["mid"] for p in fr.population], lw=0)
axE.set_yticks(range(len(fr)))
axE.set_yticklabels([names[p] for p in fr.population], fontsize=5.5)
axE.set_xlim(0, 4.2)
axE.set_xticks([0, 2, 4])
axE.set_xlabel("R233W allele\nfrequency (%)")
style_axes(axE)
panel_letter(fig, axE, "E", dx_mm=-16)

# ---------------------------------------------------------------- F: FinnGen endpoints
FG = pd.read_csv(RES / "finngen.tsv", sep="\t")
lab = {"T2D": "Type 2 diabetes", "KELA_DIAB_INSUL_EXMORE": "Insulin-treated diabetes", "T2D_WIDE": "Type 2 diabetes, wide",
       "E4_OBESITY": "Obesity", "I9_HYPTENS": "Hypertension", "NAFLD": "Fatty liver disease",
       "E4_HYPERCHOL": "High cholesterol", "I9_CHD": "Coronary disease", "M13_GOUT": "Gout",
       "DM_NEPHROPATHY": "Diabetic kidney disease", "K11_LIVER": "Liver disease",
       "N14_CHRONKIDNEYDIS": "Chronic kidney disease"}
FG = FG.sort_values("p").reset_index(drop=True)
axF = mm_axes(fig, 140, 11, 28, 33)
for i, rr in FG.iterrows():
    y = len(FG) - 1 - i
    c = PAL["magenta"] if rr.endpoint in ("T2D", "KELA_DIAB_INSUL_EXMORE", "T2D_WIDE") else PAL["ink2"]
    axF.plot([rr.OR_lo, rr.OR_hi], [y, y], color=c, lw=0.8, solid_capstyle="butt")
    axF.scatter([rr.OR], [y], s=8, color=c, lw=0, zorder=3)
axF.axvline(1, color=PAL["ink"], lw=0.4)
axF.set_yticks(range(len(FG)))
axF.set_yticklabels([lab[e] for e in FG.endpoint][::-1], fontsize=5.5)
axF.set_xlim(0.8, 1.15)
axF.set_xticks([0.8, 0.9, 1.0, 1.1])
axF.set_xlabel("Odds ratio per R233W\nallele, FinnGen")
axF.set_ylim(-0.6, len(FG) - 0.4)
style_axes(axF)
panel_letter(fig, axF, "F", dx_mm=-24)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
