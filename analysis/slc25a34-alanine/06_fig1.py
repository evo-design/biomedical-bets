"""Figure 1: rare damaging SLC25A34 variants raise plasma alanine, and little else, in three sets of cohorts.
Reads results/ only."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "slc25a34-alanine"

AMINO = ["Alanine levels", "Glutamine levels", "Glycine levels", "Histidine levels", "Isoleucine levels",
         "Leucine levels", "Valine levels", "Phenylalanine levels", "Tyrosine levels",
         "Total concentration of branched-chain amino acids (leucine + isoleucine + valine)"]
ENERGY = ["Glucose levels", "Lactate levels", "Pyruvate levels", "Citrate levels", "3-Hydroxybutyrate levels",
          "Acetate levels", "Acetoacetate levels", "Acetone levels"]
OTHER = ["Creatinine levels", "Albumin levels", "Glycoprotein acetyls levels"]


def cls(t):
    if t in AMINO:
        return 0
    if t in ENERGY:
        return 1
    if t in OTHER:
        return 2
    low = t.lower()
    if any(k in low for k in ["fatty acid", "omega", "linoleic", "docosahexaenoic", "unsaturation", "saturated"]):
        return 3
    return 4


fig = new_figure(height_mm=100)

# ---------------------------------------------------------------- A: gene burden across 249 measures
axA = mm_axes(fig, 12, 58, 88, 37)
T = pd.read_csv(RES / "burden_by_trait.tsv", sep="\t")
T["cls"] = T.trait.map(cls)
rng = np.random.default_rng(7)
T = T.sort_values(["cls", "trait"]).reset_index(drop=True)
T["x"] = T.cls + rng.uniform(-0.32, 0.32, len(T))
zc = 4.89  # |z| for two-sided P = 1e-6
for lo in (-zc, zc):
    axA.axhline(lo, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axA.axhline(0, color=PAL["ink"], lw=0.4, zorder=1)
col = np.where(T.cls == 0, PAL["blue"], PAL["mid"])
isala = T.trait == "Alanine levels"
axA.scatter(T.x[~isala], T["z_M4b.0.005"][~isala], s=5, c=col[~isala], lw=0, zorder=2)
axA.scatter(T.x[isala], T["z_M4b.0.005"][isala], s=16, c=PAL["magenta"], lw=0, zorder=3)
a = T[isala].iloc[0]
axA.annotate("Alanine", (a.x, a["z_M4b.0.005"]), xytext=(6, -2), textcoords="offset points", fontsize=6, va="center")
for nm, lab in [("Citrate levels", "Citrate"), ("Pyruvate levels", "Pyruvate"), ("Glutamine levels", "Glutamine")]:
    rr = T[T.trait == nm].iloc[0]
    axA.annotate(lab, (rr.x, rr["z_M4b.0.005"]), xytext=(5, 0), textcoords="offset points", fontsize=6, va="center")
counts = T.groupby("cls").size()
labels = ["Amino\nacids", "Glucose, lactate,\nketone bodies", "Other\nsmall", "Fatty\nacids", "Lipoproteins\nand lipids"]
axA.set_xticks(range(5))
axA.set_xticklabels([f"{l}\n({counts[i]})" for i, l in enumerate(labels)], fontsize=6)
axA.tick_params(axis="x", length=0)
axA.set_xlim(-0.6, 4.6)
axA.set_ylim(-6, 8)
axA.set_ylabel(f"{gene('SLC25A34')} burden z,\nUK Biobank")
style_axes(axA)
panel_letter(fig, axA, "A", dx_mm=-11)

# ---------------------------------------------------------------- B: exome variants by class
axB = mm_axes(fig, 132, 58, 36, 37)
C = pd.read_csv(RES / "exwas_classes.tsv", sep="\t").set_index("class")
order = [("R233W", "R233W"), ("missense_damaging", "Other damaging\nmissense"), ("missense_benign", "Benign missense"),
         ("pLoF", "Loss of function"), ("synonymous", "Synonymous")]
cols = {"R233W": PAL["magenta"], "missense_damaging": PAL["blue"]}
for i, (k, lab) in enumerate(order):
    y = len(order) - 1 - i
    b, se = C.loc[k, "beta"], C.loc[k, "se"]
    c = cols.get(k, PAL["ink2"])
    axB.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=c, lw=0.9, solid_capstyle="butt")
    axB.scatter([b], [y], s=14, color=c, lw=0, zorder=3)
axB.axvline(0, color=PAL["ink"], lw=0.4)
axB.set_yticks(range(len(order)))
axB.set_yticklabels([f"{lab} ({int(C.loc[k, 'n_var'])})" for k, lab in order][::-1], fontsize=6)
axB.set_xlim(-0.12, 0.22)
axB.set_xticks([-0.1, 0, 0.1, 0.2])
axB.set_xlabel("Alanine (SD per allele)")
axB.set_ylim(-0.6, len(order) - 0.4)
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-29)

# ---------------------------------------------------------------- C: R233W alanine in three studies
axC = mm_axes(fig, 37, 11, 34, 31)
M = pd.read_csv(RES / "r233w_metabolites.tsv", sep="\t").set_index("trait")
V = pd.read_json(RES / "variants_summary.json", typ="series")
ex = V["ukb_exwas_r233w"]
rows = [("UK Biobank exomes", ex["beta"], ex["se"]),
        ("33 cohorts\nwithout UK Biobank", M.loc["alanine", "meta_beta"], M.loc["alanine", "meta_se"]),
        ("METSIM (Finland)", M.loc["alanine", "metsim_beta"], M.loc["alanine", "metsim_se"])]
for i, (lab, b, se) in enumerate(rows):
    y = len(rows) - 1 - i
    axC.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=PAL["magenta"], lw=0.9, solid_capstyle="butt")
    axC.scatter([b], [y], s=14, color=PAL["magenta"], lw=0, zorder=3)
axC.axvline(0, color=PAL["ink"], lw=0.4)
axC.set_yticks(range(len(rows)))
axC.set_yticklabels([r[0] for r in rows][::-1], fontsize=6)
axC.set_xlim(-0.02, 0.28)
axC.set_xticks([0, 0.1, 0.2])
axC.set_xlabel("Alanine per R233W allele (SD)")
axC.set_ylim(-0.6, len(rows) - 0.4)
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-25)

# ---------------------------------------------------------------- D: metabolite pattern
axD = mm_axes(fig, 92, 11, 76, 31)
mets = ["alanine", "pyruvate", "lactate", "glutamine", "glycine", "citrate", "glucose"]
labs = ["Alanine", "Pyruvate", "Lactate", "Glutamine", "Glycine", "Citrate", "Glucose"]
src = [("ukb_burden_z", "UK Biobank gene burden", PAL["blue"], "o", -0.22),
       ("meta_z", "33 cohorts, R233W", PAL["magenta"], "s", 0.0),
       ("metsim_z", "METSIM, R233W", PAL["sage"], "D", 0.22)]
# METSIM PheWeb rounds beta and SE to two significant figures, so z comes from the reported P, signed by beta
M["metsim_z"] = np.sign(M.metsim_beta) * stats.norm.isf(M.metsim_p / 2)
for lo in (-1.96, 1.96):
    axD.axhline(lo, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
axD.axhline(0, color=PAL["ink"], lw=0.4, zorder=1)
for colname, lab, c, mk, dx in src:
    ys = [M.loc[m, colname] for m in mets]
    axD.scatter(np.arange(len(mets)) + dx, ys, s=11, color=c, marker=mk, lw=0, zorder=3, label=lab)
axD.set_xticks(range(len(mets)))
axD.set_xticklabels(labs, fontsize=6)
axD.tick_params(axis="x", length=0)
axD.set_xlim(-0.6, len(mets) - 0.4)
axD.set_ylim(-4, 9)
axD.set_ylabel("z score")
axD.legend(loc="upper right", fontsize=6, ncol=1, handletextpad=0.2, borderaxespad=0.0)
style_axes(axD)
panel_letter(fig, axD, "D", dx_mm=-9)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
