"""Figure 2: the IAA-R signal is separate from the PYCR3 K150N signal for S-1-pyrroline-5-carboxylate, a second
IAA-R signal also raises NAPRT, imidazoleacetate mirrors IAA-R across the locus, and the classic enzyme shares
salicylate sensitivity with human NAPRT but not aspirin sensitivity.

Reads results/, numbers.json and cited_numbers (literature values typed below with their sources). Writes
figures/fig2.{pdf,png} and copies the PNG to the site.
"""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RESULTS, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
import figstyle as fs  # noqa: E402

PAL = fs.PAL
C_M, C_C = PAL["mid"], PAL["magenta"]
N = json.load(open(HERE / "numbers.json"))
cond = pd.read_csv(RESULTS / "conditional.tsv", sep="\t")
mir = pd.read_csv(RESULTS / "mirror_points.tsv", sep="\t")

fig = fs.new_figure(100)


def dumbbell(ax, rows, col_marg, col_cond, legend_loc):
    y = np.arange(len(rows))[::-1]
    ax.plot([], [], "o", ms=3.4, color=col_marg, mec="none", label="marginal")
    ax.plot([], [], "o", ms=3.4, color=col_cond, mec="none", label="conditional")
    ax.legend(loc=legend_loc, fontsize=5.5, handlelength=0.6, handletextpad=0.3, borderaxespad=0.2)
    for yy, (lab, a, b) in zip(y, rows):
        ax.plot([a, b], [yy, yy], color=PAL["mid2"], lw=1.0, zorder=1)
        ax.plot([a], [yy], "o", ms=3.4, color=col_marg, mec="none", zorder=2)
        ax.plot([b], [yy], "o", ms=3.4, color=col_cond, mec="none", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    ax.axvline(0, color=fs.INK, lw=0.4)
    fs.style_axes(ax)


K = cond[cond.analysis == "lead_vs_K150N"].set_index("trait")
labs = [("csf_iaar", "IAA-R, spinal fluid"), ("brain_iaar", "IAA-R, brain"), ("clsa_iaar", "IAA-R, plasma"),
        ("csf_p5c", "P5C, spinal fluid"), ("clsa_p5c", "P5C, plasma")]

# ------------------------------------------------------------------ (A) at rs10094377, conditioning on K150N
ax = fs.mm_axes(fig, 30, 58, 32, 36)
dumbbell(ax, [(lab, K.loc[t, "z_lead_C"], K.loc[t, "z_lead_given_other"]) for t, lab in labs], C_M, C_C, "lower right")
ax.set_xlim(-15, 27)
ax.set_xlabel("z at rs10094377-C")
fs.panel_letter(fig, ax, "A", dx_mm=-28, dy_mm=1)

# ------------------------------------------------------------------ (B) at K150N, conditioning on rs10094377
ax = fs.mm_axes(fig, 70, 58, 26, 36)
dumbbell(ax, [(lab, K.loc[t, "z_other"], K.loc[t, "z_other_given_lead"]) for t, lab in labs], C_M, PAL["blue"], "upper left")
ax.set_yticklabels([])
ax.set_xlim(-27, 17)
ax.set_xlabel("z at K150N-G")
fs.panel_letter(fig, ax, "B", dx_mm=-4, dy_mm=1)

# ------------------------------------------------------------------ (C) two signals: which trait follows which
S = cond[cond.analysis == "lead_vs_sig2"].set_index("trait")
rows = [("csf_iaar", "IAA-R, spinal fluid"), ("eqtl_NAPRT", f"{fs.gene('NAPRT')} mRNA"),
        ("ukb_naprt_protein", "NAPRT protein"), ("eqtl_TIGD5", f"{fs.gene('TIGD5')} mRNA")]
ax = fs.mm_axes(fig, 130, 58, 38, 36)
y = np.arange(len(rows))[::-1]
v1 = [S.loc[t, "z_lead_given_other"] for t, _ in rows]
v2 = [S.loc[t, "z_other_given_lead"] for t, _ in rows]
ax.barh(y + 0.19, v1, height=0.36, color=PAL["violet"], label="signal 1 | 2")
ax.barh(y - 0.19, v2, height=0.36, color=PAL["violet_mid"], label="signal 2 | 1")
ax.set_xscale("log")
ax.set_xlim(1, 100)
ax.set_xticks([1, 3, 10, 30, 100])
ax.set_xticklabels(["1", "3", "10", "30", "100"])
ax.minorticks_off()
ax.set_yticks(y)
ax.set_yticklabels([r[1] for r in rows])
ax.set_xlabel("conditional z")
ax.legend(loc="lower right", fontsize=5.5, handlelength=0.8)
fs.style_axes(ax)
fs.panel_letter(fig, ax, "C", dx_mm=-30, dy_mm=1)

# ------------------------------------------------------------------ (D) substrate mirrors product
ax = fs.mm_axes(fig, 14, 10, 40, 36)
sel = (mir.z_iaa_gckdp.abs() >= 3) | (mir.z_iaar_clsa.abs() >= 3)
ax.scatter(mir.z_iaar_clsa[~sel], mir.z_iaa_gckdp[~sel], s=2.5, lw=0, color=PAL["light"])
ax.scatter(mir.z_iaar_clsa[sel], mir.z_iaa_gckdp[sel], s=3, lw=0, color=PAL["blue"])
ax.axhline(0, color=PAL["mid"], lw=0.4)
ax.axvline(0, color=PAL["mid"], lw=0.4)
ax.set_xlabel("z, IAA-R (plasma, CLSA)")
ax.set_ylabel("z, imidazoleacetate (plasma, GCKD)")
fs.style_axes(ax)
fs.panel_letter(fig, ax, "D", dx_mm=-11, dy_mm=1)

# ------------------------------------------------------------------ (E) inhibitor fingerprint (literature)
# Inhibition at 0.5 mM. Classic enzyme: partially purified rat-liver imidazoleacetate phosphoribosyltransferase,
# Moss et al. 1976, Table II (activity 49% of control with salicylate, 38% with aspirin). Human NAPRT: recombinant
# enzyme, Minazzato et al. 2023, Table 1 (salicylic acid 58%, acetylsalicylic acid 11%).
ax = fs.mm_axes(fig, 80, 10, 36, 36)
drugs = ["salicylate", "aspirin"]
classic = [51, 62]
human = [58, 11]
x = np.arange(2)
ax.bar(x - 0.19, classic, width=0.36, color=PAL["sage"], label="classic rat-liver enzyme")
ax.bar(x + 0.19, human, width=0.36, color=PAL["violet"], label="human NAPRT")
ax.set_xticks(x)
ax.set_xticklabels(drugs)
ax.set_ylim(0, 100)
ax.set_ylabel("inhibition at 0.5 mM (%)")
ax.legend(loc="upper left", fontsize=5.5, handlelength=0.8)
fs.style_axes(ax)
fs.panel_letter(fig, ax, "E", dx_mm=-11, dy_mm=1)

# ------------------------------------------------------------------ (F) GTEx: NAPRT eQTL at the lead in every tissue
gt = pd.read_csv(RESULTS / "gtex_rs10094377.tsv", sep="\t")
na = gt[gt.geneSymbol == "NAPRT"].sort_values("nes").reset_index(drop=True)
ax = fs.mm_axes(fig, 130, 10, 38, 36)
brain = na.tissueSiteDetailId.str.startswith("Brain")
ax.scatter(np.arange(len(na))[~brain], na.nes[~brain], s=5, lw=0, color=PAL["mid"], label="other tissues")
ax.scatter(np.arange(len(na))[brain], na.nes[brain], s=5, lw=0, color=C_C, label="brain")
ax.legend(loc="upper left", fontsize=5.5, handlelength=0.8, handletextpad=0.3)
ax.axhline(0, color=fs.INK, lw=0.4)
ax.set_xticks([])
ax.set_xlabel(f"{len(na)} GTEx tissues, ranked")
ax.set_ylabel(f"{fs.gene('NAPRT')} NES, C allele")
ax.set_ylim(-0.1, 2.0)
fs.style_axes(ax)
fs.panel_letter(fig, ax, "F", dx_mm=-11, dy_mm=1)

fs.audit_text(fig)
out = HERE / "figures" / "fig2"
fs.save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig2.png")
print("fig2 written")
