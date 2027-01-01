"""Figure 1: the TPK1 locus raises plasma alanine and pyruvate in UK Biobank, and the 33-cohort meta-analysis
without UK Biobank agrees. Reads results/ and numbers.json only."""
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
SITE = REPO / "site" / "assets" / "figures" / "tpk1-pyruvate"
N = json.load(open(HERE / "numbers.json"))

reg = pd.read_csv(RES / "ukb_region.tsv", sep="\t")
U = pd.read_csv(RES / "ukb_20_measures.tsv", sep="\t")
C = pd.read_csv(RES / "cohorts.tsv", sep="\t")
LEAD_A, LEAD_P = 144831518, 144851977

fig = new_figure(100)

# ------------------------------------------------------------------ A: regional association, alanine and pyruvate
x0, w = 14, 88
tracks = [("Alanine", 76, LEAD_A, "rs10232406"), ("Pyruvate", 55, LEAD_P, "rs7806443")]
axes = []
for t, y, lead, rs in tracks:
    ax = mm_axes(fig, x0, y, w, 17)
    d = reg[reg.measure == t]
    ax.scatter(d.pos / 1e6, d.mlog10p, s=2.5, color=PAL["mid"], lw=0, zorder=2)
    ld = d[d.pos == lead]
    ax.scatter(ld.pos / 1e6, ld.mlog10p, s=14, color=PAL["magenta"], lw=0, zorder=3)
    ax.text(lead / 1e6 + 0.012, float(ld.mlog10p.iloc[0]), rs, fontsize=6, va="center")
    ax.axhline(-np.log10(5e-8), color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(144.60, 145.10)
    ax.set_ylim(0, 17)
    ax.set_ylabel(f"{t}\n(−log$_{{10}}$ P)")
    style_axes(ax)
    axes.append(ax)
for ax in axes:
    ax.set_xticklabels([])
# gene track with the position axis: TPK1 (minus strand) runs off the left edge of the window
axg = mm_axes(fig, x0, 47, w, 6)
axg.set_xlim(144.60, 145.10)
axg.set_ylim(0, 1)
s, e = N["tpk1"]["start"] / 1e6, N["tpk1"]["end"] / 1e6
axg.plot([144.60, e], [0.55, 0.55], color=PAL["blue"], lw=2.2, solid_capstyle="butt")
axg.annotate("", xy=(144.602, 0.55), xytext=(144.64, 0.55),
             arrowprops=dict(arrowstyle="-|>", color=PAL["blue"], lw=0.6, mutation_scale=6))
axg.text(e + 0.008, 0.55, gene("TPK1"), fontsize=6, va="center")
style_axes(axg)
axg.spines["left"].set_visible(False)
axg.set_yticks([])
axg.set_xlabel("Chromosome 7 position (Mb)")
panel_letter(fig, axes[0], "A", dx_mm=-12)

# ------------------------------------------------------------------ B: 20 UK Biobank measures at rs10232406-T
u = U[U.variant == "rs10232406"].sort_values("z").reset_index(drop=True)
axB = mm_axes(fig, 128, 44, 40, 49)
cols = [PAL["magenta"] if m in ("Alanine", "Pyruvate") else (PAL["blue"] if p <= N["ukb"]["bonferroni"] else PAL["mid"])
        for m, p in zip(u.measure, u.p)]
axB.scatter(u.z, np.arange(len(u)), s=9, color=cols, lw=0, zorder=3)
axB.axvline(0, color=PAL["ink"], lw=0.4)
zb = 3.023  # two-sided P = 0.0025, Bonferroni for 20 measures
for v in (-zb, zb):
    axB.axvline(v, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)))
axB.set_yticks(np.arange(len(u)))
axB.set_yticklabels(u.measure, fontsize=5.5)
axB.set_ylim(-0.7, len(u) - 0.3)
axB.set_xlim(-6, 9)
axB.set_xlabel("z per T allele, UK Biobank")
axB.tick_params(axis="y", length=0)
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-27)

# ------------------------------------------------------------------ C: replication of alanine, pyruvate, lactate
axC = mm_axes(fig, 33, 8, 62, 27)
studies = [("UK Biobank", "o", PAL["blue"], True), ("33 cohorts", "s", PAL["magenta"], True), ("CLSA", "D", PAL["sage"], True)]
mets = ["Alanine", "Pyruvate", "Lactate"]
for i, m in enumerate(mets):
    for j, (s_, mk, col, _) in enumerate(studies):
        if s_ == "UK Biobank":
            r = u.set_index("measure").loc[m]
        else:
            r = C[(C.variant == "rs10232406") & (C.study == s_) & (C.measure == m)].iloc[0]
        y = i * 4 + j  # UK Biobank on top, in legend order
        axC.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [y, y], color=col, lw=0.9, solid_capstyle="butt")
        axC.scatter([r.beta], [y], marker=mk, s=12, color=col, lw=0, zorder=3, label=s_ if i == 0 else None)
axC.axvline(0, color=PAL["ink"], lw=0.4)
axC.set_yticks([i * 4 + 1 for i in range(3)])
axC.set_yticklabels(mets)
axC.tick_params(axis="y", length=0)
axC.set_ylim(11, -1)
axC.set_xlim(-0.05, 0.07)
axC.set_xlabel("Effect per T allele (SD)")
axC.legend(loc="upper right", fontsize=6, handletextpad=0.2, borderaxespad=0.0)
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-20)

# ------------------------------------------------------------------ D: keto acids of TPP-dependent enzymes (CLSA)
axD = mm_axes(fig, 132, 8, 36, 27)
kk = [("3-Methyl-2-oxobutyrate", "3-Methyl-2-\noxobutyrate"), ("3-Methyl-2-oxovalerate", "3-Methyl-2-\noxovalerate"),
      ("4-Methyl-2-oxopentanoate", "4-Methyl-2-\noxopentanoate"), ("Alpha-ketoglutarate", "α-Ketoglutarate")]
for i, (m, lab) in enumerate(kk):
    r = C[(C.variant == "rs10232406") & (C.study == "CLSA") & (C.measure == m)].iloc[0]
    col = PAL["sage"] if i < 3 else PAL["ink2"]
    axD.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [i, i], color=col, lw=0.9, solid_capstyle="butt")
    axD.scatter([r.beta], [i], marker="D", s=12, color=col, lw=0, zorder=3)
axD.axvline(0, color=PAL["ink"], lw=0.4)
axD.set_yticks(range(len(kk)))
axD.set_yticklabels([lab for _, lab in kk], fontsize=5.5)
axD.tick_params(axis="y", length=0)
axD.set_ylim(len(kk) - 0.4, -0.6)
axD.set_xlim(-0.05, 0.08)
axD.set_xlabel("Effect per T allele (SD)")
style_axes(axD)
panel_letter(fig, axD, "D", dx_mm=-27)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
