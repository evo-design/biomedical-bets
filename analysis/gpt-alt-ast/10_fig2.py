#!/usr/bin/env python3
"""Figure 2: fewer abnormal liver-test codes with flat liver-disease codes, the flag-rate illustration, and the
allele frequency by ancestry. Reads results/lookups.tsv and results/tests.json only."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
L = pd.read_csv(RES / "lookups.tsv", sep="\t")
T = json.loads((RES / "tests.json").read_text())
MVP, UG, PAN = "MVP African ancestry", "Uganda", "UK Biobank African ancestry"
HAP, LEAD, HAPC, ASTC = "rs73716220", "rs201082887", PAL["blue"], PAL["magenta"]


def g(cohort, trait, variant):
    m = L[(L.cohort == cohort) & (L.trait == trait) & (L.variant == variant)]
    assert len(m) == 1, (cohort, trait, variant)
    return m.iloc[0]


def ticks(ax, axis, vals):
    lab = [("−" + f"{abs(v):g}") if v < 0 else f"{v:g}" for v in vals]
    if axis == "x":
        ax.set_xticks(vals)
        ax.set_xticklabels(lab)
    else:
        ax.set_yticks(vals)
        ax.set_yticklabels(lab)


fig = new_figure(height_mm=56)
BOT, H = 11, 38

# ---------------------------------------------------------------- A: diagnosis codes in MVP
ax = mm_axes(fig, 38, BOT, 40, H)
codes = [("phe_573.7", "Abnormal liver function test"), ("phe_573.6", "Raised transaminases"),
         ("phe_571", "Chronic liver disease"), ("phe_571.5", "Non-alcoholic liver disease"),
         ("phe_571.51", "Cirrhosis"), ("phe_572", "Ascites"), ("phe_155.1", "Liver cancer")]
for i, (t, lab) in enumerate(codes):
    for k, (v, col, mk, off) in enumerate(((HAP, HAPC, "o", 0.15), ("rs738409", PAL["violet"], "D", -0.15))):
        r = g(MVP, t, v)
        ax.plot([r.ci_lo, r.ci_hi], [-i + off, -i + off], color=col, lw=0.8)
        ax.plot(r.beta, -i + off, mk, ms=3 if k == 0 else 2.6, color=col, mec="none")
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks([-i for i in range(len(codes))])
ax.set_yticklabels([lab for _, lab in codes])
ax.set_ylim(-len(codes) + 0.4, 0.6)
ax.set_xlim(-0.35, 0.55)
ticks(ax, "x", [-0.2, 0, 0.2, 0.4])
ax.set_xlabel("Diagnosis codes (log OR per allele)")
style_axes(ax)
hs = [plt.Line2D([], [], marker="o", ls="", ms=3, color=HAPC), plt.Line2D([], [], marker="D", ls="", ms=2.6, color=PAL["violet"])]
ax.legend(hs, ["Haplotype A", f"{gene('PNPLA3')} G"], loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2,
          fontsize=6, handletextpad=0.2, columnspacing=1.0, borderaxespad=0.2)
panel_letter(fig, ax, "A", dx_mm=-36)

# ---------------------------------------------------------------- B: illustration of flag rates
ax = mm_axes(fig, 95, BOT, 22, H)
ill = T["illustration_q10"]
vals = [100 * ill["frac_noncarrier"], 100 * ill["frac_het"], 100 * ill["frac_hom"]]
ax.bar([0, 1, 2], vals, width=0.62, color=[PAL["mid"], HAPC, PAL["blue_dark"]], lw=0)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["None", "One", "Two"])
ax.set_xlabel("Copies of A")
ax.set_ylabel("Above the ALT limit (%)")
ax.set_ylim(0, 12)
ax.set_yticks([0, 4, 8, 12])
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------------------------------------------------------- C: allele frequency by ancestry (gnomAD)
ax = mm_axes(fig, 141, BOT, 29, H)
gn = T["gnomad_genomes"]
grp = [("afr", "African"), ("asj", "Ashkenazi Jewish"), ("amr", "Admixed American"), ("nfe", "Non-Finnish European"),
       ("eas", "East Asian"), ("sas", "South Asian")]
for i, (k, lab) in enumerate(grp):
    ax.barh(-i, 100 * gn[k]["af"], height=0.6, color=HAPC if k in ("afr", "asj") else PAL["mid"], lw=0)
ax.set_yticks([-i for i in range(len(grp))])
ax.set_yticklabels([lab for _, lab in grp])
ax.set_ylim(-len(grp) + 0.4, 0.6)
ax.set_xlim(0, 8)
ax.set_xticks([0, 2, 4, 6, 8])
ax.set_xlabel("A allele frequency (%)")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-27)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig2"))
site = REPO / "site" / "assets" / "figures" / "gpt-alt-ast"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig2.png", site / "fig2.png")
print("wrote", out / "fig2.png")
