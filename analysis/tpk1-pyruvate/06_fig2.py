"""Figure 2: the alanine- and pyruvate-raising allele lowers TPK1, and TPK1 is the only gene whose QTLs colocalize.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "tpk1-pyruvate"
N = json.load(open(HERE / "numbers.json"))
CO = pd.read_csv(RES / "ot_coloc.tsv", sep="\t")
GT = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")

fig = new_figure(96)

# ------------------------------------------------------------------ A: schematic of the proposed route
axA = mm_axes(fig, 4, 50, 70, 40)
axA.set_xlim(0, 70)
axA.set_ylim(0, 40)
axA.axis("off")


def box(x, y, text, fc, w=14, h=5.5, italic=False):
    axA.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.3,rounding_size=1.2",
                                 fc=fc, ec="none", zorder=2))
    axA.text(x, y, text, ha="center", va="center", fontsize=6, style="italic" if italic else "normal", zorder=3)


def arrow(x1, y1, x2, y2, two=False):
    axA.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="<|-|>" if two else "-|>", mutation_scale=6,
                                  color=PAL["ink2"], lw=0.6, zorder=1, shrinkA=0, shrinkB=0))


box(9, 35, "Thiamine", PAL["light"])
box(37, 35, "TPP", PAL["blue_light"])
arrow(16.5, 35, 29.5, 35)
axA.text(23, 37.3, gene("TPK1"), ha="center", va="bottom", fontsize=6)
box(9, 20, "Alanine", PAL["magenta_light"])
box(37, 20, "Pyruvate", PAL["magenta_light"])
box(37, 5, "Lactate", PAL["light"])
box(63, 20, "Acetyl-CoA", PAL["light"], w=13)
arrow(29.5, 20, 16.5, 20, two=True)
arrow(37, 16.8, 37, 8.3, two=True)
arrow(44.5, 20, 56, 20)
axA.text(50.2, 21.6, "PDH", ha="center", va="bottom", fontsize=6)
axA.add_patch(FancyArrowPatch((40, 32), (50, 22.2), arrowstyle="-|>", mutation_scale=6, color=PAL["blue"], lw=0.6,
                              ls=(0, (2, 1.5)), zorder=1, connectionstyle="arc3,rad=-0.25"))
axA.text(62, 31, "TPP also serves\nBCKDH and OGDH", ha="center", va="center", fontsize=5.5)
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=0.5)

# ------------------------------------------------------------------ B: the T allele, from TPK1 to metabolites (z)
axB = mm_axes(fig, 104, 56, 64, 34)
U = N["ukb"]["measures"]
rows = [(f"{gene('TPK1')} RNA, blood", N["expression"]["eqtlgen_z"], PAL["blue"]),
        ("TPK1 protein, plasma", N["protein"]["z"], PAL["blue"]),
        ("Alanine, plasma", U["Alanine"]["z"], PAL["magenta"]),
        ("Pyruvate, plasma", U["Pyruvate"]["z"], PAL["magenta"]),
        ("Lactate, plasma", U["Lactate"]["z"], PAL["mid"])]
y = np.arange(len(rows))
axB.barh(y, [r[1] for r in rows], color=[r[2] for r in rows], height=0.6, lw=0)
axB.axvline(0, color=PAL["ink"], lw=0.4)
axB.set_yticks(y)
axB.set_yticklabels([r[0] for r in rows])
axB.set_ylim(len(rows) - 0.5, -0.5)
axB.set_xlim(-62, 14)
axB.set_xlabel("z per T allele of rs10232406")
axB.tick_params(axis="y", length=0)
style_axes(axB)
panel_letter(fig, axB, "B", dx_mm=-30)

# ------------------------------------------------------------------ C: Open Targets colocalizations by QTL type
q = CO[(CO.left_studyId == N["ot"]["alanine"]["study"]) & (CO.rightStudyType != "gwas")].copy()
types = [("eqtl", "Expression"), ("sceqtl", "Single-cell\nexpression"), ("pqtl", "Protein"), ("sqtl", "Splicing"),
         ("tuqtl", "Transcript\nusage")]
axC = mm_axes(fig, 14, 9, 76, 33)
rng = np.random.default_rng(11)
for i, (t, _) in enumerate(types):
    d = q[q.rightStudyType == t].sort_values(["h4", "rightLocusId"])
    xj = i + rng.uniform(-0.28, 0.28, len(d))
    col = np.where(d.betaRatioSignAverage < 0, PAL["blue"], PAL["magenta"])
    axC.scatter(xj, d.h4, s=4, color=col, lw=0, zorder=3)
axC.axhline(0.8, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)))
axC.set_xticks(range(len(types)))
axC.set_xticklabels([lab for _, lab in types], fontsize=6)
axC.tick_params(axis="x", length=0)
axC.set_xlim(-0.6, len(types) - 0.4)
axC.set_ylim(0, 1.05)
axC.set_ylabel(f"Posterior of a shared variant,\nalanine and {gene('TPK1')} QTL")
axC.scatter([], [], s=6, color=PAL["blue"], label="Opposite direction")
axC.scatter([], [], s=6, color=PAL["magenta"], label="Same direction")
axC.legend(loc="lower right", fontsize=6, handletextpad=0.1, borderaxespad=0.0, bbox_to_anchor=(1.0, 0.02))
style_axes(axC)
panel_letter(fig, axC, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: GTEx v8 TPK1 eQTL effect of the T allele
g = GT[(GT.variant == "rs10232406") & (GT.gene == "TPK1")].sort_values(["nes_T", "tissue"]).reset_index(drop=True)
axD = mm_axes(fig, 112, 9, 56, 33)
axD.scatter(np.arange(len(g)), g.nes_T, s=8, color=PAL["blue"], lw=0, zorder=3)
axD.axhline(0, color=PAL["ink"], lw=0.4)
axD.set_xticks([])
axD.set_xlim(-1, len(g))
axD.set_ylim(-0.8, 0.2)
axD.set_xlabel(f"{len(g)} GTEx tissues")
axD.set_ylabel(f"{gene('TPK1')} expression effect\nof T allele (NES)")
style_axes(axD)
panel_letter(fig, axD, "D", dx_mm=-14)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("fig2 written")
