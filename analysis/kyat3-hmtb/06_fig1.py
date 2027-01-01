"""Figure 1: the KYAT3 haplotype raises HMTB in every fluid read, with imidazole lactate, and little else.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

RES = HERE / "results"
num = json.load(open(HERE / "numbers.json"))
P = pd.read_csv(RES / "cohort_panel.tsv", sep="\t")
S = pd.read_csv(RES / "clsa_scan.tsv", sep="\t")
S = S[S.present].copy()

C_HMTB, C_IL, C_KGM, C_NULL, C_OTHER = PAL["magenta"], PAL["violet"], PAL["blue"], PAL["ink2"], PAL["mid"]


def minus(s):
    return str(s).replace("-", "\u2212")


fig = new_figure(112)

# ---------------------------------------------------------------- A: proposed reactions
ax = mm_axes(fig, 3, 58, 78, 48)
ax.set_xlim(0, 78)
ax.set_ylim(48, 0)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=0.5)


def box(x, y, w, h, text, fc, ls="-", fs=6.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=INK, lw=0.5, ls=ls))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)


def arrow(x0, y0, x1, y1, ls="-", color=INK, rad=0.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=color, ls=ls,
                                 shrinkA=0, shrinkB=0, connectionstyle=f"arc3,rad={rad}"))


bh = 5.4
# methionine salvage row
box(1, 3, 16, bh, "MTA", PAL["light"])
arrow(17, 3 + bh / 2, 24, 3 + bh / 2)
ax.text(20.5, 2.2, "salvage", ha="center", va="bottom", fontsize=5.5)
box(24, 3, 18, bh, "KMTB", PAL["light"], ls=(0, (2, 1.5)))
arrow(42, 3 + bh / 2, 59, 3 + bh / 2)
box(59, 3, 18, bh, "Methionine", PAL["light"])
ax.text(50.5, 2.2, "KYAT3", ha="center", va="bottom", fontsize=6.2)
# glutamine is the amino donor; it leaves as alpha-ketoglutaramate (measured)
ax.text(44.5, 12.6, "Gln", ha="right", va="center", fontsize=5.5)
ax.add_patch(FancyArrowPatch((45, 12.6), (57, 12.6), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=INK,
                             shrinkA=0, shrinkB=0, connectionstyle="arc3,rad=-0.95"))
box(57, 10.6, 15, bh, "α-KGM", PAL["blue_light"])
box(24, 15, 18, bh, "HMTB", PAL["magenta_light"])
arrow(33, 3 + bh, 33, 15)
ax.text(32, 11.7, "reduction", ha="right", va="center", fontsize=5.5)
# histidine row
box(1, 27, 16, bh, "Histidine", PAL["light"])
arrow(17, 27 + bh / 2, 24, 27 + bh / 2)
ax.text(20.5, 26.2, "transamination", ha="center", va="bottom", fontsize=5.5)
box(24, 27, 18, bh, "Imidazole-\npyruvate", PAL["light"], ls=(0, (2, 1.5)), fs=5.8)
arrow(42, 27 + bh / 2, 59, 27 + bh / 2)
ax.text(50.5, 26.2, "KYAT3", ha="center", va="bottom", fontsize=6.2)
box(59, 27, 18, bh, "Histidine", PAL["light"])
box(24, 39, 18, bh, "Imidazole lactate", PAL["violet_light"], fs=5.8)
arrow(33, 27 + bh, 33, 39)
ax.text(32, 35.7, "reduction", ha="right", va="center", fontsize=5.5)
ax.text(77, 46.5, "Dashed boxes, not measured", ha="right", va="bottom", fontsize=5.5)

# ---------------------------------------------------------------- B: HMTB across sample sets
sets = [("CLSA plasma", "CLSA plasma"), ("GCKD plasma", "GCKD plasma"), ("Knight plasma EUR", "Knight plasma, EUR"),
        ("Knight plasma AFR", "Knight plasma, AFR"), ("Knight CSF", "Cerebrospinal fluid")]
bx = mm_axes(fig, 117, 64, 50, 40)
style_axes(bx)
panel_letter(fig, bx, "B", dx_mm=-34)
h = P[P.trait == "HMTB"].set_index("sample_set")
for i, (k, lab) in enumerate(sets):
    z = float(h.loc[k, "z"])
    bx.barh([i], [z], height=0.55, color=C_HMTB, lw=0)
bx.set_yticks(range(len(sets)))
bx.set_yticklabels([s[1] for s in sets], fontsize=6)
bx.tick_params(axis="y", length=0)
bx.set_ylim(len(sets) - 0.5, -0.6)
bx.axvline(0, color=INK, lw=0.5)
bx.set_xlim(0, 33)
bx.set_xticks([0, 10, 20, 30])
bx.set_xlabel("HMTB, z per HMTB-raising allele")

# ---------------------------------------------------------------- C: CLSA scan
cx = mm_axes(fig, 30, 10, 52, 38)
style_axes(cx)
panel_letter(fig, cx, "C", dx_mm=-27)
lab_map = {"2-hydroxy-4-(methylthio)butanoic acid levels": ("HMTB", C_HMTB),
           "Imidazole lactate levels": ("Imidazole lactate", C_IL)}
for t in S.trait:
    if t not in lab_map and float(S.loc[S.trait == t, "p"].iloc[0]) < 0.05 / len(S):   # every Bonferroni hit is labeled
        lab_map[t] = (t.replace(" levels", "")[0].upper() + t.replace(" levels", "")[1:], C_NULL)
order = sorted(lab_map, key=lambda t: -float(S.loc[S.trait == t, "z"].iloc[0]))
for i, t in enumerate(order):
    z = float(S.loc[S.trait == t, "z"].iloc[0])
    cx.scatter([z], [i], s=14, color=lab_map[t][1], lw=0, zorder=3)
rest = S[~S.trait.isin(order)]
rng = np.random.default_rng(7)
yr = len(order) + 0.3 + rng.uniform(-0.3, 0.3, len(rest))
cx.scatter(rest.z, yr, s=3, color=C_OTHER, lw=0, zorder=2)
cx.set_yticks(list(range(len(order))) + [len(order) + 0.3])
cx.set_yticklabels([lab_map[t][0] for t in order] + [f"Other {len(rest):,} metabolites"], fontsize=6)
cx.tick_params(axis="y", length=0)
cx.set_ylim(len(order) + 0.9, -0.7)
cx.axvline(0, color=PAL["mid"], lw=0.5, zorder=1)
cx.set_xlim(-8, 33)
cx.set_xticks([0, 10, 20, 30])
cx.set_xlabel("z per HMTB-raising allele, CLSA plasma")

# ---------------------------------------------------------------- D: other metabolites across sample sets
dsets = [("CLSA plasma", "CLSA plasma"), ("GCKD plasma", "GCKD plasma"), ("GCKD urine", "GCKD urine"),
         ("Knight plasma EUR", "Knight plasma, EUR"), ("Knight plasma AFR", "Knight plasma, AFR"),
         ("Knight CSF", "Cerebrospinal fluid"), ("Knight brain", "Brain")]
traits = [("imidazole lactate", "Imidazole lactate", C_IL, "o", -0.24), ("alpha-ketoglutaramate", "\u03b1-Ketoglutaramate",
                                                                          C_KGM, "s", -0.08),
          ("kynurenate", "Kynurenate", C_NULL, "D", 0.08), ("methionine", "Methionine", C_OTHER, "^", 0.24)]
dx = mm_axes(fig, 117, 10, 50, 40)
style_axes(dx)
panel_letter(fig, dx, "D", dx_mm=-34)
for tr, lab, col, mk, dy in traits:
    t = P[P.trait == tr].set_index("sample_set")
    for i, (k, _) in enumerate(dsets):
        if k in t.index:
            dx.scatter([float(t.loc[k, "z"])], [i + dy], s=10, marker=mk, color=col, lw=0, zorder=3)
    dx.scatter([], [], s=10, marker=mk, color=col, lw=0, label=lab)
dx.set_yticks(range(len(dsets)))
dx.set_yticklabels([s[1] for s in dsets], fontsize=6)
dx.tick_params(axis="y", length=0)
dx.set_ylim(len(dsets) - 0.5, -0.6)
dx.axvline(0, color=PAL["mid"], lw=0.5, zorder=1)
dx.set_xlim(-12, 30)
dx.set_xticks([-10, 0, 10, 20, 30])
dx.set_xticklabels([minus(t) for t in [-10, 0, 10, 20, 30]])
dx.set_xlabel("z per HMTB-raising allele")
dx.legend(loc="lower right", fontsize=5.5, handletextpad=0.1, borderaxespad=0.2, labelspacing=0.2)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "kyat3-hmtb"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
