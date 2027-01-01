"""Figure 1: the gallstone-risk haplotype lowers a plasma intestinal epithelial module and shares its signal with
gallstone disease. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import HERE, MODULE, OTHER_EPI, RES, SUBSTRATES  # noqa: E402

REPO = HERE.parents[1]
N = json.loads((HERE / "numbers.json").read_text())
P = pd.read_csv(RES / "protein_effects.tsv", sep="\t")
G = pd.read_csv(RES / "gallstone_effects.tsv", sep="\t")
K = pd.read_csv(RES / "coloc.tsv", sep="\t")
X = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
COL = {"module": PAL["magenta"], "substrate": PAL["blue"], "other": PAL["mid"]}
LABEL = {"SLC51B": "SLC51B (OSTβ)", "EPCAM": "EpCAM", "TNFRSF10A": "TRAIL-R1", "TFRC": "TFRC (CD71)"}

fig = new_figure(height_mm=92)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 3, 50, 62, 38)
ax.set_xlim(0, 100)
ax.set_ylim(0, 60)
ax.axis("off")
ax.plot([4, 96], [50, 50], color=INK, lw=0.6)
# MARCHF8 is on the minus strand and WASHC2C on the plus strand (GENCODE v44); arrows point 5' to 3'
for x0, x1, name, col, minus in ((14, 44, "MARCHF8", PAL["magenta_light"], True),
                                 (58, 90, "WASHC2C", PAL["blue_light"], False)):
    if minus:
        pts = [[x0, 50], [x0 + 4, 47], [x1, 47], [x1, 53], [x0 + 4, 53]]
    else:
        pts = [[x0, 47], [x1 - 4, 47], [x1, 50], [x1 - 4, 53], [x0, 53]]
    ax.add_patch(Polygon(pts, closed=True, fc=col, ec=INK, lw=0.5))
    ax.text((x0 + x1) / 2 + (2 if minus else -2), 56, gene(name), ha="center", va="bottom", fontsize=6.5)
ax.plot([24, 24], [44, 47], color=INK, lw=0.6)
ax.plot([24], [43], marker="v", ms=3.5, color=PAL["magenta"], mec=INK, mew=0.4)
ax.text(24, 39, "rs11239528-G\nhaplotype", ha="center", va="top", fontsize=6)
ax.text(74, 43, "lower expression\nin gut and blood", ha="center", va="top", fontsize=6)
# enterocyte layer and plasma
ax.add_patch(FancyBboxPatch((8, 4), 40, 14, boxstyle="round,pad=0.5,rounding_size=2", fc=PAL["faint"],
                            ec=INK, lw=0.5))
ax.text(28, 11, "intestinal epithelium", ha="center", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((49, 11), (60, 11), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=INK))
ax.text(62, 15, "plasma OSTβ, EpCAM,\nGPA33 lower", ha="left", va="center", fontsize=6)
ax.text(62, 4, "gallstones more\ncommon", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-1)

# ---------------------------------------------------------------- B: forest of 26 plasma proteins
m = P[P.site == "MARCHF8"].set_index("protein")
order = (sorted(MODULE, key=lambda p: m.loc[p, "beta"]) + sorted(SUBSTRATES, key=lambda p: m.loc[p, "beta"])
         + sorted(OTHER_EPI, key=lambda p: m.loc[p, "beta"]))
ypos, y, prev = {}, 0.0, None
for p in order:
    g = m.loc[p, "group"]
    if prev is not None and g != prev:
        y += 0.9
    ypos[p] = y
    y += 1
    prev = g
ax = mm_axes(fig, 86, 9, 36, 75)
style_axes(ax)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
for p in order:
    r = m.loc[p]
    yy = ypos[p]
    ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [yy, yy], color=INK, lw=0.5, zorder=1)
    ax.plot(r.beta, yy, "o", ms=3.2, mfc=COL[r.group], mec=INK, mew=0.35, zorder=2)
ax.set_yticks([ypos[p] for p in order])
ax.set_yticklabels([LABEL.get(p, p) for p in order], fontsize=5.5)
ax.set_ylim(y - 0.4, -0.8)
ax.set_xlim(-0.1, 0.075)
ax.set_xticks([-0.1, -0.05, 0, 0.05])
ax.set_xticklabels(["−0.10", "−0.05", "0", "0.05"])
ax.set_xlabel("Effect of G allele on plasma level")
ax.tick_params(axis="y", length=0)
for grp, lab in (("module", "Module"), ("substrate", "MARCH8\nsubstrates"), ("other", "Other gut\nepithelial")):
    ps = [p for p in order if m.loc[p, "group"] == grp]
    ax.text(0.075, ypos[ps[0]] - 0.4, lab, ha="right", va="top", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-20)

# ---------------------------------------------------------------- C: gallstone disease at rs11239528-G
ax = mm_axes(fig, 141, 62, 26, 22)
style_axes(ax)
gg = N["gallstones"]["MARCHF8"]
rows = [("UK Biobank", gg["UKB"]), ("FinnGen", gg["FinnGen"])]
for i, (lab, r) in enumerate(rows):
    ax.plot([r["or_lo"], r["or_hi"]], [i, i], color=INK, lw=0.5)
    ax.plot(r["or"], i, "o", ms=3.5, mfc=PAL["magenta"], mec=INK, mew=0.35)
ax.axvline(1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks([0, 1])
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(1.6, -0.6)
ax.set_xlim(0.98, 1.15)
ax.set_xticks([1.0, 1.05, 1.1, 1.15])
ax.set_xticklabels(["1.00", "", "1.10", ""])
ax.set_xlabel("Gallstone odds ratio")
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "C", dx_mm=-16)

# ---------------------------------------------------------------- D: colocalisation
ax = mm_axes(fig, 16, 9, 46, 30)
style_axes(ax)
prots = ["SLC51B", "EPCAM", "GPA33", "S100A14"]
rng = np.random.default_rng(1)
for i, p in enumerate(prots):
    g = K[(K.protein == p) & (K.kind == "gallstone")].sort_values("other_studyLocusId")
    ax.scatter(i - 0.12 + rng.uniform(-0.09, 0.09, len(g)), g.h4, s=7, c=PAL["magenta"], edgecolors=INK,
               linewidths=0.3, zorder=2, label="Gallstone disease" if i == 0 else None)
    b = K[(K.protein == p) & (K.kind == "bile_acid_sulfate")].sort_values("other_trait")
    ax.scatter(i + 0.2 + np.array([-0.04, 0.04])[: len(b)], b.h4, s=9, marker="D", c="white",
               edgecolors=PAL["blue_dark"], linewidths=0.6, zorder=2, label="Sulfated bile acids" if i == 0 else None)
ax.axhline(0.8, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xticks(range(len(prots)))
ax.set_xticklabels([LABEL.get(p, p).replace(" (OSTβ)", "") for p in prots])
ax.set_xlim(-0.6, len(prots) - 0.4)
ax.set_ylim(0.75, 1.0)
ax.set_yticks([0.75, 0.8, 0.85, 0.9, 0.95, 1.0])
ax.set_ylabel("Shared-variant probability (H4)")
ax.legend(loc="lower left", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, ax, "D", dx_mm=-12)

# ---------------------------------------------------------------- E: GTEx v10 eQTLs
ax = mm_axes(fig, 143, 9, 25, 40)
style_axes(ax)
tis = ["Small_Intestine_Terminal_Ileum", "Colon_Transverse", "Colon_Sigmoid", "Liver", "Whole_Blood"]
tlab = ["Terminal ileum", "Transverse colon", "Sigmoid colon", "Liver", "Whole blood"]
for j, (g, col, dy) in enumerate((("WASHC2C", PAL["blue"], -0.15), ("MARCHF8", PAL["magenta"], 0.15))):
    for i, t in enumerate(tis):
        r = X[(X.gene == g) & (X.tissue == t)].iloc[0]
        ax.plot([r.nes - 1.96 * r.se, r.nes + 1.96 * r.se], [i + dy, i + dy], color=INK, lw=0.5)
        ax.plot(r.nes, i + dy, "o", ms=3.2, mfc=col, mec=INK, mew=0.35, label=gene(g) if i == 0 else None)
ax.axvline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(range(len(tis)))
ax.set_yticklabels(tlab)
ax.set_ylim(len(tis) + 0.3, -0.6)
ax.set_xlim(-0.8, 0.2)
ax.set_xticks([-0.8, -0.4, 0])
ax.set_xticklabels(["−0.8", "−0.4", "0"])
ax.set_xlabel("eQTL effect (GTEx)")
ax.tick_params(axis="y", length=0)
ax.legend(loc="lower left", bbox_to_anchor=(-0.02, -0.02), fontsize=5.5, handletextpad=0.2)
panel_letter(fig, ax, "E", dx_mm=-18)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "gallstone-gut-proteins"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("fig1 written")
