"""Figure 1: rs12572781-A raises N-acetyl-beta-alanine in CSF and brain and lowers it in plasma and urine.
Reads results/ and numbers.json only."""
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, SEQ_BLUE, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
COL = {"CNS": PAL["violet"], "plasma": PAL["blue"], "urine": PAL["sage"]}
Z = 1.959964

eff = {(r["study"], r["marker"]): r for r in csv.DictReader(open(RES / "marker_effects.tsv"), delimiter="\t")}
split = {(r["marker"], r["set"]): r for r in csv.DictReader(open(RES / "csf_split.tsv"), delimiter="\t")}
metsim = {(r["marker"], r["metabolite"]): r for r in csv.DictReader(open(RES / "metsim.tsv"), delimiter="\t")}


def row(study, m="A"):
    r = eff[(study, m)]
    return float(r["beta"]), float(r["se"])


# rows of the forest plots: (label, group, {metabolite: (beta, se) or None})
def ms(met):
    r = metsim[("A", met)]
    return float(r["beta"]), float(r["se"])


ROWS = [
    ("CSF, 6 cohorts", "CNS", {"NABA": row("CSF_NABA"), "NAT": row("CSF_NAT"), "NAAla": row("CSF_NAAla")}),
    ("  Wisconsin", "CNS", {"NABA": (float(split[("A", "Wisconsin")]["beta"]), float(split[("A", "Wisconsin")]["se"]))}),
    ("  other 5 cohorts", "CNS", {"NABA": (float(split[("A", "meta minus Wisconsin")]["beta"]),
                                        float(split[("A", "meta minus Wisconsin")]["se"]))}),
    ("Brain, 3 cohorts", "CNS", {"NABA": row("cortex_NABA"), "NAT": row("cortex_NAT"), "NAAla": row("cortex_NAAla")}),
    ("CLSA plasma", "plasma", {"NABA": row("CLSA_NABA"), "NAT": row("CLSA_NAT"), "NAAla": row("CLSA_NAAla")}),
    ("METSIM plasma", "plasma", {"NABA": ms("NABA"), "NAT": ms("NAT"), "NAAla": ms("NAAla")}),
    ("GCKD plasma", "plasma", {"NABA": row("GCKDp_NABA"), "NAT": row("GCKDp_NAT")}),
    ("Knight ADRC plasma", "plasma", {"NABA": row("Knight_NABA"), "NAT": row("Knight_NAT")}),
    ("GCKD urine", "urine", {"NABA": row("GCKDu_NABA"), "NAT": row("GCKDu_NAT")}),
]

fig = new_figure(height_mm=118)
W = 171.9

# ---------------- A: schematic ----------------
axA = mm_axes(fig, 3, 66, 44, 46)
axA.set_xlim(0, 44)
axA.set_ylim(0, 46)
axA.axis("off")
# chromosome segment with PTER and C1QL3 (gene lengths to scale; GENCODE v44)
axA.plot([1, 43], [40, 40], color=INK, lw=0.6)
axA.add_patch(Rectangle((6, 38.6), 30, 2.8, facecolor=PAL["light"], edgecolor=INK, lw=0.5))
axA.text(21, 43.2, gene("PTER"), ha="center", va="bottom", fontsize=6)
axA.add_patch(Rectangle((36, 38.6), 3.2, 2.8, facecolor=PAL["faint"], edgecolor=INK, lw=0.5))
axA.text(37.6, 43.2, gene("C1QL3"), ha="center", va="bottom", fontsize=6)
axA.plot([7.6, 7.6], [36.8, 42.2], color=PAL["magenta"], lw=1.2)
axA.text(1, 34.6, "rs12572781-A, common haplotype", ha="left", va="top", fontsize=6)
for x, lab, up, col in ((11, "CSF and brain", True, COL["CNS"]), (33, "plasma and urine", False, COL["plasma"])):
    axA.add_patch(Rectangle((x - 10, 2), 20, 21, facecolor="white", edgecolor=col, lw=0.8))
    axA.text(x, 25.5, lab, ha="center", va="bottom", fontsize=6)
    y0, y1 = (12.5, 20.5) if up else (20.5, 12.5)
    axA.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>", mutation_scale=8, color=col, lw=1.2))
    axA.text(x, 9.5, "N-acetyl-\nβ-alanine", ha="center", va="top", fontsize=6, linespacing=1.1)
panel_letter(fig, axA, "A", dx_mm=-2.5, dy_mm=-1)

# ---------------- B, C, D: forest plots ----------------
ys = np.arange(len(ROWS))[::-1].astype(float)
ys[1], ys[2] = ys[1] + 0.12, ys[2] + 0.24      # sub-rows of the CSF meta-analysis sit a little closer
ys[0] = ys[0]


def forest(ax, met, xlim, xticks, labels):
    style_axes(ax)
    for y, (lab, grp, d) in zip(ys, ROWS):
        v = d.get(met)
        if v is None:
            continue
        b, s = v
        sub = lab.startswith("  ")
        col = COL[grp]
        ax.plot([b - Z * s, b + Z * s], [y, y], color=col, lw=0.8, solid_capstyle="butt")
        ax.plot([b], [y], marker="o", ms=3.2 if not sub else 2.6, color=col if not sub else "white", mec=col, mew=0.8)
    ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_ylim(-0.6, len(ROWS) - 0.4)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0].strip() if not r[0].startswith("  ") else r[0].strip() for r in ROWS] if labels else [])
    if labels:
        for t, r in zip(ax.get_yticklabels(), ROWS):
            if r[0].startswith("  "):
                t.set_fontsize(5.5)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


axB = mm_axes(fig, 77, 70, 36, 41)
forest(axB, "NABA", (-0.2, 0.15), [-0.2, -0.1, 0, 0.1], True)
axB.set_xlabel("Effect on N-acetyl-β-alanine")
panel_letter(fig, axB, "B", dx_mm=-26)
axC = mm_axes(fig, 117, 70, 25, 41)
forest(axC, "NAT", (-0.2, 0.08), [-0.2, -0.1, 0], False)
axC.set_xlabel("N-acetyltaurine")
panel_letter(fig, axC, "C", dx_mm=-3)
axD = mm_axes(fig, 146, 70, 23, 41)
forest(axD, "NAAla", (-0.06, 0.06), [-0.05, 0, 0.05], False)
axD.set_xlabel("N-acetylalanine")
panel_letter(fig, axD, "D", dx_mm=-3)

# ---------------- E: CSF against CLSA effects across the region ----------------
reg = list(csv.DictReader(open(RES / "regional_effects.tsv"), delimiter="\t"))
bc = np.array([float(r["beta_csf"]) for r in reg])
bp = np.array([float(r["beta_clsa"]) for r in reg])
rA = np.array([float(r["r_with_A"]) if r["r_with_A"] != "NA" else np.nan for r in reg])
rD = np.array([float(r["r_with_D"]) if r["r_with_D"] != "NA" else np.nan for r in reg])
cls = np.full(len(reg), "other", dtype=object)
cls[(rA ** 2 >= 0.5)] = "A"
cls[(rD ** 2 >= 0.5)] = "D"
axE = mm_axes(fig, 13, 12, 42, 40)
style_axes(axE)
for c, col, z, lab in (("other", PAL["mid2"], 1, "other SNVs"), ("A", PAL["magenta"], 3, "r² ≥ 0.5 with rs12572781"),
                       ("D", PAL["blue"], 2, "r² ≥ 0.5 with rs1055338")):
    k = cls == c
    axE.scatter(bc[k], bp[k], s=5, color=col, lw=0, zorder=z, label=lab)
axE.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
axE.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
axE.set_xlabel("Effect in CSF")
axE.set_ylabel("Effect in CLSA plasma")
axE.set_xlim(-0.1, 0.1)
axE.set_ylim(-0.42, 0.66)
axE.set_yticks([-0.4, -0.2, 0, 0.2, 0.4])
axE.set_xticks([-0.1, -0.05, 0, 0.05, 0.1])
axE.set_xticklabels(["−0.1", "", "0", "", "0.1"])
axE.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.04), fontsize=5.5, handletextpad=0.1, borderaxespad=0.1)
panel_letter(fig, axE, "E", dx_mm=-11)

# ---------------- F: mirrored association along the region ----------------
pos = np.array([int(r["pos"]) for r in reg]) / 1e6
lpc = -np.log10(np.array([float(r["p_csf"]) for r in reg]))
lpp = -np.log10(np.array([float(r["p_clsa"]) for r in reg]))
axF = mm_axes(fig, 70, 12, 70, 40)
style_axes(axF)
for c, col, z in (("other", PAL["mid2"], 1), ("D", PAL["blue"], 2), ("A", PAL["magenta"], 3)):
    k = cls == c
    axF.scatter(pos[k], lpc[k], s=4, color=col, lw=0, zorder=z)
    axF.scatter(pos[k], -lpp[k], s=4, color=col, lw=0, zorder=z)
axF.axhline(0, color=INK, lw=0.5)
yt = [-40, -20, 0, 50, 100, 150, 200]
axF.set_yticks(yt)
axF.set_yticklabels([str(abs(v)) for v in yt])
axF.set_ylim(-48, 250)
axF.set_ylabel(r"−log$_{10}$ P")
axF.set_xlim(16.318, 16.565)
axF.set_xlabel("Chromosome 10 position (Mb)")
axF.text(16.322, 200, "CSF", ha="left", va="top", fontsize=6)
axF.text(16.322, -44, "CLSA plasma", ha="left", va="bottom", fontsize=6)
# genes (GENCODE v44): PTER chr10:16,436,943-16,513,745 (+); C1QL3 16,513,734-16,521,879 (-)
for s, e_, lab in ((16.436943, 16.513745, gene("PTER")), (16.513734, 16.521879, gene("C1QL3"))):
    axF.add_patch(Rectangle((s, 222), e_ - s, 9, facecolor=PAL["light"], edgecolor=INK, lw=0.4, zorder=0))
axF.text(16.43, 226.5, gene("PTER"), ha="right", va="center", fontsize=6)
axF.text(16.524, 226.5, gene("C1QL3"), ha="left", va="center", fontsize=6)
panel_letter(fig, axF, "F", dx_mm=-9)

# ---------------- G: sign agreement at the strongest CSF SNVs ----------------
axG = mm_axes(fig, 152, 12, 17, 40)
style_axes(axG)
st = N["regional"]["csf_vs_clsa"]
opp, n = st["n_opposite"], st["n_strong"]
axG.bar([0], [opp], width=0.65, color=PAL["violet_mid"], lw=0)
axG.bar([1], [n - opp], width=0.65, color=PAL["mid2"], lw=0)
axG.set_xticks([0, 1])
axG.set_xticklabels(["opposite", "same"], rotation=0)
axG.set_xlim(-0.6, 1.6)
axG.set_ylabel(r"SNVs with CSF P < 10$^{-30}$")
axG.set_xlabel("Sign in plasma")
panel_letter(fig, axG, "G", dx_mm=-10)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "pter-csf-plasma"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", site / "fig1.png")
print("fig1 written")
