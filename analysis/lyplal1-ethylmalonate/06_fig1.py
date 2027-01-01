"""Figure 1: at 1q41 the ethylmalonate-raising allele leaves four comparison metabolites unchanged, the pattern seen
at ECHDC1 (which acts on ethylmalonyl-CoA) and not at ACADS (which acts upstream, on butyryl-CoA).

Reads results/ only. Writes figures/fig1.{pdf,png} and copies the PNG to the site.
"""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle

from common import HERE, RESULTS, POS, WINDOW
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import figstyle as fs  # noqa: E402

PAL = fs.PAL
HIT, CTRL = PAL["magenta"], PAL["mid"]
L = json.load(open(RESULTS / "numbers_01.json"))

fig = fs.new_figure(112)

# ------------------------------------------------------------------ (A) schematic
ax = fs.mm_axes(fig, 3, 60, 64, 46)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")


def arrow(x0, y0, x1, y1, ls="-", color=fs.INK):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=color,
                                 linestyle=ls, shrinkA=0, shrinkB=0))


def metab(x, y, text, col):
    ax.scatter([x], [y], s=12, color=col, lw=0, zorder=3)
    ax.text(x + 3, y, text, ha="left", va="center", fontsize=6.5)


ax.text(3, 70, "butyryl-CoA", ha="left", va="center", fontsize=6.5)
ax.text(57, 70, "ethylmalonyl-CoA", ha="left", va="center", fontsize=6.5)
arrow(27, 74, 54, 74)
ax.text(40.5, 78, "ACC, PCC", ha="center", va="bottom", fontsize=6)
arrow(54, 66, 27, 66)
ax.text(40.5, 62, "ECHDC1", ha="center", va="top", fontsize=6)
arrow(10, 77, 10, 95)
ax.text(12.5, 87, "SCAD (ACADS)", ha="left", va="center", fontsize=6)
# products of butyryl-CoA
arrow(10, 63, 10, 46, color=PAL["ink2"])
metab(5, 39, "butyrylcarnitine", CTRL)
metab(5, 30, "butyrylglycine", CTRL)
# products of ethylmalonyl-CoA
arrow(64, 63, 64, 46, ls=(0, (3, 2)))
ax.text(66, 55, "LYPLAL1?", ha="left", va="center", fontsize=6.5)
metab(60, 39, "ethylmalonate", HIT)
arrow(92, 63, 89, 28, color=PAL["ink2"])
metab(60, 23, "methylsuccinate", CTRL)
metab(5, 9, "isobutyrylcarnitine (from valine)", CTRL)
fs.panel_letter(fig, ax, "A", dx_mm=0, dy_mm=0)

# ------------------------------------------------------------------ (B) regional association, CLSA plasma
reg = pd.read_csv(RESULTS / "clsa_region.tsv", sep="\t")
genes = pd.read_csv(RESULTS / "genes.tsv", sep="\t")
whr = pd.read_csv(RESULTS / "gwascat_whr_leads.tsv", sep="\t")
X0, W = 79, 90
ax = fs.mm_axes(fig, X0, 73, W, 33)
fs.style_axes(ax)
c = reg[reg.trait != "ethylmalonate"]
e = reg[reg.trait == "ethylmalonate"]
ax.scatter(c.pos / 1e6, -np.log10(c.p), s=1.6, color=CTRL, lw=0, zorder=2, rasterized=True)
ax.scatter(e.pos / 1e6, -np.log10(e.p), s=2.6, color=HIT, lw=0, zorder=3, rasterized=True)
lead = e[e.pos == POS].iloc[0]
ax.scatter([POS / 1e6], [-np.log10(lead.p)], s=18, facecolor="none", edgecolor=fs.INK, lw=0.6, zorder=4)
ax.annotate("rs12080335", (POS / 1e6, -np.log10(lead.p)), xytext=(5, 1), textcoords="offset points", fontsize=6,
            va="center")
ax.axhline(8, color=PAL["ink2"], lw=0.5, ls=(0, (4, 3)), zorder=1)
ax.plot([L["clsa_block_start"] / 1e6, L["clsa_block_end"] / 1e6], [17.4, 17.4], color=PAL["ink2"], lw=0.9,
        solid_capstyle="butt")
ax.set_xlim(WINDOW[0] / 1e6, WINDOW[1] / 1e6)
ax.set_ylim(0, 18.5)
ax.set_yticks([0, 5, 10, 15])
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylabel("−log10 p, CLSA plasma")
ax.scatter([], [], s=8, color=HIT, lw=0, label="ethylmalonate")
ax.scatter([], [], s=8, color=CTRL, lw=0, label="comparison metabolites")
ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.66), fontsize=6, markerscale=1.4)
fs.panel_letter(fig, ax, "B", dx_mm=-11)
# tracks: waist-to-hip ratio associations (GWAS Catalog) and genes (GENCODE v44; thin line: the longer LYPLAL1
# transcript in later Ensembl releases)
gx = fs.mm_axes(fig, X0, 58, W, 14)
gx.set_xlim(WINDOW[0] / 1e6, WINDOW[1] / 1e6)
gx.set_ylim(0, 1)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.scatter(whr.pos / 1e6, np.full(len(whr), 0.86), marker="|", s=18, color=PAL["sage"], lw=0.7)
gx.set_yticks([0.86, 0.5])
gx.set_yticklabels(["waist-hip ratio", "genes"], fontsize=6)
gx.tick_params(axis="y", length=0)
v44 = genes[genes.source == "GENCODE v44"].set_index("gene")
ens = genes[genes.source == "Ensembl"].set_index("gene")
for gname in ("LYPLAL1-DT", "LYPLAL1", "LYPLAL1-AS1"):
    r = v44.loc[gname]
    gx.plot([r.start / 1e6, r.end / 1e6], [0.5, 0.5], color=PAL["blue"] if gname == "LYPLAL1" else PAL["ink2"],
            lw=3 if gname == "LYPLAL1" else 1.8, solid_capstyle="butt")
    lab = ("← " + gname) if r.strand == "-" else (gname + " →")
    gx.text((r.start + r.end) / 2e6, 0.17, lab, ha="center", va="center", fontsize=6, style="italic")
r = ens.loc["LYPLAL1"]
gx.plot([v44.loc["LYPLAL1"].end / 1e6, r.end / 1e6], [0.5, 0.5], color=PAL["blue"], lw=0.8)
gx.axvline(POS / 1e6, color=fs.INK, lw=0.4, ls=(0, (2, 2)), ymin=0.3, ymax=1)
gx.set_xticks([219.0, 219.1, 219.2, 219.3, 219.4, 219.5])
gx.set_xlabel("Chromosome 1 position (Mb, GRCh38)")

# ------------------------------------------------------------------ (C) effect of rs12080335-C, z per cohort
idx = pd.read_csv(RESULTS / "locus_index_variant.tsv", sep="\t").set_index("file")
rows = [("clsa_ethylmalonate", "CLSA plasma", HIT), ("gckd_plasma_ethylmalonate", "GCKD plasma", HIT),
        ("knight_plasma_ethylmalonate", "Knight ADRC plasma", HIT), ("gckd_urine_ethylmalonate", "GCKD urine", HIT),
        ("knight_csf_ethylmalonate", "CSF, pooled cohorts", HIT),
        ("clsa_butyrylcarnitine", "butyrylcarnitine", CTRL), ("clsa_butyrylglycine", "butyrylglycine", CTRL),
        ("clsa_methylsuccinate", "methylsuccinate", CTRL), ("clsa_isobutyrylcarnitine", "isobutyrylcarnitine", CTRL)]
ypos = [0, 1, 2, 3, 4, 5.6, 6.6, 7.6, 8.6]
ax = fs.mm_axes(fig, 27, 9, 46, 38)
fs.style_axes(ax)
for y, (k, lab, col) in zip(ypos, rows):
    ax.barh(y, idx.loc[k, "z"], height=0.62, color=col, lw=0)
ax.set_yticks(ypos)
ax.set_yticklabels([r[1] for r in rows], fontsize=6)
ax.set_ylim(9.1, -0.6)
ax.set_xlim(-1.5, 9)
ax.set_xticks([0, 2, 4, 6, 8])
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_xlabel("z per C allele of rs12080335")
ax.legend(handles=[Patch(color=HIT, label="ethylmalonate"), Patch(color=CTRL, label="comparison, CLSA plasma")],
          loc="lower right", fontsize=6, handlelength=0.8)
fs.panel_letter(fig, ax, "C", dx_mm=-24)

# ------------------------------------------------------------------ (D) the same comparison at ACADS and ECHDC1
ot = pd.read_csv(RESULTS / "locus_other_loci.tsv", sep="\t").set_index("locus").loc[["ACADS", "ECHDC1", "LYPLAL1"]]
mets = [("z_ethylmalonate", "ethylmalonate"), ("clsa_butyrylcarnitine", "butyrylcarnitine"),
        ("clsa_butyrylglycine", "butyrylglycine"), ("clsa_methylsuccinate", "methylsuccinate"),
        ("clsa_isobutyrylcarnitine", "isobutyrylcarnitine")]
Z = np.array([[ot.loc[g, k] for g in ot.index] for k, _ in mets], dtype=float)
ax = fs.mm_axes(fig, 104, 9, 66, 38)
LEV = [2, 5, 20, 50]
COLS = [PAL["faint"]] + fs.SEQ_BLUE[0:4]
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]):
        # shade by the printed (one-decimal) value so that a cell labeled 2.0 is shaded as |z| >= 2
        col = COLS[sum(abs(round(Z[i, j], 1)) >= t for t in LEV)]
        ax.add_patch(Rectangle((j + 0.02, i + 0.04), 0.96, 0.92, color=col, lw=0))
        ax.text(j + 0.5, i + 0.5, f"{Z[i, j]:.1f}".replace("-", "−"), ha="center", va="center", fontsize=6)
ax.set_xlim(0, Z.shape[1])
ax.set_ylim(Z.shape[0], 0)
ax.set_xticks([j + 0.5 for j in range(Z.shape[1])])
ax.set_xticklabels([f"{fs.gene('ACADS')}\n{ot.loc['ACADS', 'rsid']}", f"{fs.gene('ECHDC1')}\n{ot.loc['ECHDC1', 'rsid']}",
                    f"{fs.gene('LYPLAL1')}\nrs12080335"], fontsize=6)
ax.set_yticks([i + 0.5 for i in range(Z.shape[0])])
ax.set_yticklabels([m[1] for m in mets], fontsize=6)
for s in ("top", "right", "bottom", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(length=0)
fs.panel_letter(fig, ax, "D", dx_mm=-24)

fs.audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
fs.save(fig, str(out / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "lyplal1-ethylmalonate"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
