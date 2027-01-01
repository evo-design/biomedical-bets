#!/usr/bin/env python3
"""Figure 1 for akr1a1-polyols: one haplotype, one coding change.

Reads results/ tables only. Writes analysis/akr1a1-polyols/figures/fig1.{pdf,png} and site/assets/figures/akr1a1-polyols/fig1.png.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "akr1a1-polyols" / "fig1.png"
KEY = 45566639
X0, X1 = 45.20, 46.35

reg = pd.read_csv(RES / "region_plot.tsv", sep="\t")
reg = reg[(reg.pos / 1e6 >= X0) & (reg.pos / 1e6 <= X1)]
ra = pd.read_csv(RES / "region_assoc.tsv", sep="\t")
hap = pd.read_csv(RES / "haplotype_variants.tsv", sep="\t")
genes = pd.read_csv(RES / "genes_region.tsv", sep="\t")
cat = pd.read_csv(RES / "catalog_haplotype_rows.tsv", sep="\t")
gtex = pd.read_csv(RES / "gtex_rs2229540.tsv", sep="\t")

BINS = [(-1, 0.2, PAL["mid2"]), (0.2, 0.5, PAL["blue_light"]), (0.5, 0.8, PAL["blue"]), (0.8, 1.01, PAL["violet"])]
C_KEY = PAL["magenta"]

fig = new_figure(height_mm=126)

# ------------------------------------------------------------------ A: Miami plot, erythritol up, ribitol down
axA = mm_axes(fig, 14, 82, 154, 38)
style_axes(axA)
for trait, sgn in (("erythritol", 1), ("ribitol", -1)):
    d = reg[reg.trait == trait]
    y = -np.log10(d.p_value) * sgn
    na = d.r2.isna()
    axA.scatter(d.pos[na] / 1e6, y[na], s=2.5, color=PAL["light"], lw=0, zorder=1, rasterized=True)
    for lo, hi, c in BINS:
        m = (d.r2 > lo) & (d.r2 <= hi)
        axA.scatter(d.pos[m] / 1e6, y[m], s=3.5 if lo < 0.8 else 5, color=c, lw=0, zorder=2 + (lo > 0.5),
                    rasterized=True)
    k = d[(d.pos == KEY) & (d.effect_allele == "G")]
    axA.scatter(k.pos / 1e6, -np.log10(k.p_value) * sgn, s=22, marker="D", color=C_KEY, edgecolor=INK, lw=0.4, zorder=5)
gw = -np.log10(5e-8)
for s in (1, -1):
    axA.axhline(gw * s, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0)
axA.axhline(0, color=INK, lw=0.5)
axA.set_xlim(X0, X1)
axA.set_ylim(-86, 30)
axA.set_yticks([-80, -60, -40, -20, 0, 20])
axA.set_yticklabels(["80", "60", "40", "20", "0", "20"])
axA.set_ylabel("−log10 p")
axA.tick_params(axis="x", labelbottom=False)
axA.text(X0 + 0.01, 27, "Erythritol", va="top", ha="left")
axA.text(X0 + 0.01, -83, "Ribitol", va="bottom", ha="left")
axA.text(KEY / 1e6, -78, "rs2229540", va="top", ha="center")
# r2 legend (lower right, where the plot is empty)
lx, ly = 46.12, -36
axA.text(lx - 0.012, ly, "r² with rs2229540", ha="left", va="center", fontsize=6)
for i, (lo, hi, c) in enumerate(BINS):
    lab = ["< 0.2", "0.2–0.5", "0.5–0.8", "≥ 0.8"][i]
    yy = ly - 8 - i * 7.5
    axA.scatter([lx], [yy], s=9, color=c, lw=0)
    axA.text(lx + 0.015, yy, lab, va="center", ha="left", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: genes and the r2 >= 0.9 haplotype
axB = mm_axes(fig, 14, 52, 154, 26)
axB.set_xlim(X0, X1)
axB.set_ylim(-4.1, 1.5)
for s_ in ("top", "right", "left"):
    axB.spines[s_].set_visible(False)
axB.set_yticks([])
axB.set_xlabel("Position on chromosome 1 (Mb, GRCh38)")
pc = genes[(genes.gene_type == "protein_coding") & (genes.end / 1e6 > X0) & (genes.start / 1e6 < X1)]
pc = pc[~pc.gene.str.startswith("ENSG") & ~pc.gene.str.contains("-") & (pc.gene != "P3R3URF")]
pc = pc[pc.start / 1e6 < X1 - 0.06].sort_values("start").reset_index(drop=True)
MB_PER_CHAR = 0.0120                      # label width at 5.5 pt on this axis
rows_end = [-1e9] * 4
for g in pc.itertuples():
    s0, e0 = max(g.start / 1e6, X0), min(g.end / 1e6, X1)
    lab_end = s0 + MB_PER_CHAR * len(g.gene)
    row = next((i for i, re_ in enumerate(rows_end) if s0 > re_ + 0.006), int(np.argmin(rows_end)))
    rows_end[row] = max(e0, lab_end)
    y = -0.55 - row * 0.95
    akr = g.gene == "AKR1A1"
    axB.plot([s0, e0], [y, y], color=C_KEY if akr else PAL["ink2"], lw=2.4 if akr else 1.6, solid_capstyle="butt")
    axB.text(s0, y - 0.2, gene(g.gene), ha="left", va="top", fontsize=5.5)
for v in hap.itertuples():
    coding = v.consequence == "missense"
    axB.plot([v.pos / 1e6] * 2, [0.25, 0.95], color=C_KEY if coding else PAL["violet"], lw=1.1 if coding else 0.7)
axB.text(KEY / 1e6, 1.05, "p.Asn52Ser", ha="center", va="bottom", fontsize=6)
axB.plot([hap.pos.min() / 1e6, hap.pos.max() / 1e6], [0.15, 0.15], color=PAL["violet_mid"], lw=0.6)
panel_letter(fig, axB, "B", dx_mm=-12, dy_mm=-1)

# ------------------------------------------------------------------ C: observed versus LD-predicted z
axC = mm_axes(fig, 16, 9, 31, 31)
style_axes(axC)
zk = {"erythritol": None, "ribitol": None}
key_row = ra[(ra.pos == KEY) & (ra.alt == "G")].iloc[0]
cols = {"erythritol": PAL["blue"], "ribitol": PAL["violet"]}
for trait in ("ribitol", "erythritol"):
    z_key = key_row[f"z_{trait}"]
    d = ra.dropna(subset=[f"z_{trait}"])
    exp = d.r * z_key
    axC.scatter(exp, d[f"z_{trait}"], s=3, color=cols[trait], lw=0, alpha=0.8, rasterized=True, label=trait.capitalize())
lim = (-20, 9)
axC.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axC.set_xlim(lim)
axC.set_ylim(lim)
axC.set_xticks([-20, -10, 0])
axC.set_yticks([-20, -10, 0])
axC.set_xlabel("Expected z (rs2229540 alone)")
axC.set_ylabel("Observed z")
axC.set_aspect("equal")
axC.legend(loc="upper left", markerscale=2.5, handletextpad=0.1, borderaxespad=0.0)
panel_letter(fig, axC, "C", dx_mm=-14)

# ------------------------------------------------------------------ D: AKR1A1 protein QTLs
axD = mm_axes(fig, 80, 11, 42, 27)
style_axes(axD)
prot = cat[cat["class"].str.startswith("AKR1A1 protein") & (cat.ser_haplotype_effect != "unknown")].copy()
# fluid as described in each paper, and the publication year of the cited paper (the catalog DATE column gives the
# online date, which differs for Thareja et al., 2022 online and 2023 in print)
fluid = {"Pietzner M": "Plasma", "Sun BB": "Plasma", "Thareja G": "Plasma", "Western D": "CSF", "He B": "Liver",
         "Emilsson V": "Serum"}
year = {"Pietzner M": 2021, "Sun BB": 2018, "Thareja G": 2023, "Western D": 2024, "He B": 2020, "Emilsson V": 2018}
prot["label"] = [f"{fluid[a]}, {a.split()[0]} {year[a]}" for a in prot["FIRST AUTHOR"]]
prot = prot.sort_values("mlog10p")
yy = np.arange(len(prot))
axD.barh(yy, prot.mlog10p, height=0.6, color=PAL["blue_light"], edgecolor=PAL["blue"], lw=0.4)
axD.set_yticks(yy)
axD.set_yticklabels(prot.label)
axD.set_xlabel("−log10 p (lower protein)")
axD.set_xlim(0, 380)
axD.set_xticks([0, 100, 200, 300])
panel_letter(fig, axD, "D", dx_mm=-31)

# ------------------------------------------------------------------ E: GTEx eQTL tissues by gene
axE = mm_axes(fig, 141, 11, 27, 27)
style_axes(axE)
per = gtex.groupby("geneSymbol").tissueSiteDetailId.nunique()
order = ["AKR1A1", "PRDX1", "PTCH2", "MAST2", "CCDC163"]
vals = [int(per.get(g, 0)) for g in order]
yy = np.arange(len(order))
axE.barh(yy, vals, height=0.6, color=[C_KEY if g == "AKR1A1" else PAL["mid2"] for g in order],
         edgecolor=[INK if g == "AKR1A1" else PAL["ink2"] for g in order], lw=0.4)
axE.set_yticks(yy)
axE.set_yticklabels([gene(g) for g in order])
for y_, v in zip(yy, vals):
    axE.text(v + 0.6, y_, str(v), va="center", ha="left", fontsize=6)
axE.set_xlim(0, 38)
axE.set_xlabel("GTEx tissues with eQTL")
panel_letter(fig, axE, "E", dx_mm=-14)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
