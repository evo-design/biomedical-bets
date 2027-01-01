#!/usr/bin/env python3
"""Figure 2: the biochemical pattern of the risk allele (calcium and PTH up, phosphate down, kidney and vitamin D
markers unchanged), PTH across cohorts and at other calcium loci, and parathyroid chromatin at the two lead variants.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

R = A / "results"
N = json.load(open(A / "numbers.json"))
SITE = A.parents[1] / "site" / "assets" / "figures" / "parathyroid-1p32"
SIG, OTHER, CTRL = PAL["magenta"], PAL["ink2"], PAL["mid"]

fig = new_figure(height_mm=112)


def forest(ax, items, xlabel, xlim):
    n = len(items)
    for i, (lab, est, se, col, mk) in enumerate(items):
        y = n - 1 - i
        if est is None:
            continue
        ax.plot([est - 1.96 * se, est + 1.96 * se], [y, y], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
        ax.plot(est, y, marker=mk, ms=4.2, color=col, mec="none", zorder=3)
    ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.set_yticks(range(n))
    ax.set_yticklabels([it[0] for it in items][::-1])
    ax.set_ylim(-0.6, n - 0.4)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel)


# (A) Biochemical pattern (UK Biobank unless noted).
o, c, p = N["other"], N["calcium"], N["pth"]
ax = mm_axes(fig, 30, 64, 30, 42)
style_axes(ax)
items = [
    ("Calcium", c["ukb_eur"], SIG), ("PTH", p["ukb_olink"], SIG), ("Phosphate", N["phosphate"]["ukb"], SIG),
    ("Alkaline phosphatase", o["alp"], OTHER), ("Albumin", o["albumin"], OTHER), ("25-hydroxyvitamin D", o["vitd"], OTHER),
    ("Creatinine", o["creatinine"], OTHER), ("Cystatin C", o["cystatin_c"], OTHER), ("eGFR (MVP)", o["egfr_mvp"], OTHER),
]
forest(ax, [(l, d["beta"], d["se"], col, "o") for l, d, col in items], "SD per risk allele", (-0.12, 0.17))
ax.set_xticks([-0.1, 0, 0.1])
panel_letter(fig, ax, "A", dx_mm=-26)


# (B) PTH in three cohorts, their meta-analysis, and the assay's positive-control loci.
ax = mm_axes(fig, 92, 64, 30, 42)
style_axes(ax)
m = p["meta"]
ctl = p["controls"]
items = [
    ("UK Biobank (Olink)", p["ukb_olink"]["beta"], p["ukb_olink"]["se"], PAL["blue"], "o"),
    ("INTERVAL (SomaScan)", p["interval"]["beta"], p["interval"]["se"], PAL["blue"], "o"),
    ("BioVU (clinical assay)", p["biovu"]["beta"], p["biovu"]["se"], PAL["blue"], "o"),
    ("Meta-analysis", m["beta"], m["se"], PAL["blue_dark"], "D"),
    ("", None, None, None, None),
    (f"{gene('CYP24A1')} control", ctl["CYP24A1"]["beta"], ctl["CYP24A1"]["se"], CTRL, "s"),
    (f"{gene('CASR')} control", ctl["CASR"]["beta"], ctl["CASR"]["se"], CTRL, "s"),
    (f"{gene('RGS14')} control", ctl["RGS14"]["beta"], ctl["RGS14"]["se"], CTRL, "s"),
]
forest(ax, items, "PTH (SD per allele)", (-0.12, 0.32))
ax.set_xticks([-0.1, 0, 0.1, 0.2, 0.3])
ax.set_xticklabels(["\u22120.1", "0", "0.1", "0.2", "0.3"])
panel_letter(fig, ax, "B", dx_mm=-27)


# (C) PTH at the other serum-calcium loci (calcium-raising allele).
CL = pd.read_csv(R / "pth_at_calcium_leads.tsv", sep="\t")
CL = CL[CL.matched]
oth = CL[~CL.region_1p32]
lead = CL[CL.id == "1:51581471:C:T"].iloc[0]
ax = mm_axes(fig, 135, 64, 33, 42)
style_axes(ax)
ax.scatter(oth.calcium_beta_up, oth.pth_z, s=4, color=PAL["mid"], lw=0, zorder=2)
ax.scatter([lead.calcium_beta_up], [lead.pth_z], s=16, color=SIG, lw=0, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xscale("log")
ax.set_xlabel("Calcium (SD per raising allele)")
ax.set_ylabel("PTH z score")
ax.set_xticks([0.01, 0.03, 0.1, 0.3])
ax.set_xticklabels(["0.01", "0.03", "0.1", "0.3"])
ax.minorticks_off()
lim = max(abs(oth.pth_z).max(), abs(lead.pth_z)) * 1.08
ax.set_ylim(-lim, lim)
panel_letter(fig, ax, "C", dx_mm=-10)


# (D) Chromatin at the lead variants: ENCODE peaks in parathyroid adenoma and six other tissues, with genes.
W = pd.read_csv(R / "encode_window.tsv", sep="\t")
E = pd.read_csv(R / "encode_leads.tsv", sep="\t")
G = pd.read_csv(R / "genes_window.tsv", sep="\t")
x0, x1 = 50.956, 51.355
order = list(E.accession)
labels = []
for r in E.itertuples():
    if r.tissue == "parathyroid adenoma":
        labels.append(f"Parathyroid {r.mark}, {r.donor}" if isinstance(r.donor, str) and r.donor else f"Parathyroid {r.mark}")
    else:
        labels.append(f"{r.tissue[0].upper() + r.tissue[1:]} H3K27ac")
ax = mm_axes(fig, 36, 9, 88, 46)
style_axes(ax)
nt = len(order)
gene_h = 2.2
for i, acc in enumerate(order):
    y = nt - 1 - i + gene_h
    w = W[W.accession == acc]
    pt = acc in set(E[E.tissue == "parathyroid adenoma"].accession)
    col = SIG if pt else PAL["dusty"]
    smax = W.signal[W.accession == acc].max() if len(w) else 1.0   # bar height: signal relative to the window maximum
    for r in w.itertuples():
        hgt = 0.8 * r.signal / smax
        ax.add_patch(Rectangle((r.start / 1e6, y - 0.4), (r.end - r.start) / 1e6, max(hgt, 0.12), color=col, lw=0))
    ax.plot([x0, x1], [y - 0.4, y - 0.4], color=PAL["light"], lw=0.4, zorder=0)
lead_mb = N["lead_pos38"] / 1e6
ax.axvline(lead_mb, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
for g in G.itertuples():
    s, e = max(g.start / 1e6, x0), min(g.end / 1e6, x1)
    if e - s < 0.005:                         # genes barely entering the window are not drawn
        continue
    yy = 0.9
    ax.plot([s, e], [yy, yy], color=PAL["ink2"], lw=1.6, solid_capstyle="butt")
    xm = (s + e) / 2
    ax.text(xm, yy - 0.45, gene(g.gene), ha="center", va="top", fontsize=6)
ax.set_xlim(x0, x1)
ax.set_ylim(-0.4, nt + gene_h)
ax.set_yticks([nt - 1 - i + gene_h - 0.1 for i in range(nt)])
ax.set_yticklabels(labels, fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Chromosome 1 position (Mb, GRCh38)")
panel_letter(fig, ax, "D", dx_mm=-34)


# (E) Parathyroid RNA of the nearby genes (Human Protein Atlas consensus nTPM).
H = N["hpa_parathyroid_ntpm"]
genes = ["C1orf185", "CDKN2C", "RNF11", "TTC39A", "FAF1"]
ax = mm_axes(fig, 145, 14, 24, 36)
style_axes(ax)
yy = np.arange(len(genes))[::-1]
ax.barh(yy, [H[g] for g in genes], height=0.6, color=[PAL["mid"] if g == "C1orf185" else PAL["blue_light"] for g in genes],
        edgecolor="none")
ax.set_yticks(yy)
ax.set_yticklabels([gene(g) for g in genes])
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Parathyroid RNA (nTPM)")
ax.set_xlim(0, 70)
panel_letter(fig, ax, "E", dx_mm=-14)

audit_text(fig)
save(fig, str(A / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(A / "figures" / "fig2.png", SITE / "fig2.png")
print("fig2 written")
