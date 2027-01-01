#!/usr/bin/env python3
"""Figure 1: heterozygous SLFN14 truncating variants lower platelet volume and raise reticulocytes.

Reads only results/ and numbers.json. Writes
figures/fig1.{pdf,png} and copies the PNG to the site.
"""
import csv
import json
import shutil

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from scipy import stats

from gb_common import AN, RES
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

N = json.loads((AN / "numbers.json").read_text())
D = N["derived"]


def tsv(name):
    with open(RES / name) as f:
        return list(csv.DictReader(f, delimiter="\t"))


fig = new_figure(height_mm=117)

# A: per-variant PDW effects along the protein -------------------------------------------------------------------
ax = mm_axes(fig, 14, 66, 94, 40)
style_axes(ax)
plen = N["canonical_protein_length"]
first_last = N["last_exon_first_codon"]
ax.add_patch(mpatches.Rectangle((first_last, -1.35), plen - first_last, 2.0, facecolor=PAL["faint"], lw=0, zorder=0))
ax.text((first_last + plen) / 2, 0.52, "Last exon", fontsize=5.5, ha="center", va="center")
var = [r for r in tsv("variants_30110.tsv") if float(r["ac"]) >= 3]
ax.axhline(0, color=PAL["mid"], lw=0.5)
ax.axhline(N["as_30110_all_beta"], color=PAL["violet"], lw=0.6, ls="--")
for r in var:
    x, y, ac = int(r["aa"]), float(r["beta"]), float(r["ac"])
    ax.plot([x, x], [0, y], color=PAL["mid"], lw=0.5, zorder=1)
    ax.scatter(x, y, s=3 + 1.0 * ac, color=PAL["violet"], edgecolor="white", lw=0.3, zorder=3)
    if r["hgvsp"].endswith(("p.Arg486Ter", "p.Tyr828Ter")):
        ax.text(x + 12, y - 0.02, r["hgvsp"].split(":")[-1], fontsize=5.5, ha="left", va="top")
# protein bar with the disease missense cluster and the pedigree frameshift
yb = 0.82
ax.add_patch(mpatches.Rectangle((1, yb - 0.06), plen - 1, 0.12, facecolor=PAL["light"], edgecolor=PAL["ink2"], lw=0.4,
                                clip_on=False))
ax.text(plen / 2, yb, "SLFN14 protein (canonical transcript)", fontsize=5.5, ha="center", va="center")
for x, lab, ha in ((219, "K218E, K219N, V220D\n(missense, large platelets)", "center"),
                   (853, "T853fs (pedigree,\nlarge platelets)", "center")):
    ax.plot([x], [yb + 0.12], marker="v", ms=3, color=PAL["ink2"], clip_on=False)
    ax.text(x, yb + 0.18, lab, fontsize=5.5, ha=ha, va="bottom")
ax.set_xlim(-5, plen + 10)
ax.set_ylim(-1.35, 1.0)
ax.set_yticks([-1, -0.5, 0, 0.5])
ax.set_xlabel("Amino-acid position")
ax.set_ylabel("PDW effect per allele (SD)")
ax.scatter([], [], s=3 + 1.0 * 10, color=PAL["violet"], label="Truncating (allele count 3 or more)")
ax.plot([], [], color=PAL["violet"], lw=0.6, ls="--", label="Pooled truncating effect")
ax.legend(loc="lower left", ncol=2, fontsize=5.5, bbox_to_anchor=(0.0, -0.02))
panel_letter(fig, ax, "A", dx_mm=-12, dy_mm=7.5)

# B: gene-burden z by mask ------------------------------------------------------------------------------------------
ax = mm_axes(fig, 122, 66, 48, 40)
style_axes(ax)
traits = [("30080", "Count"), ("30100", "MPV"), ("30110", "PDW"), ("30240", "Retic"), ("30020", "Hb"),
          ("30840", "Bili")]
masks = [("pLoF", "Truncating", PAL["violet"]), ("missenseLC", "Missense", PAL["violet_light"]),
         ("synonymous", "Synonymous", PAL["mid"])]
w = 0.26
for i, (mk, ml, col) in enumerate(masks):
    zs = [N[f"burden_{mk}_{c}_z"] for c, _ in traits]
    xs = np.arange(len(traits)) + (i - 1) * w
    ax.bar(xs, zs, width=w, color=col, edgecolor=PAL["ink2"] if mk == "missenseLC" else col, lw=0.3, label=ml)
ax.axhline(0, color=PAL["ink"], lw=0.5)
zt = float(stats.norm.isf(6.7e-7 / 2))
for y in (-zt, zt):
    ax.axhline(y, color=PAL["mid"], lw=0.4, ls=":")
ax.set_xticks(range(len(traits)))
ax.set_xticklabels([t for _, t in traits])
ax.set_ylim(-8, 9)
ax.set_yticks([-5, 0, 5])
ax.set_ylabel("Gene-burden z")
ax.legend(loc="upper left", fontsize=5.5, ncol=3, bbox_to_anchor=(-0.02, 1.06), columnspacing=0.8)
panel_letter(fig, ax, "B", dx_mm=-11, dy_mm=7.5)

# C: pooled per-allele effects on three indices, all exons vs last exon -------------------------------------------
ax = mm_axes(fig, 14, 12, 36, 38)
style_axes(ax)
tr = [("30110", "PDW"), ("30100", "MPV"), ("30240", "Retic")]
for i, (c, lab) in enumerate(tr):
    for off_, key, mfc in ((-0.13, "as_{c}_all", PAL["violet"]), (0.13, "lastexon_{c}", "white")):
        k = key.format(c=c)
        lo, hi = D[k + "_lo"], D[k + "_hi"]
        b = N[k + "_beta"]
        ax.plot([i + off_, i + off_], [lo, hi], color=PAL["violet"], lw=0.8)
        ax.plot(i + off_, b, "o", ms=3.4, mfc=mfc, mec=PAL["violet"], mew=0.7)
ax.axhline(0, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_xticks(range(len(tr)))
ax.set_xticklabels([t for _, t in tr])
ax.set_xlim(-0.6, len(tr) - 0.4)
ax.set_ylim(-0.85, 0.65)
ax.set_ylabel("Effect per allele (SD)")
ax.plot([], [], "o", ms=3.4, mfc=PAL["violet"], mec=PAL["violet"], label=f"All {N['as_30110_n_variants']} variants")
ax.plot([], [], "o", ms=3.4, mfc="white", mec=PAL["violet"], mew=0.7,
        label=f"Last exon only ({N['lastexon_30110_n']})")
ax.legend(loc="upper left", fontsize=5.5, bbox_to_anchor=(-0.02, 1.04))
panel_letter(fig, ax, "C", dx_mm=-12)

# D: leave-out checks, PDW -------------------------------------------------------------------------------------------
ax = mm_axes(fig, 85, 12, 36, 38)
style_axes(ax)
# the most carried usable variant, chosen as in gb_common.allelic_series (largest allele count, then smallest P)
largest = max((r for r in tsv("variants_30110.tsv") if r["usable"] == "True"), key=lambda r: (float(r["ac"]), -float(r["p"])))
if int(largest["aa"]) != N["as_30110_largest_aa"]:
    raise RuntimeError(f"most carried variant {largest['hgvsp']} does not match numbers.json as_30110_largest_aa")
fits = [("as_30110_all", f"All {N['as_30110_n_variants']} variants"),
        ("as_30110_drop_largest", f"Without {largest['hgvsp'].split(':')[-1]}"),
        ("as_30110_drop_two", "Without two strongest"),
        ("as_30110_dedup", "One per shared haplotype"),
        ("as_30110_ac3", "Allele count 3 or more"),
        ("earlier_30110", "Earlier exons only"),
        ("lastexon_30110", "Last exon only")]
for i, (f, _) in enumerate(fits):
    y = len(fits) - 1 - i
    ax.plot([D[f"{f}_lo"], D[f"{f}_hi"]], [y, y], color=PAL["violet"], lw=0.8)
    ax.plot(N[f"{f}_beta"], y, "o", ms=3.4, color=PAL["violet"])
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_yticks(range(len(fits)))
ax.set_yticklabels([lab for _, lab in fits][::-1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.8, 0.05)
ax.set_xticks([-0.75, -0.5, -0.25, 0])
ax.set_ylim(-0.6, len(fits) - 0.4)
ax.set_xlabel("Pooled PDW effect per allele (SD)")
panel_letter(fig, ax, "D", dx_mm=-34)

# E: linkage ceiling, PDW ------------------------------------------------------------------------------------------
ax = mm_axes(fig, 135, 12, 34, 38)
style_axes(ax)
ok = pd.read_csv(RES / "ld_region_30110.tsv", sep="\t", dtype=str)   # filtered by step 03
for c in ("pos", "af_EUR", "beta_EUR", "neglog10_pval_EUR"):
    ok[c] = pd.to_numeric(ok[c], errors="coerce")
g = json.loads((RES / "gene_grch37.json").read_text())
ax.scatter(ok["pos"] / 1e6, ok["beta_EUR"].abs(), s=1.2, color=PAL["mid"], lw=0)
ax.axhline(abs(N["as_30110_all_beta"]), color=PAL["violet"], lw=0.8, ls="--")
ax.axvspan(int(g["start"]) / 1e6, int(g["end"]) / 1e6, color=PAL["violet_light"], lw=0)
ax.text(int(g["start"]) / 1e6 - 0.95, abs(N["as_30110_all_beta"]) + 0.02, "Truncating, per allele", fontsize=5.5,
        ha="left", va="bottom")
ax.set_xlim((int(g["start"]) - 1e6) / 1e6, (int(g["end"]) + 1e6) / 1e6)
ax.set_ylim(0, 0.5)
ax.set_xlabel("Chromosome 17 (Mb, GRCh37)")
ax.set_ylabel("Common-variant PDW |effect| (SD)")
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
out = AN / "figures" / "fig1"
save(fig, str(out))
site = AN.parents[1] / "site" / "assets" / "figures" / AN.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("fig1 written")
