#!/usr/bin/env python3
"""Figure 1 for tada1-platelets: truncating TADA1 alleles go with larger, fewer platelets in UK Biobank.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, gene, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402
from common import TOP, SECOND  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "tada1-platelets" / "fig1.png"

C_KEY = PAL["magenta"]      # alleles with allele count >= 3 (allelic series) and platelet traits
C_OTHER = PAL["mid"]
C_POOL = PAL["violet"]
vt = pd.read_csv(RES / "variants_platelet.tsv", sep="\t")
bt = pd.read_csv(RES / "burden_blood_traits.tsv", sep="\t", dtype={"field": str})
gt = pd.read_csv(RES / "gnomad_ancestry.tsv", sep="\t")
PROT_LEN = N["protein_length"]

fig = new_figure(height_mm=100)

# ------------------------------------------------------------------ A: TADA1 protein with truncating alleles
axA = mm_axes(fig, 12, 61, 70, 31)
style_axes(axA)
mpv = vt[vt.trait == "mpv"].sort_values("protein_pos")
axA.set_yscale("log")
axA.set_xlim(-8, PROT_LEN + 8)
axA.set_ylim(0.32, 900)
base = 0.62
axA.add_patch(Rectangle((1, 0.42), PROT_LEN - 1, 0.2, facecolor=PAL["light"], edgecolor=INK, lw=0.5, zorder=2))
for r in mpv.itertuples():
    key = r.AC >= 3
    axA.plot([r.protein_pos, r.protein_pos], [base, r.AC], color=PAL["ink2"] if key else C_OTHER, lw=0.5, zorder=1)
    axA.scatter([r.protein_pos], [r.AC], s=16 if key else 9, color=C_KEY if key else C_OTHER, edgecolor=INK if key else "none",
                lw=0.4, zorder=3)
for vid in (TOP, SECOND):   # label the two most common alleles at their own position and allele count
    r = mpv[mpv.variant_id == vid].iloc[0]
    axA.text(r.protein_pos + 8, r.AC, r.label, ha="left", va="center", fontsize=6)
axA.set_yticks([1, 10, 100])
axA.set_yticklabels(["1", "10", "100"])
axA.minorticks_off()
axA.set_ylabel("Allele count")
axA.set_xticks([1, 100, 200, 300, PROT_LEN])
axA.set_xticklabels(["1", "100", "200", "300", str(PROT_LEN)])
axA.set_xlabel(f"{gene('TADA1')} amino acid position")
axA.scatter([], [], s=16, color=C_KEY, edgecolor=INK, lw=0.4, label="Allele count ≥ 3")
axA.scatter([], [], s=9, color=C_OTHER, label="Allele count < 3")
axA.legend(loc="upper right", bbox_to_anchor=(1.02, 1.1), fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: gene burden across blood-count traits
axB = mm_axes(fig, 96, 61, 46, 31)
style_axes(axB)
groups = [("Platelets", ["30080", "30090", "30100", "30110"]),
          ("Red cells", ["30010", "30020", "30030", "30040", "30050", "30060", "30070",
                         "30240", "30250", "30260", "30270", "30280", "30290", "30300"]),
          ("White cells", ["30000", "30120", "30130", "30140", "30150", "30180", "30190", "30200", "30210", "30220"])]
short = {"30080": "Count", "30090": "Plateletcrit", "30100": "MPV", "30110": "PDW"}
x, ticks = 0, []
z = bt.set_index("field").z
axB.axhspan(-1.96, 1.96, color=PAL["faint"], zorder=0, lw=0)
axB.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
for gname, fields in groups:
    fields = [f for f in fields if f in z.index]
    xs = np.arange(x, x + len(fields))
    for xi, f in zip(xs, fields):
        plt_ = f in short
        axB.plot([xi, xi], [0, z[f]], color=C_KEY if plt_ else C_OTHER, lw=0.8 if plt_ else 0.6, zorder=2)
        axB.scatter([xi], [z[f]], s=12 if plt_ else 6, color=C_KEY if plt_ else C_OTHER,
                    edgecolor=INK if plt_ else "none", lw=0.4, zorder=3)
        if plt_:
            off = 0.5 if z[f] > 0 else -0.5
            va = "bottom" if z[f] > 0 else "top"
            if f == "30090":
                axB.text(xi + 0.6, z[f], short[f], ha="left", va="center", fontsize=6)
            else:
                axB.text(xi + 0.6, z[f] + off * 0.2, short[f], ha="left", va="center", fontsize=6)
    ticks.append(((xs[0] + xs[-1]) / 2, gname))
    x += len(fields) + 2
axB.set_xticks([t[0] for t in ticks])
axB.set_xticklabels([t[1] for t in ticks])
axB.tick_params(axis="x", length=0)
axB.set_xlim(-1.5, x - 1.5)
axB.set_ylim(-7, 9.5)
axB.set_yticks([-6, -3, 0, 3, 6, 9])
axB.set_ylabel("Burden z (pLoF carriers)")
panel_letter(fig, axB, "B", dx_mm=-10)

# ------------------------------------------------------------------ C: UK Biobank and All of Us burden z
axC0 = mm_axes(fig, 153, 61, 16, 31)
style_axes(axC0)
tc = pd.read_csv(RES / "burden_two_cohorts.tsv", sep="\t")
axC0.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
for i, t in enumerate(["mpv", "plt"]):
    for j, (coh, col) in enumerate([("UK Biobank", C_KEY), ("All of Us", PAL["blue"])]):
        zz = tc[(tc.trait == t) & (tc.cohort == coh)].z.iloc[0]
        axC0.bar([i + (j - 0.5) * 0.36], [zz], width=0.34, color=col, edgecolor=INK, lw=0.4, zorder=2,
                 label=coh if i == 0 else None)
axC0.set_xticks([0, 1])
axC0.set_xticklabels(["MPV", "Count"])
axC0.tick_params(axis="x", length=0)
axC0.set_xlim(-0.6, 1.6)
axC0.set_ylim(-7, 13)
axC0.set_yticks([-6, -3, 0, 3, 6, 9])
axC0.set_ylabel("Burden z")
axC0.legend(loc="upper right", bbox_to_anchor=(1.12, 1.06), fontsize=6)
panel_letter(fig, axC0, "C", dx_mm=-9)

# ------------------------------------------------------------------ D, E: per-allele effects (forest plots)
order = vt[(vt.trait == "mpv") & (vt.AC >= 3)].sort_values("protein_pos")
rows = [(r.variant_id, f"{r.label} ({int(round(r.AC))})") for r in order.itertuples()]
yy = np.arange(len(rows) + 2)[::-1]


def forest(ax, trait, xlim, xticks, xlabel, labels):
    style_axes(ax)
    d = vt[vt.trait == trait].set_index("variant_id")
    ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
    for (vid, _), y in zip(rows, yy[:len(rows)]):
        b, s = d.loc[vid, "BETA"], d.loc[vid, "se"]
        lo, hi = b - 1.96 * s, b + 1.96 * s
        ax.plot([max(lo, xlim[0]), min(hi, xlim[1])], [y, y], color=PAL["ink2"], lw=0.6, zorder=1)
        ax.scatter([b], [y], s=6 + 30 * np.sqrt(d.loc[vid, "AC"] / 239), color=C_KEY, edgecolor=INK, lw=0.4, zorder=2)
        if lo < xlim[0]:
            ax.annotate("", xy=(xlim[0], y), xytext=(xlim[0] + 0.12, y),
                        arrowprops=dict(arrowstyle="-|>", color=PAL["ink2"], lw=0.6, mutation_scale=4))
        if hi > xlim[1]:
            ax.annotate("", xy=(xlim[1], y), xytext=(xlim[1] - 0.12, y),
                        arrowprops=dict(arrowstyle="-|>", color=PAL["ink2"], lw=0.6, mutation_scale=4))
    for k, y in (("lto", yy[-2]), ("all", yy[-1])):
        b, s = N[f"series_{trait}_{k}_beta"], N[f"series_{trait}_{k}_se"]
        lo, hi = b - 1.96 * s, b + 1.96 * s
        ax.fill([lo, b, hi, b], [y, y + 0.28, y, y - 0.28], color=C_POOL, ec=INK, lw=0.4, zorder=2)
    ax.axhline(yy[len(rows)] + 0.5, color=PAL["light"], lw=0.5)
    ax.set_ylim(yy[-1] - 0.7, yy[0] + 0.7)
    ax.set_yticks(yy)
    if labels:
        ax.set_yticklabels([r[1] for r in rows] + [f"Others pooled ({N['series_mpv_n_rest_ac3']})",
                                                   f"All pooled ({N['series_mpv_n_all']})"])
    else:
        ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xlabel(xlabel)


axC = mm_axes(fig, 37, 10, 36, 38)
forest(axC, "mpv", (-0.6, 1.6), [-0.5, 0, 0.5, 1, 1.5], "MPV effect (SD per allele)", True)
panel_letter(fig, axC, "D", dx_mm=-35)
axD = mm_axes(fig, 78, 10, 36, 38)
forest(axD, "plt", (-1.6, 0.8), [-1.5, -1, -0.5, 0, 0.5], "Platelet count effect (SD per allele)", False)
panel_letter(fig, axD, "E", dx_mm=-3)

# ------------------------------------------------------------------ F: p.Arg200Ter in gnomAD genomes by ancestry group
axE = mm_axes(fig, 143, 10, 24, 38)
style_axes(axE)
names = {"afr": "African", "amr": "Admixed American", "asj": "Ashkenazi Jewish", "eas": "East Asian",
         "fin": "Finnish", "nfe": "Non-Finnish European", "sas": "South Asian", "mid": "Middle Eastern"}
g = gt[(gt.allele == "top") & (gt.source == "genome")].set_index("group")
glab = [(k, names[k]) for k in sorted(g.index) if k in names and g.loc[k, "an"] >= 10000]   # groups with >= 10,000 alleles
ye = np.arange(len(glab))[::-1]
for (k, _), y in zip(glab, ye):
    ac, an = g.loc[k, "ac"], g.loc[k, "an"]
    p = ac / an
    zq = 1.96
    den = 1 + zq ** 2 / an
    cen = (p + zq ** 2 / (2 * an)) / den
    half = zq * np.sqrt(p * (1 - p) / an + zq ** 2 / (4 * an ** 2)) / den
    axE.barh([y], [1e4 * p], height=0.6, color=PAL["blue_light"], edgecolor=INK, lw=0.4, zorder=2)
    axE.plot([1e4 * max(cen - half, 0), 1e4 * (cen + half)], [y, y], color=INK, lw=0.6, zorder=3)
axE.set_yticks(ye)
axE.set_yticklabels([lab for _, lab in glab])
axE.tick_params(axis="y", length=0)
axE.set_xlim(0, 6)
axE.set_xticks([0, 2, 4, 6])
axE.set_xlabel("Per 10,000 alleles")
panel_letter(fig, axE, "F", dx_mm=-25)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("fig1 written")
