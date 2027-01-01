"""Figure 2: what P68L does besides lowering NT5C protein, and whether other NT5C variants move orotidine in proportion
to protein.

(A) blood mRNA (eQTLGen) z at P68L for every gene it is an eQTL for; (B) marginal and P68L-conditional z of the second
NT5C protein signal (rs78952063) and of the main NT5C mRNA eQTL (rs3736075); (C) orotidine z observed in CLSA against
the z predicted from each variant's NT5C protein z and the orotidine/protein ratio of P68L.

Reads results/ and numbers.json only. Writes figures/fig2.{pdf,png} and copies the PNG to the site.
"""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RESULTS, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
import figstyle as fs  # noqa: E402

PAL = fs.PAL
C_OTD, C_PROT, C_GREY = PAL["magenta"], PAL["violet"], PAL["mid"]
N = json.load(open(HERE / "numbers.json"))
eq = pd.read_csv(RESULTS / "eqtlgen_rows.tsv", sep="\t")

fig = fs.new_figure(62)

# ------------------------------------------------------------------ (A) eQTLGen genes at P68L
e = eq[eq.SNP == "rs11541956"].sort_values("z_aligned").reset_index(drop=True)
ax = fs.mm_axes(fig, 16, 10, 30, 46)
yy = np.arange(len(e))[::-1]
ax.barh(yy, e.z_aligned, color=[C_PROT if g == "NT5C" else C_GREY for g in e.GeneSymbol], height=0.65)
ax.set_yticks(yy)
ax.set_yticklabels([fs.gene(g) for g in e.GeneSymbol], fontsize=5.5)
ax.axvline(0, color=fs.INK, lw=0.4)
ax.set_xlim(-12, 12)
ax.set_xticks([-10, 0, 10])
ax.set_xlabel("blood mRNA z, P68L (A allele)")
fs.style_axes(ax)
fs.panel_letter(fig, ax, "A", dx_mm=-14, dy_mm=1)

# ------------------------------------------------------------------ (B) marginal and conditional z
groups = [("rs78952063-A", "rs78952063_A"), ("rs3736075-C", "rs3736075_C")]
ax = fs.mm_axes(fig, 64, 10, 44, 46)
xt, xl = [], []
for g, (lab, key) in enumerate(groups):
    for k, (trait, col) in enumerate((("olink_nt5c", C_PROT), ("clsa_otd", C_OTD))):
        x0 = g * 2.6 + k * 1.1
        m, c = N[f"marg_{key}_{trait}"], N[f"cond_{key}_{trait}_given_P68L"]
        ax.bar(x0 - 0.22, m, width=0.42, color=col)
        ax.bar(x0 + 0.22, c, width=0.42, facecolor="white", edgecolor=col, lw=0.6)
        xt.append(x0)
        xl.append("protein" if trait == "olink_nt5c" else "orotidine")
    ax.text(g * 2.6 + 0.55, 18, lab, ha="center", va="center", fontsize=6)
ax.axhline(0, color=fs.INK, lw=0.4)
ax.set_xticks(xt)
ax.set_xticklabels(xl, fontsize=5.5)
ax.set_ylim(-66, 22)
ax.set_yticks([-60, -40, -20, 0, 20])
ax.set_ylabel("z")
ax.bar([0], [0], color=C_GREY, label="marginal")
ax.bar([0], [0], facecolor="white", edgecolor=C_GREY, lw=0.6, label="given P68L")
ax.legend(loc="lower right", fontsize=5.5)
fs.style_axes(ax)
fs.panel_letter(fig, ax, "B", dx_mm=-12, dy_mm=1)

# ------------------------------------------------------------------ (C) allelic series
pts = [("rs9894744-A", N["series_pred_clsa_otd_z_rs9894744"], N["series_clsa_otd_z_rs9894744"], "filled"),
       ("rs3736075-C", N["series_pred_clsa_otd_z_rs3736075"], N["marg_rs3736075_C_clsa_otd"], "filled"),
       ("rs78952063-A given P68L", N["series_pred_clsa_otd_z_rs78952063_given_P68L"],
        N["cond_rs78952063_A_clsa_otd_given_P68L"], "open"),
       ("rs3736075-C given P68L", N["series_pred_clsa_otd_z_rs3736075_given_P68L"],
        N["cond_rs3736075_C_clsa_otd_given_P68L"], "open")]
ax = fs.mm_axes(fig, 126, 10, 44, 46)
lim = (-9, 10)
ax.plot(lim, lim, color=fs.INK, lw=0.5, ls=(0, (2, 2)))
ax.axhline(0, color=PAL["light"], lw=0.4, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.4, zorder=0)
offs = {"rs9894744-A": (0.5, -1.0, "left"), "rs3736075-C": (2.2, -3.6, "right"),
        "rs78952063-A given P68L": (-0.6, 0.0, "right"), "rs3736075-C given P68L": (0.6, 0.0, "left")}
for lab, p, o, kind in pts:
    ax.errorbar(p, o, yerr=1.96, fmt="none", ecolor=C_OTD, elinewidth=0.5, capsize=0)
    ax.plot(p, o, "o", ms=3.2, mec=C_OTD, mew=0.7, mfc=C_OTD if kind == "filled" else "white")
    dx, dy, ha = offs[lab]
    ax.text(p + dx, o + dy, lab.replace(" given", "\ngiven"), ha=ha, va="center", fontsize=5.5, linespacing=1.1)
ax.set_xlim(*lim)
ax.set_ylim(*lim)
ax.set_xticks([-5, 0, 5, 10])
ax.set_yticks([-5, 0, 5, 10])
ax.set_xlabel("orotidine z predicted from NT5C protein z")
ax.set_ylabel("orotidine z observed (CLSA)")
fs.style_axes(ax)
fs.panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=1)

fs.audit_text(fig)
out = HERE / "figures" / "fig2"
out.parent.mkdir(exist_ok=True)
fs.save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig2.png")
print("fig2 written")
