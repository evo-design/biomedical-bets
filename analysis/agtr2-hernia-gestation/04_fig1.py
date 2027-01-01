#!/usr/bin/env python3
"""Figure 1: one Xq23 signal for inguinal hernia, prolonged pregnancy, and AGTR2 expression, with opposite effects on
hernia and gestation, concentrated in inguinal hernia and in men. Reads results/ only."""
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, LEAD_POS, REPO, RES, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

HI, LO, MID = PAL["magenta"], PAL["ink2"], PAL["mid"]
fig = new_figure(height_mm=118)

# ---- A: regional association tracks
reg = pd.read_csv(RES / "region_finngen.tsv", sep="\t")
eq = pd.read_csv(RES / "region_eqtl.tsv", sep="\t")
tracks = [("Inguinal hernia", reg[reg.endpoint == "K11_HERING"].rename(columns={"p": "pv"})),
          ("Prolonged pregnancy", reg[reg.endpoint == "O15_PREG_PROLONGED"].rename(columns={"p": "pv"})),
          (f"Uterus {gene('AGTR2')} eQTL", eq.rename(columns={"position": "pos", "pvalue": "pv"}))]
h, gap, y0 = 13.5, 2.5, 64
axes = []
for i, (lab, d) in enumerate(tracks):
    ax = mm_axes(fig, 14, y0 + (2 - i) * (h + gap), 88, h)
    style_axes(ax)
    x = d.pos / 1e6
    y = -np.log10(d.pv)
    lead = d.pos == LEAD_POS
    ax.plot(x[~lead], y[~lead], "o", ms=1.3, color=PAL["violet_mid"], mec="none", alpha=0.8, rasterized=True)
    ax.plot(x[lead], y[lead], "D", ms=3.0, color=HI, mec="none")
    ax.set_xlim(115.9, 116.2)
    ax.set_ylim(0, None)
    ax.text(115.905, ax.get_ylim()[1] * 0.97, lab, ha="left", va="top", fontsize=7)
    if i < 2:
        ax.set_xticklabels([])
    axes.append(ax)
axes[1].set_ylabel("−log10 P")
axes[2].set_xlabel("Position on chromosome X (Mb, GRCh38)")
axes[2].set_xticks([115.9, 116.0, 116.1, 116.2])
for ax in axes[:2]:
    ax.set_xticks([115.9, 116.0, 116.1, 116.2])
panel_letter(fig, axes[0], "A", dx_mm=-12)

# ---- B: hernia versus prolonged-pregnancy z-scores for the same alleles
hv = pd.read_csv(RES / "hernia_vs_prolonged.tsv", sep="\t")
ax = mm_axes(fig, 122, 64, 40, 45.5)
style_axes(ax)
lead = hv.pos == LEAD_POS
assoc = (hv.p_hernia < 1e-5) | (hv.p_prolonged < 1e-5)
ax.axhline(0, color=MID, lw=0.5, zorder=0)
ax.axvline(0, color=MID, lw=0.5, zorder=0)
ax.plot(hv.z_hernia[~lead & ~assoc], hv.z_prolonged[~lead & ~assoc], "o", ms=1.4, color=PAL["violet_mid"], mec="none",
        alpha=0.7, rasterized=True)
ax.plot(hv.z_hernia[~lead & assoc], hv.z_prolonged[~lead & assoc], "o", ms=1.4, color=PAL["violet"], mec="none",
        alpha=0.85, rasterized=True)
ax.plot(hv.z_hernia[lead], hv.z_prolonged[lead], "D", ms=3.0, color=HI, mec="none")
ax.set_xlabel("Inguinal hernia z")
ax.set_ylabel("Prolonged pregnancy z")
ax.set_xlim(-11.5, 11.5)
ax.set_ylim(-7, 7)
panel_letter(fig, ax, "B", dx_mm=-10)

# ---- C: FinnGen odds ratios per G allele at the lead variant
lead_t = pd.read_csv(RES / "finngen_lead.tsv", sep="\t").set_index("endpoint")
order = ["K11_HERING", "K11_UMBHER", "K11_VENTHER", "K11_FEMHER", "O15_PREG_PROLONGED", "O15_PRETERM"]
ax = mm_axes(fig, 34, 13, 26, 36)
style_axes(ax)
for yi, ph in enumerate(order):
    rr = lead_t.loc[ph]
    c = HI if ph in ("K11_HERING", "O15_PREG_PROLONGED", "O15_PRETERM") else LO
    ax.plot([rr.or_lo, rr.or_hi], [yi, yi], color=c, lw=0.8)
    ax.plot(rr["or"], yi, "o", ms=2.8, color=c, mec="none")
ax.axvline(1, color=MID, lw=0.5, zorder=0)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([lead_t.loc[p, "label"].replace("Preterm labor and delivery", "Preterm birth") for p in order])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(order) - 0.4, -0.6)
ax.set_xlim(0.88, 1.17)
ax.set_xticks([0.9, 1.0, 1.1])
ax.set_xlabel("FinnGen odds ratio per G")
panel_letter(fig, ax, "C", dx_mm=-32)

# ---- D: sex-specific inguinal hernia odds ratios (Choquet et al. 2022, Data S7)
sx = pd.read_csv(RES / "choquet_sex.tsv", sep="\t").set_index("sex")
ax = mm_axes(fig, 84, 13, 22, 36)
style_axes(ax)
for yi, s in enumerate(["men", "women"]):
    rr = sx.loc[s]
    ax.plot([rr.or_lo, rr.or_hi], [yi, yi], color=HI if s == "men" else LO, lw=0.8)
    ax.plot(rr["or"], yi, "o", ms=2.8, color=HI if s == "men" else LO, mec="none")
ax.axvline(1, color=MID, lw=0.5, zorder=0)
ax.set_yticks([0, 1])
ax.set_yticklabels(["Men", "Women"])
ax.tick_params(axis="y", length=0)
ax.set_ylim(1.6, -0.6)
ax.set_xlim(0.9, 1.07)
ax.set_xticks([0.9, 0.95, 1.0, 1.05])
ax.set_xticklabels(["0.9", "0.95", "1", "1.05"])
ax.set_xlabel("Hernia odds ratio per G")
panel_letter(fig, ax, "D", dx_mm=-16)

# ---- E: colocalization posteriors
c = pd.read_csv(RES / "coloc_abf.tsv", sep="\t")
tl = {"K11_HERING": "inguinal hernia", "K11_HERNIA": "any hernia", "O15_PREG_PROLONGED": "prolonged pregnancy",
      "O15_PRETERM": "preterm birth"}
rows = []
for t in ["uterus", "adrenal"]:
    for ph in ["K11_HERING", "O15_PREG_PROLONGED", "O15_PRETERM"]:
        x = c[(c.trait1 == f"{t}:AGTR2") & (c.trait2 == ph)].PP_H4.iloc[0]
        rows.append((f"{t.capitalize()} {gene('AGTR2')} × {tl[ph]}", [x], HI))
oth = c[c.kind == "other gene eQTL"]
rows.append(("Other genes' eQTLs × FinnGen traits", oth.PP_H4.tolist(), LO))
rows.append((f"Uterus × adrenal {gene('AGTR2')} eQTL", [c[c.kind == 'positive control'].PP_H4.iloc[0]], LO))
rows.append(("Inguinal hernia × prolonged pregnancy", [c[c.kind == 'trait pair'].PP_H4.iloc[0]], LO))
ax = mm_axes(fig, 145, 13, 22, 36)
style_axes(ax)
for yi, (lab, vals, col) in enumerate(rows):
    ax.plot(vals, [yi] * len(vals), "o", ms=2.4, color=col, mec="none", alpha=0.85)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows])
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(rows) - 0.4, -0.6)
ax.set_xlim(0, 1.02)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("Colocalization PP.H4")
panel_letter(fig, ax, "E", dx_mm=-37)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
