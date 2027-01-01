"""Figure 2: other MYL7 variants. Ultra-rare damaging missense variants lower heart rate like G118S, while a second
missense variant, N99S, raises it and drives the opposite-sign gene-level signal.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import json
import re
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

NUM = json.load(open(HERE / "numbers.json"))
L = json.load(open(RES / "lookups.json"))
C_G, C_N, C_R, C_O, C_S = PAL["magenta"], PAL["blue"], PAL["violet_mid"], PAL["mid"], PAL["wheat"]
aou = pd.read_csv(RES / "aou_eur_variants.tsv", sep="\t")
st = pd.read_csv(RES / "gene_level_strata.tsv", sep="\t")
az = pd.read_csv(RES / "az_gene_level_pulse.tsv", sep="\t")
vl = pd.read_csv(RES / "variant_level_n99s_g118s.tsv", sep="\t")
LEN = L["locus"]["MYL7_protein_length"]

fig = new_figure(100)

# ------------------------------------------------------------------ (A) per-variant heart-rate z along MLC2a (All of Us)
ax = mm_axes(fig, 13, 56, 88, 38)
style_axes(ax)
d = aou[aou.stratum.isin(["missense_AF<1e-4", "missense_1e-4<=AF<1e-3", "missense_AF>=1e-3", "pLoF"])].copy()
d["res"] = [int(m.group(1)) if (m := re.search(r"p\.[A-Za-z]{3}(\d+)", str(h))) else np.nan for h in d.hgvsp]
d = d.dropna(subset=["res"])
d["z"] = d.beta / d.se
g = d.variant_id == "chr7-44139807-C-T"
n = d.variant_id == "chr7-44140325-T-C"
rare = d.stratum == "missense_AF<1e-4"
other = ~(g | n | rare)
for mask, c, s_ in [(other, C_O, 7), (rare, C_R, 9), (n, C_N, 16), (g, C_G, 16)]:
    for x in d[mask].itertuples():
        ax.plot([x.res, x.res], [0, x.z], color=c, lw=0.6, zorder=2)
    ax.scatter(d[mask].res, d[mask].z, s=s_, color=c, lw=0, zorder=3)
ax.axhline(0, color=INK, lw=0.5, zorder=1)
for v in (-1.96, 1.96):
    ax.axhline(v, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=0)
zn, zg = float(d[n].z.iloc[0]), float(d[g].z.iloc[0])
ax.annotate("N99S", (99, zn), xytext=(99 + 5, zn), fontsize=6, va="center")
ax.annotate("G118S", (118, zg), xytext=(118 + 5, zg - 0.2), fontsize=6, va="center")
ax.set_xlim(0, LEN + 1)
ax.set_ylim(-4, 5.5)
ax.set_xticks([1, 25, 50, 75, 100, 125, 150, LEN])
ax.set_xlabel("MLC2a residue")
ax.set_ylabel("Heart-rate z score")
panel_letter(fig, ax, "A", dx_mm=-12)
# legend drawn with marks only
lx, ly = 8, 5.0
for i, (c, lab) in enumerate([(C_R, "missense, frequency below 1 in 10,000"), (C_O, "other missense or loss of function")]):
    ax.scatter([lx], [ly - 0.75 * i], s=9, color=c, lw=0)
    ax.text(lx + 4, ly - 0.75 * i, lab, fontsize=6, va="center")

# ------------------------------------------------------------------ (B) N99S and G118S by cohort
ax = mm_axes(fig, 140, 56, 28, 38)
style_axes(ax)
rows = [("N99S", "AstraZeneca 470k", "European", "UK Biobank (AZ)"), ("N99S", "Genebass", "EUR", "UK Biobank (Genebass)"),
        ("N99S", "All of Us", "EUR", "All of Us, European"), ("N99S", "All of Us", "AFR", "All of Us, African"), None,
        ("G118S", "AstraZeneca 470k", "European", "UK Biobank (AZ)"), ("G118S", "Genebass", "EUR", "UK Biobank (Genebass)"),
        ("G118S", "All of Us", "EUR", "All of Us, European")]
y, yt, yl = 0, [], []
for rr in rows:
    if rr is None:
        y -= 0.6
        continue
    var, src, anc, lab = rr
    x = vl[(vl.variant == var) & (vl.source == src) & (vl.ancestry == anc)].iloc[0]
    c = C_N if var == "N99S" else C_G
    ax.plot([x.beta - 1.96 * x.se, x.beta + 1.96 * x.se], [y, y], color=c, lw=0.8, zorder=2)
    ax.scatter([x.beta], [y], s=12, color=c, lw=0, zorder=3)
    yt.append(y)
    yl.append(lab)
    y -= 1
ax.axvline(0, color=INK, lw=0.5, zorder=1)
ax.set_yticks(yt)
ax.set_yticklabels(yl)
ax.tick_params(axis="y", length=0)
ax.set_ylim(y + 0.4, 0.6)
ax.set_xlim(-0.3, 1.2)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("Heart rate per allele (SD)")
ax.text(1.18, -1.5, "N99S", fontsize=6, ha="right", va="center")
ax.text(1.18, -5.6, "G118S", fontsize=6, ha="right", va="center")
panel_letter(fig, ax, "B", dx_mm=-30)

# ------------------------------------------------------------------ (C) pooled strata and collapsing models
ax = mm_axes(fig, 52, 9, 50, 36)
style_axes(ax)
items = [("Genebass", "missense_AF<1e-4", "Ultra-rare missense, Genebass", C_R),
         ("AoU_EUR", "missense_AF<1e-4", "Ultra-rare missense, All of Us", C_R),
         ("Genebass", "pLoF", "Loss of function, Genebass", C_O),
         ("AoU_EUR", "pLoF", "Loss of function, All of Us", C_O),
         ("Genebass", "synonymous", "Synonymous, Genebass", C_S),
         ("AoU_EUR", "synonymous", "Synonymous, All of Us", C_S), None,
         ("AZ", "raredmg", "AZ rare damaging", C_R), ("AZ", "raredmgmtr", "AZ rare damaging, constrained regions", C_R),
         ("AZ", "flexdmg", "AZ flexible damaging", C_R),
         ("AZ", "ptvraredmg", "AZ loss of function or rare damaging", C_R),
         ("AZ", "flexnonsynmtr", "AZ rare nonsynonymous", C_N)]
drawn = {it[1] for it in items if it is not None and it[0] == "AZ"}
if drawn != set(az[az.in_public_file].model):
    raise SystemExit(f"Fig. 2C must show every public AZ model: {sorted(set(az[az.in_public_file].model) ^ drawn)}")
y, yt, yl = 0, [], []
for it in items:
    if it is None:
        y -= 0.6
        continue
    src, key, lab, c = it
    if src == "AZ":
        x = az[az.model == key].iloc[0]
    else:
        x = st[(st.source == src) & (st.stratum == key)].iloc[0]
    ax.plot([x.beta - 1.96 * x.se, x.beta + 1.96 * x.se], [y, y], color=c, lw=0.8, zorder=2)
    ax.scatter([x.beta], [y], s=12, color=c, lw=0, zorder=3)
    yt.append(y)
    yl.append(lab)
    y -= 1
ax.axvline(0, color=INK, lw=0.5, zorder=1)
ax.set_yticks(yt)
ax.set_yticklabels(yl)
ax.tick_params(axis="y", length=0)
ax.set_ylim(y + 0.4, 0.6)
ax.set_xlim(-0.45, 0.45)
ax.set_xticks([-0.4, -0.2, 0, 0.2, 0.4])
ax.set_xticklabels(["−0.4", "−0.2", "0", "0.2", "0.4"])
ax.set_xlabel("Heart rate, pooled or per carrier (SD)")
panel_letter(fig, ax, "C", dx_mm=-46)

# ------------------------------------------------------------------ (D) who carries the AZ rare nonsynonymous variants
ax = mm_axes(fig, 132, 9, 36, 36)
style_axes(ax)
f = NUM["gene_level"]["az_flex"]
n99, tot = f["n99s_carriers"], f["carriers"]
ax.bar([0], [n99], width=0.6, color=C_N, lw=0)
ax.bar([0], [tot - n99], bottom=[n99], width=0.6, color=C_O, lw=0)
ax.text(0.4, n99 / 2, "N99S", fontsize=6, va="center")
ax.text(0.4, n99 + (tot - n99) / 2, f"{f['n_variants'] - 1} other\nvariants", fontsize=6, va="center")
ax.set_xlim(-0.6, 1.6)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylim(0, 1000)
ax.set_ylabel("Carriers in the AZ rare\nnonsynonymous model")
panel_letter(fig, ax, "D", dx_mm=-14)

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "myl7-heart-rate"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig2.png", site / "fig2.png")
print("wrote", out / "fig2.png")
