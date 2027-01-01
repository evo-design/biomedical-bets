"""Figure 1 of dsc3-preimplantation-lethality: the IMPC Dsc3 tm1b null reaches mid-gestation at Mendelian ratios,
unlike the published preimplantation-lethal tm1Pko null, and dies before weaning; humans homozygous for DSC3
truncations are alive.

    python3 -I analysis/dsc3-preimplantation-lethality/04_fig1.py

Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/.
"""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

SLUG = "dsc3-preimplantation-lethality"
A = REPO / "analysis" / SLUG
R = A / "results"
N = json.loads((A / "numbers.json").read_text())
V = pd.read_csv(R / "impc_viability.tsv", sep="\t")
G = N["gnomad"]
C_H, C_HET, C_WT = PAL["magenta"], PAL["violet_mid"], PAL["mid"]

fig = new_figure(height_mm=66)
labels = ["Before\nimplantation", "E12.5", "E14.5\u2013\nE15.5", "E18.5", "Before\nweaning"]

# ---------------------------------------------------------------- A: homozygous share by stage, two nulls
XS = [0, 1.5, 2.5, 3.5, 4.5]
ax = mm_axes(fig, 13, 13, 48, 44)
style_axes(ax)
ax.axhline(25, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.add_patch(mpatches.Rectangle((-0.7, 0), 1.4, 60, color=PAL["light"], lw=0, zorder=0))
ax.text(0, 31, "tm1Pko (MGI)\nhomozygotes\nall die before\nimplantation", ha="center", va="bottom", fontsize=4.8,
        linespacing=1.2)
ax.plot(0, 0, marker="x", ms=4, color=PAL["ink"], mew=0.8, zorder=3, clip_on=False)
for x, r in zip(XS[1:], V.itertuples()):
    ax.plot([x, x], [100 * r.hom_ci_lo, 100 * r.hom_ci_hi], color=C_H, lw=0.8, zorder=2)
    ax.plot(x, 100 * r.hom_frac, "o", ms=3.5, color=C_H, mec="none", zorder=3, clip_on=False)
    if r.hom > 0:
        ax.text(x + 0.12, 100 * r.hom_frac, f"{r.hom}/{r.total}", ha="left", va="center", fontsize=5)
    else:
        ax.text(x, 100 * r.hom_ci_hi + 1.5, f"{r.hom}/{r.total}", ha="center", va="bottom", fontsize=5)
ax.set_xlim(-0.75, 5.1)
ax.set_ylim(0, 60)
ax.set_xticks(XS)
ax.set_xticklabels(labels, fontsize=5.5)
ax.tick_params(axis="x", length=0)
ax.set_ylabel("Homozygous (%)")
ax.text(3.0, 59, "tm1b (IMPC) with 95% CI", ha="center", va="top", fontsize=5)

# ---------------------------------------------------------------- B: genotype counts by stage (tm1b)
axb = mm_axes(fig, 73, 13, 32, 44)
style_axes(axb)
x = range(len(V))
bottom = [0] * len(V)
for col, lab, c in (("wt", "Wild type", C_WT), ("het", "Heterozygous", C_HET), ("hom", "Homozygous", C_H)):
    axb.bar(x, V[col], bottom=bottom, color=c, width=0.7, lw=0, label=lab)
    bottom = [b + v for b, v in zip(bottom, V[col])]
for i, r in enumerate(V.itertuples()):
    axb.text(i, r.total + 1.2, f"{r.total}", ha="center", va="bottom", fontsize=5)
axb.set_xticks(list(x))
axb.set_xticklabels(labels[1:], fontsize=5.5)
axb.tick_params(axis="x", length=0)
axb.set_ylim(0, 85)
axb.set_ylabel("tm1b offspring genotyped")
axb.legend(loc="upper right", fontsize=5, borderaxespad=0.0, handlelength=0.8)

# ---------------------------------------------------------------- C: human DSC3 with homozygous truncations
axc = mm_axes(fig, 113, 8, 57, 52)
L = G["length"]
axc.set_xlim(-20, L + 20)
axc.set_ylim(0, 10)
axc.axis("off")
y0 = 2.6
axc.add_patch(mpatches.Rectangle((1, y0 - 0.3), L - 1, 0.6, color=PAL["mid2"], lw=0))
for f in G["features"]:
    if f["type"] == "Domain":
        axc.add_patch(mpatches.Rectangle((f["start"], y0 - 0.7), f["end"] - f["start"], 1.4, color=PAL["blue_light"],
                                         lw=0))
tm0, tm1 = G["tm"]
axc.add_patch(mpatches.Rectangle((tm0, y0 - 0.9), tm1 - tm0, 1.8, color=PAL["ink2"], lw=0))
doms = [f for f in G["features"] if f["type"] == "Domain"]
axc.text((doms[0]["start"] + doms[-1]["end"]) / 2, y0 - 1.1, "five cadherin repeats", ha="center", va="top", fontsize=5)
axc.text(tm1, y0 - 1.1, "membrane", ha="center", va="top", fontsize=5)
axc.text(1, y0 - 1.1, "1", ha="center", va="top", fontsize=5)
axc.text(L, y0 - 1.1, f"{L}", ha="center", va="top", fontsize=5)
axc.text(L / 2, 0.0, "DSC3 residue", ha="center", va="bottom", fontsize=5.5)
AA = {"Ala": "A", "Gly": "G", "Leu": "L", "Lys": "K", "Ter": "*"}


def short(h):
    out = h.replace("p.", "")
    for k, v in AA.items():
        out = out.replace(k, v)
    return out


items = []
for a in G["alleles"]:
    name = short(a["hgvsp"]) if a["hgvsp"] else a["hgvsc"]
    items.append((a["residue"], name, f"n = {a['hom']}" + (", NMD escape" if "escapes" in a["nmd"] else ""), True))
pub = G["published_leu710"]
items.append((pub["stop_codon"], short(pub["hgvsp"]), "published family", False))
items.sort()
lab_x = [119, 560, 665, 770, 875]
top = y0 + 0.9 + 1.1
ylab = top + 1.6
for (res, name, sub, gnomad), xl in zip(items, lab_x):
    col = C_H if gnomad else PAL["ink2"]
    axc.plot([res, res], [y0 + 0.9, top], color=col, lw=0.8)
    axc.plot(res, top, "o", ms=3.2, color=col if gnomad else "white", mec=col, mew=0.7, zorder=3)
    axc.text(xl, ylab, f"{name}\n{sub}", ha="center", va="bottom", fontsize=4.8, rotation=90, linespacing=1.15)
    axc.plot([res, xl], [top + 0.25, ylab - 0.15], color=PAL["mid"], lw=0.4)

for a_, l_, dx in ((ax, "A", -11.0), (axb, "B", -11.0), (axc, "C", -2.0)):
    panel_letter(fig, a_, l_, dx_mm=dx, dy_mm=1.5 if a_ is not axc else -1.5)
audit_text(fig)
(A / "figures").mkdir(exist_ok=True)
save(fig, str(A / "figures/fig1"))
site = REPO / "site/assets/figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(A / "figures/fig1.png", site / "fig1.png")
print("wrote fig1")
