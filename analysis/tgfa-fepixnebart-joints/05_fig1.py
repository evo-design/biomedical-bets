"""Figure 1: osteoarthritis risk alleles at the TGFA locus lower TGFA expression, while fepixnebart lowers TGFA and
EREG signaling; signs of the Open Targets colocalizations and of our own colocalization with FinnGen hip arthrosis."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mp
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, REPO, RES, SLUG  # noqa: E402

N = json.loads((AN / "numbers.json").read_text())
CONC, OPP, UNS = PAL["blue"], PAL["peach"], PAL["light"]

fig = new_figure(height_mm=70)

# (A) schematic
ax = mm_axes(fig, 3, 3, 52, 60)
ax.set_xlim(0, 52)
ax.set_ylim(0, 60)
ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=1.0)


def box(x, y, w, h, text, fc, ec):
    ax.add_patch(mp.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.5", fc=fc, ec=ec, lw=0.6))
    ax.text(x + w / 2, y + h / 2, text, fontsize=5.5, ha="center", va="center")


def arrow(x0, y0, x1, y1, style="-|>", color=PAL["ink2"], ls="-"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle=style, color=color, lw=0.7, linestyle=ls, shrinkA=0, shrinkB=0))


ax.text(1, 58.5, "Human genetics", fontsize=6, va="top")
box(1.5, 46, 14, 7, "Risk allele\n(rs3771501 A)", PAL["faint"], PAL["mid"])
box(19.5, 46, 13, 7, "Lower " + gene("TGFA") + "\nexpression", PAL["blue_light"], PAL["blue"])
box(36.5, 46, 14.5, 7, "Narrower hip\njoint space,\nmore arthrosis", PAL["faint"], PAL["mid"])
arrow(16.4, 49.5, 19.0, 49.5)
arrow(33.4, 49.5, 36.0, 49.5)
ax.text(1, 37, "Drug", fontsize=6, va="top")
box(1.5, 24.5, 14, 7, "Fepixnebart\n(anti-TGFA\nand EREG)", PAL["violet_light"], PAL["violet_mid"])
box(19.5, 24.5, 13, 7, "Less TGFA\nand EREG\nsignaling", PAL["blue_light"], PAL["blue"])
box(36.5, 24.5, 14.5, 7, "Joint structure\nwith chronic\ndosing?", "white", PAL["ink2"])
ax.plot([16.4, 18.9], [28, 28], color=PAL["ink2"], lw=0.7)
ax.plot([18.9, 18.9], [26.6, 29.4], color=PAL["ink2"], lw=0.9)
arrow(33.4, 28, 36.0, 28, ls=(0, (2, 1.5)))
ax.text(1.5, 15.5, f"Phase 2 trial in knee osteoarthritis pain:\n{N['trial']['weeks']} weeks of dosing, symptom "
        "outcomes only,\nno imaging of joint structure", fontsize=5.5, va="top")

# (B) Open Targets colocalization signs by biosample
ax = mm_axes(fig, 79, 12, 36, 51)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-24)
bys = N["ot"]["by_biosample"]
order = sorted(bys, key=lambda k: bys[k]["n"])
labels = [k[0].upper() + k[1:] for k in order]
rows = [(lab, bys[k]["concordant"], bys[k]["opposite"], bys[k]["unsigned"]) for lab, k in zip(labels, order)]
t = N["ot"]["testis_oa"]
rows = [("Testis (isoform)", t["concordant"], t["opposite"], t["unsigned"])] + rows   # transcript-usage QTL
for i, (lab, c, o, u) in enumerate(rows):
    ax.barh(i, c, color=CONC, height=0.7, lw=0)
    ax.barh(i, o, left=c, color=OPP, height=0.7, lw=0)
    ax.barh(i, u, left=c + o, color=UNS, height=0.7, lw=0)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0].replace("Dorsolateral prefrontal cortex", "Dorsolateral PFC") for r in rows], fontsize=5.5)
ax.axhline(0.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)))
ax.set_xlabel("Colocalized eQTL × osteoarthritis\nGWAS pairs (H4 ≥ 0.8)")
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.tick_params(axis="y", length=0)
h = [mp.Patch(fc=CONC, lw=0), mp.Patch(fc=OPP, lw=0), mp.Patch(fc=UNS, lw=0)]
ax.legend(h, ["Lower " + gene("TGFA") + ",\nmore disease", "Opposite", "Unsigned"], loc="center right",
          bbox_to_anchor=(1.06, 0.36), fontsize=5.5)

# (C) own colocalization: hip arthrosis PP4 against the risk-allele effect on TGFA at rs3771501
ax = mm_axes(fig, 128, 12, 41, 51)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-9)
R = pd.read_csv(RES / "coloc.tsv", sep="\t")
L = pd.read_csv(RES / "leads.tsv", sep="\t")
m = R.merge(L[L.rsid == "rs3771501"][["dataset_id", "trait", "beta_risk"]], on=["dataset_id", "trait"], how="inner")


def grp(r):
    if r.study == "Steinberg_2020":
        return "joint"
    if r.group == "testis" or r.group == "iPSC":
        return "distinct"
    if r.group.startswith("NK"):   # Gilchrist 2021 (two probes) and Schmiedel 2018
        return "nk"
    return "brain" if r.brain else "other"


m["g"] = m.apply(grp, axis=1)
sty = {"other": (PAL["mid2"], 6, "Other tissues and cells"), "brain": (PAL["blue"], 10, "Brain"),
       "nk": (PAL["magenta"], 14, "NK cells"), "joint": (PAL["sage"], 14, "Cartilage, synovium"),
       "distinct": (PAL["peach"], 14, "Testis, iPSCs")}
for g in ["other", "brain", "nk", "joint", "distinct"]:
    s = m[m.g == g]
    c, sz, lab = sty[g]
    ax.scatter(s.beta_risk, s["M13_ARTHTROSIS_COX_PP4"], s=sz, color=c, lw=0.3, ec="white", label=lab, zorder=3)
ax.axhline(0.8, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)), zorder=1)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=1)
ax.set_xlabel("Risk-allele effect on " + gene("TGFA") + " at rs3771501\n(normalized expression)")
ax.set_ylabel("Colocalization with hip arthrosis (PP4)")
ax.set_ylim(-0.03, 1.03)
ax.set_xlim(-0.45, 0.8)
ax.legend(loc="center right", bbox_to_anchor=(1.06, 0.52), fontsize=5.5, handletextpad=0.1)

audit_text(fig)
out = AN / "figures"
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy2(out / "fig1.png", site / "fig1.png")
print("fig1 done")
