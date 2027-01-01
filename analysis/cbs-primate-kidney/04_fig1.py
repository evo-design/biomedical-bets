"""Figure 1: human and macaque kidneys carry tens-fold less CBS mRNA than mouse and rat kidneys, by every measure.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import AN, GESTATION, REPO, RES, SLUG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(AN / "numbers.json"))
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
SITE.mkdir(parents=True, exist_ok=True)
cm = pd.read_csv(RES / "atlas_long.tsv", sep="\t")
ad = pd.read_csv(RES / "atlas_adult.tsv", sep="\t")
st = pd.read_csv(RES / "atlas_stage_medians.tsv", sep="\t")
apt = pd.read_csv(RES / "atlas_pt_scaled.tsv", sep="\t")
br = pd.read_csv(RES / "bulk_ratios.tsv", sep="\t")
gh = pd.read_csv(RES / "gtex_vs_hpa.tsv", sep="\t")

COL = {"human": PAL["blue"], "macaque": PAL["violet_mid"], "rabbit": PAL["mid"], "opossum": PAL["mid"],
       "cow": PAL["mid"], "rat": PAL["sage"], "mouse": PAL["magenta"]}
ORDER = ["human", "macaque", "rabbit", "opossum", "cow", "rat", "mouse"]
XS = {s: i for i, s in enumerate(ORDER)}
# dataset marker shapes (filled unless noted)
MK = {"atlas": "o", "Merkin": "s", "TMS": "^", "BodyMap": "^", "HPA": "D", "HPA_GTEx": "P", "GTEx_portal": "o"}
DLAB = {"atlas": "Developmental series", "Merkin": "Merkin et al.", "TMS": "Tabula Muris Senis, BodyMap",
        "HPA": "Human Protein Atlas (HPA)", "HPA_GTEx": "GTEx, HPA processing", "GTEx_portal": "GTEx, portal processing"}
OFF = {"atlas": -0.24, "Merkin": -0.08, "TMS": 0.08, "BodyMap": 0.08, "HPA": 0.0, "HPA_GTEx": 0.16, "GTEx_portal": 0.3}
rng = np.random.default_rng(3)


def log_axis(ax, lo, hi, ticks, labels):
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels)
    ax.minorticks_off()


def species_axis(ax, species):
    ax.set_xticks([XS[s] for s in species])
    ax.set_xticklabels(species, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(ORDER) - 0.4)


def point(ax, ds, sp, y):
    x = XS[sp] + OFF[ds]
    if ds == "GTEx_portal":
        ax.scatter(x, y, s=13, marker=MK[ds], facecolor="white", edgecolor=COL[sp], lw=0.7, zorder=3)
    else:
        ax.scatter(x, y, s=13, marker=MK[ds], color=COL[sp], lw=0, zorder=3)


fig = new_figure(112)
TOP, BOT, H = 66, 12, 38

# (A) kidney CBS at the oldest sampled stages of the developmental atlas (human: toddler and school age), every sample
ax = mm_axes(fig, 13, TOP, 40, H)
style_axes(ax)
SPA = ["human", "macaque", "rabbit", "opossum", "rat", "mouse"]
cbs = ad[ad.gene == "CBS"].set_index("species")
from common import ADULT  # noqa: E402
for i, sp in enumerate(SPA):
    d = cm[(cm.species == sp) & (cm.gene == "CBS") & (cm.organ == "Kidney") & cm.stage.isin(ADULT[(sp, "Kidney")])]
    ax.scatter(i + rng.uniform(-0.16, 0.16, len(d)), d.rpkm, s=9, color=COL[sp], lw=0, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [cbs.loc[sp, "kidney_median"]] * 2, color=INK, lw=0.8, zorder=4)
log_axis(ax, 0.3, 300, [1, 10, 100], ["1", "10", "100"])
ax.set_xticks(range(len(SPA)))
ax.set_xticklabels(SPA, rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(SPA) - 0.4)
ax.set_ylabel(f"Kidney {gene('CBS')}, oldest stages (RPKM)")   # adults, except human toddler and school age
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) kidney CBS as a fraction of liver CBS in each dataset
ax = mm_axes(fig, 69, TOP, 44, H)
style_axes(ax)
for _, r in ad[ad.gene == "CBS"].iterrows():
    point(ax, "atlas", r.species, r.kidney_over_liver)
for _, r in br[br.dataset != "HPA_consensus"].iterrows():
    point(ax, r.dataset, r.species, r.kidney_over_liver)
ax.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
log_axis(ax, 0.004, 3, [0.01, 0.1, 1], ["0.01", "0.1", "1"])
species_axis(ax, ORDER)
ax.set_ylabel(f"Kidney / liver {gene('CBS')}")
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) kidney CBS relative to eight proximal-tubule markers in each dataset
ax = mm_axes(fig, 127, TOP, 44, H)
style_axes(ax)
for _, r in apt.iterrows():
    point(ax, "atlas", r.species, r.cbs_over_pt)
for _, r in br[~br.dataset.isin(["HPA_consensus", "GTEx_portal"])].iterrows():
    point(ax, r.dataset, r.species, r.cbs_over_pt)
log_axis(ax, 0.002, 0.6, [0.01, 0.1], ["0.01", "0.1"])
species_axis(ax, ORDER)
ax.set_ylabel(f"Kidney {gene('CBS')} / tubule markers")
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) developmental trajectories of kidney CBS (stage medians)
ax = mm_axes(fig, 13, BOT, 72, H)
style_axes(ax)
kc = st[(st.gene == "CBS") & (st.organ == "Kidney")]
for sp in ["human", "macaque", "rat", "mouse"]:
    d = kc[kc.species == sp].sort_values("days")
    ax.plot(d.days, d["median"], color=COL[sp], lw=0.9, zorder=2)
    ax.scatter(d.days, d["median"], s=7, color=COL[sp], lw=0, zorder=3)
    b = d.iloc[(d.days - GESTATION[sp]).abs().argmin()]
    ax.scatter(b.days, b["median"], s=26, facecolor="white", edgecolor=COL[sp], lw=0.8, zorder=4)
    lab_at = d.iloc[-1]
    yf = {"rat": 1.25, "mouse": 0.72}.get(sp, 1.0)
    ax.text(lab_at.days * 1.15, lab_at["median"] * yf, sp, fontsize=6, va="center", ha="left")
ax.set_xscale("log")
ax.set_xlim(9, 40000)
ax.set_xticks([10, 100, 1000, 10000])
ax.set_xticklabels(["10", "100", "1,000", "10,000"])
log_axis(ax, 0.3, 300, [1, 10, 100], ["1", "10", "100"])
ax.set_xlabel("Days after conception")
ax.set_ylabel(f"Kidney {gene('CBS')} (RPKM)")
panel_letter(fig, ax, "D", dx_mm=-11)

# dataset legend between D and E
lx = mm_axes(fig, 95, BOT, 34, H)
lx.axis("off")
items = [("atlas", "o", False), ("Merkin", "s", False), ("TMS", "^", False), ("HPA", "D", False),
         ("HPA_GTEx", "P", False), ("GTEx_portal", "o", True)]
for j, (ds, m, hollow) in enumerate(items):
    y = 0.92 - j * 0.15
    if hollow:
        lx.scatter(0.05, y, s=13, marker=m, facecolor="white", edgecolor=INK, lw=0.7, transform=lx.transAxes, clip_on=False)
    else:
        lx.scatter(0.05, y, s=13, marker=m, color=PAL["ink2"], lw=0, transform=lx.transAxes, clip_on=False)
    lx.text(0.13, y, DLAB[ds], fontsize=6, va="center", ha="left", transform=lx.transAxes)

# (E) GTEx tissues processed two ways: Human Protein Atlas TPM over GTEx portal TPM
ax = mm_axes(fig, 141, BOT, 30, H)
style_axes(ax)
GEN = ["CBS", "U2AF1", "CTH", "ALB"]
for i, g in enumerate(GEN):
    d = gh[gh.gene == g]
    c = PAL["blue"] if g in ("CBS", "U2AF1") else PAL["mid"]
    ax.scatter(i + rng.uniform(-0.15, 0.15, len(d)), d.hpa_over_portal, s=10, color=c, lw=0, zorder=3)
ax.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
log_axis(ax, 0.3, 400, [1, 10, 100], ["1", "10", "100"])
ax.set_xticks(range(len(GEN)))
ax.set_xticklabels([gene(g) for g in GEN])
ax.set_xlim(-0.6, len(GEN) - 0.4)
ax.set_ylabel("HPA / GTEx portal TPM")
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
