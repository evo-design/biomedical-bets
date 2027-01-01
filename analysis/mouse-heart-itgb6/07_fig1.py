"""Figure 1: relative to skeletal muscle, mouse hearts carry several-fold more ITGB6 RNA than human, rat or macaque hearts.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import AN, REPO, RES, SLUG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(AN / "numbers.json"))
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
SITE.mkdir(parents=True, exist_ok=True)
by = pd.read_csv(RES / "itgb6_by_dataset.tsv", sep="\t")
rr = pd.read_csv(RES / "ratio_of_ratios.tsv", sep="\t")
ws = pd.read_csv(RES / "within_study.tsv", sep="\t")
sw = pd.read_csv(RES / "bgee_scores_within.tsv", sep="\t").set_index("species")
ct = pd.read_csv(RES / "controls.tsv", sep="\t")

ORDER = ["Homo_sapiens", "Mus_musculus", "Rattus_norvegicus", "Macaca_mulatta", "Macaca_fascicularis"]
LAB = {"Homo_sapiens": "human", "Mus_musculus": "mouse", "Rattus_norvegicus": "rat", "Macaca_mulatta": "rhesus",
       "Macaca_fascicularis": "cynomolgus"}
COL = {"Homo_sapiens": PAL["blue"], "Mus_musculus": PAL["magenta"], "Rattus_norvegicus": PAL["sage"],
       "Macaca_mulatta": PAL["violet_mid"], "Macaca_fascicularis": PAL["dusty"]}
rng = np.random.default_rng(7)


def jitter(n, w=0.16):
    return rng.uniform(-w, w, n) if n > 1 else np.zeros(n)


def log_axis(ax, lo, hi, ticks, labels):
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels)
    ax.minorticks_off()


def species_ticks(ax, species):
    ax.set_xticks(range(len(species)))
    ax.set_xticklabels([LAB[s] for s in species], rotation=30, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(species) - 0.4)


fig = new_figure(118)
TOP, BOT, H = 70, 13, 41

# (A) heart-to-skeletal-muscle ITGB6 ratio per dataset
ax = mm_axes(fig, 14, TOP, 44, H)
style_axes(ax)
XA = [0, 1.9, 2.9, 3.9, 4.9]
for i, sp in zip(XA, ORDER):
    d = by[by.species == sp]
    if sp == "Homo_sapiens":
        keys = ["Bgee_GTEx", "GTEx_recount3", "HPA_GTEx_nTPM", "HPA_own_nTPM", "Homo_sapiens_GSE30611"]
        d = d.set_index("dataset").loc[keys]
        x = np.full(len(d), float(i))
        ax.scatter(x[:4], d.ratio_heart_skm[:4], s=12, color=COL[sp], lw=0, zorder=3)
        ax.scatter(x[4:], d.ratio_heart_skm[4:], s=12, facecolor="white", edgecolor=COL[sp], lw=0.7, zorder=3)
        for k, lab in [("GTEx_recount3", "GTEx, recount3"), ("Bgee_GTEx", "GTEx, Bgee"), ("HPA_GTEx_nTPM", "GTEx, HPA"),
                       ("HPA_own_nTPM", "HPA"), ("Homo_sapiens_GSE30611", "BodyMap")]:
            ax.text(i + 0.22, d.loc[k, "ratio_heart_skm"], lab, fontsize=5, va="center", ha="left")
    else:
        ax.scatter(i + jitter(len(d)), d.ratio_heart_skm, s=12, color=COL[sp], lw=0, zorder=3)
ax.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
log_axis(ax, 0.003, 3, [0.01, 0.1, 1], ["0.01", "0.1", "1"])
ax.set_xticks(XA)
ax.set_xticklabels([LAB[s] for s in ORDER], rotation=30, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.4, 5.4)
ax.set_ylabel(f"{gene('ITGB6')} heart / skeletal muscle")
panel_letter(fig, ax, "A", dx_mm=-12)

# (B) ratio of ratios against the same-pipeline human reference (GTEx processed by Bgee)
ax = mm_axes(fig, 74, TOP, 38, H)
style_axes(ax)
b = rr[rr.reference == "Bgee_GTEx"]
for i, sp in enumerate(ORDER[1:]):
    d = b[b.species == sp]
    ax.scatter(i + jitter(len(d)), d.R, s=12, color=COL[sp], lw=0, zorder=3)
    if sp == "Mus_musculus":
        ax.plot([i - 0.3, i + 0.3], [d.R.median()] * 2, color=INK, lw=0.9, zorder=4)
ax.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
log_axis(ax, 0.07, 30, [0.1, 1, 10], ["0.1", "1", "10"])
species_ticks(ax, ORDER[1:])
ax.set_ylabel("Species ratio of ratios, R")
panel_letter(fig, ax, "B", dx_mm=-12)

# (C) mouse R against three human references built from the same GTEx samples
ax = mm_axes(fig, 128, TOP, 40, H)
style_axes(ax)
refs = [("Bgee_GTEx", "Bgee"), ("GTEx_recount3", "recount3"), ("HPA_GTEx_nTPM", "HPA")]
mo = rr[rr.species == "Mus_musculus"].pivot_table(index="dataset", columns="reference", values="R")[[r for r, _ in refs]]
for _, row in mo.iterrows():
    ax.plot(range(3), row.values, color=PAL["mid2"], lw=0.5, zorder=2)
for i, (r, _) in enumerate(refs):
    ax.scatter(np.full(len(mo), i), mo[r], s=12, color=COL["Mus_musculus"], lw=0, zorder=3)
    ax.plot([i - 0.25, i + 0.25], [mo[r].median()] * 2, color=INK, lw=0.9, zorder=4)
ax.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
log_axis(ax, 0.7, 70, [1, 10], ["1", "10"])
ax.set_xticks(range(3))
ax.set_xticklabels([lab for _, lab in refs])
ax.set_xlim(-0.5, 2.5)
ax.set_xlabel("Human reference (GTEx processing)")
ax.set_ylabel("Mouse R")
panel_letter(fig, ax, "C", dx_mm=-12)

# (D) same experiment: heart ITGB6 TPM in mouse against rat or macaque
ax = mm_axes(fig, 14, BOT, 44, H)
style_axes(ax)
XPOS = {"Mus_musculus": 0, "Rattus_norvegicus": 1, "Macaca_mulatta": 2, "Macaca_fascicularis": 2}
for exp, d in ws.groupby("experiment", sort=True):
    pts = [("Mus_musculus", d.mouse_heart.iloc[0])] + list(zip(d.other, d.other_heart))
    pts = sorted(pts, key=lambda p: XPOS[p[0]])
    ax.plot([XPOS[s] for s, _ in pts], [v for _, v in pts], color=PAL["mid2"], lw=0.6, zorder=2)
    for s, v in pts:
        ax.scatter(XPOS[s], v, s=12, color=COL[s], lw=0, zorder=3)
    ax.text(-0.14, pts[0][1], exp, fontsize=5, va="center", ha="right")
log_axis(ax, 0.1, 30, [0.1, 1, 10], ["0.1", "1", "10"])
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["mouse", "rat", "macaque"])
ax.set_xlim(-1.25, 2.3)
ax.set_ylabel(f"Heart {gene('ITGB6')} (TPM)")
panel_letter(fig, ax, "D", dx_mm=-12)

# (E) Bgee rank-based expression score, heart minus skeletal muscle
ax = mm_axes(fig, 74, BOT, 38, H)
style_axes(ax)
for i, sp in enumerate(ORDER):
    ax.bar(i, sw.loc[sp, "delta"], width=0.62, color=COL[sp], lw=0, zorder=3)
ax.axhline(0, color=INK, lw=0.5, zorder=4)
ax.set_ylim(-60, 5)
ax.set_yticks([-60, -40, -20, 0])
species_ticks(ax, ORDER)
ax.set_ylabel("Expression score, heart minus muscle")
panel_letter(fig, ax, "E", dx_mm=-12)

# (F) calibration: MYH7/MYH6 in heart (known ventricular myosin switch)
ax = mm_axes(fig, 128, BOT, 40, H)
style_axes(ax)
sps = ["Homo_sapiens", "Mus_musculus", "Rattus_norvegicus", "Macaca_fascicularis"]
for i, sp in enumerate(sps):
    d = ct[(ct.species == sp) & ct.MYH6_heart.notna()]
    ax.scatter(i + jitter(len(d)), d.MYH7_over_MYH6, s=12, color=COL[sp], lw=0, zorder=3)
ax.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
log_axis(ax, 0.004, 40, [0.01, 0.1, 1, 10], ["0.01", "0.1", "1", "10"])
species_ticks(ax, sps)
ax.set_ylabel(f"Heart {gene('MYH7')} / {gene('MYH6')}")
panel_letter(fig, ax, "F", dx_mm=-12)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
