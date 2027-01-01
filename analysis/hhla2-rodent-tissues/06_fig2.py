"""Figure 2: HHLA2 in three independent rodent cohorts and in human tissues. Reads results/ and numbers.json; writes
figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/<slug>/."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
L = pd.read_csv(RES / "lu_samples.tsv", sep="\t")
G = pd.read_csv(RES / "gp_counts.tsv", sep="\t")
Hp = pd.read_csv(RES / "hpa_hhla2.tsv", sep="\t").set_index("Tissue").nTPM
GPC, NMC, CTL = PAL["blue"], PAL["magenta"], PAL["ink2"]
H = gene("HHLA2")
FLOOR = 0.01
fig = new_figure(62)
rng = np.random.default_rng(0)


def logy(ax, lo=0.008, hi=150):
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_yticks([0.01, 0.1, 1, 10, 100])
    ax.set_yticklabels(["0", "0.1", "1", "10", "100"])


def strip(ax, x, vals, c, w=0.12):
    v = np.maximum(np.asarray(vals, float), FLOOR)
    ax.scatter(x + rng.uniform(-w, w, len(v)), v, s=7, color=c, lw=0, zorder=3)
    ax.hlines(np.median(v), x - 0.28, x + 0.28, color=PAL["ink"], lw=0.8, zorder=4)


# (A) Lu et al. 2022 tissues
ax = mm_axes(fig, 12, 14, 48, 40)
style_axes(ax)
tis = ["Brain", "Heart", "Kidney", "Lung", "Liver", "Skin"]
for sp, c, dx in (("GP", GPC, -0.2), ("NMR", NMC, 0.2)):
    for i, t in enumerate(tis):
        v = L[(L.species == sp) & (L.tissue == t)].hhla2_permil
        if len(v):
            strip(ax, i + dx, v, c, w=0.07)
logy(ax)
ax.set_xticks(range(len(tis)))
ax.set_xticklabels([t.lower() for t in tis])
ax.set_xlim(-0.6, len(tis) - 0.4)
ax.set_ylabel(f"{H} per million")
ax.text(0.02, 1.0, "naked mole-rat", color=PAL["ink"], transform=ax.transAxes, fontsize=6, va="bottom")
ax.scatter([0.0], [1.04], transform=ax.transAxes, s=7, color=NMC, clip_on=False)
ax.text(0.40, 1.0, "guinea pig", transform=ax.transAxes, fontsize=6, va="bottom")
ax.scatter([0.38], [1.04], transform=ax.transAxes, s=7, color=GPC, clip_on=False)
panel_letter(fig, ax, "A", dx_mm=-10)

# (B) GSE43013, whole brain against liver, with controls
ax = mm_axes(fig, 74, 14, 28, 40)
style_axes(ax)
g = G[G.cohort == "GSE43013"]
for i, (gn, lab) in enumerate((("Hhla2", "Hhla2"), ("Alb", "Alb"), ("Snap25", "Snap25"))):
    for j, (t, c) in enumerate((("brain", GPC), ("liver", PAL["mid"]))):
        strip(ax, i * 2.4 + j, g[g.tissue == t][f"{gn}_rpm"], c, w=0.08)
ax.set_yscale("log")
ax.set_ylim(0.1, 3e5)
ax.set_yticks([1, 100, 1e4])
ax.set_yticklabels(["1", "100", "10,000"])
ax.set_xticks([0, 1, 2.4, 3.4, 4.8, 5.8])
ax.set_xticklabels(["brain", "liver"] * 3, rotation=50, ha="right", fontsize=5.5)
for i, gn in enumerate(("Hhla2", "Alb", "Snap25")):
    ax.text(i * 2.4 + 0.5, 3e5, gene(gn), ha="center", va="top", fontsize=6)
ax.set_xlim(-0.6, 6.4)
ax.set_ylabel("Reads per million")
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) PRJNA580502, guinea-pig libraries
ax = mm_axes(fig, 114, 14, 17, 40)
style_axes(ax)
p = G[G.cohort == "PRJNA580502"]
groups = [("cerebellum", GPC), ("brain", GPC), ("other", PAL["mid"])]
for i, (t, c) in enumerate(groups):
    v = p[p.tissue == t].Hhla2_rpm if t != "other" else p[~p.tissue.isin(["cerebellum", "brain"])].Hhla2_rpm
    strip(ax, i, v, c)
logy(ax, hi=40)
ax.set_xticks(range(3))
ax.set_xticklabels(["cerebellum", "brain", "other\ntissues"], rotation=50, ha="right", fontsize=5.5)
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel(f"{H} reads per million")
k = p.loc[p[~p.tissue.isin(["cerebellum", "brain"])].Hhla2_rpm.idxmax()]
ax.annotate(k.tissue, xy=(2.1, k.Hhla2_rpm), xytext=(2.45, k.Hhla2_rpm * 2.5), fontsize=5.5, ha="center",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) human tissues (HPA)
ax = mm_axes(fig, 155, 14, 13, 40)
style_axes(ax)
show = ["small intestine", "colon", "kidney", "skin", "liver", "hypothalamus", "cerebellum"]
v = [Hp[t] for t in show]
ax.barh(range(len(show))[::-1], v, color=PAL["mid"], height=0.66, lw=0)
ax.set_yticks(range(len(show))[::-1])
ax.set_yticklabels(show, fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
for y, val in zip(range(len(show))[::-1], v):
    ax.text(val + 4, y, f"{val:.1f}", va="center", fontsize=5.5)
ax.set_xlim(0, 175)
ax.set_xticks([0, 100])
ax.set_xlabel("Human nTPM")
panel_letter(fig, ax, "D", dx_mm=-21)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", site / "fig2.png")
print("wrote", FIG / "fig2.png")
