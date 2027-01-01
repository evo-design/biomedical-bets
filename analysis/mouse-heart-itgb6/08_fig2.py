"""Figure 2: the species gap sits on the heart side and is unusual genome-wide; in human, cardiomyocytes carry little ITGB6
RNA but plenty of other alpha-V pathway integrin RNA.
Reads only results/ and numbers.json. Writes figures/fig2.{pdf,png} and copies fig2.png to the site."""
import shutil
import sys

import numpy as np
import pandas as pd

from common import AN, REPO, RES, SLUG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
pc = pd.read_csv(RES / "itgb6_percentiles.tsv", sep="\t")
rr = pd.read_csv(RES / "ratio_of_ratios.tsv", sep="\t")
cl = pd.read_csv(RES / "hpa_clusters_itgb6.tsv", sep="\t")
hs = pd.read_csv(RES / "hpa_cluster_summary.tsv", sep="\t").set_index("gene")

ORDER = ["Homo_sapiens", "Mus_musculus", "Rattus_norvegicus", "Macaca_mulatta", "Macaca_fascicularis"]
LAB = {"Homo_sapiens": "human", "Mus_musculus": "mouse", "Rattus_norvegicus": "rat", "Macaca_mulatta": "rhesus",
       "Macaca_fascicularis": "cynomolgus"}
COL = {"Homo_sapiens": PAL["blue"], "Mus_musculus": PAL["magenta"], "Rattus_norvegicus": PAL["sage"],
       "Macaca_mulatta": PAL["violet_mid"], "Macaca_fascicularis": PAL["dusty"]}
# cell types use the heart (filled) / skeletal muscle (open) convention of panel A, in grey, so that they are not
# confused with the species colours
CELL = {"cardiomyocytes": dict(color=PAL["ink2"], lw=0),
        "skeletal myonuclei": dict(facecolor="white", edgecolor=PAL["ink2"], lw=0.7)}
rng = np.random.default_rng(11)


def jitter(n, w=0.1):
    return rng.uniform(-w, w, n) if n > 1 else np.zeros(n)


fig = new_figure(57)
B, H = 11, 40

# (A) ITGB6 percentile among genes detected in heart (filled) and in skeletal muscle (open)
ax = mm_axes(fig, 13, B, 44, H)
style_axes(ax)
for i, sp in enumerate(ORDER):
    d = pc[pc.species == sp]
    if sp == "Homo_sapiens":        # the two human references outside the main comparison are drawn smaller
        main = d.dataset.isin(["Bgee_GTEx", "HPA_GTEx_nTPM", "HPA_own_nTPM"]).values
    else:
        main = np.ones(len(d), bool)
    jx = jitter(len(d))
    for col, dx, filled in [("heart_pct", -0.18, True), ("skm_pct", 0.18, False)]:
        for m, s in [(main, 12), (~main, 5)]:
            if m.sum() == 0:
                continue
            kw = dict(color=COL[sp], lw=0) if filled else dict(facecolor="white", edgecolor=COL[sp], lw=0.7)
            ax.scatter(i + dx + jx[m], d[col].values[m], s=s, zorder=3, **kw)
ax.set_ylim(0, 100)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_xticks(range(len(ORDER)))
ax.set_xticklabels([LAB[s] for s in ORDER], rotation=30, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(ORDER) - 0.4)
ax.set_ylabel(f"{gene('ITGB6')} percentile among genes")
ax.scatter([], [], s=12, color=PAL["ink2"], lw=0, label="heart")
ax.scatter([], [], s=12, facecolor="white", edgecolor=PAL["ink2"], lw=0.7, label="skeletal muscle")
ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.0), fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) genome-wide percentile of ITGB6's ratio of ratios against GTEx processed by Bgee
ax = mm_axes(fig, 69, B, 30, H)
style_axes(ax)
b = rr[rr.reference == "Bgee_GTEx"]
for i, sp in enumerate(ORDER[1:]):
    d = b[b.species == sp]
    ax.scatter(i + jitter(len(d), 0.16), d.pct, s=12, color=COL[sp], lw=0, zorder=3)
ax.axhline(50, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
ax.set_ylim(0, 100)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_xticks(range(4))
ax.set_xticklabels([LAB[s] for s in ORDER[1:]], rotation=30, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 3.6)
ax.set_ylabel("Percentile of R among orthologs")
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) ITGB6 in Human Protein Atlas single-cell clusters: cardiomyocytes and skeletal myonuclei
ax = mm_axes(fig, 112, B, 24, H)
style_axes(ax)
for i, grp in enumerate(["cardiomyocytes", "skeletal myonuclei"]):
    d = cl[cl.group == grp]
    ax.scatter(i + jitter(len(d), 0.17), d.nCPM, s=10, zorder=3, **CELL[grp])
ax.set_yscale("log")
ax.set_ylim(0.3, 1000)
ax.set_yticks([1, 10, 100, 1000])
ax.set_yticklabels(["1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_xticks([0, 1])
ax.set_xticklabels(["cardio-\nmyocytes", "skeletal\nmyonuclei"])
ax.set_xlim(-0.5, 1.5)
ax.set_ylabel(f"{gene('ITGB6')} per cluster (nCPM)")
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) highest cluster for each alpha-V pathway subunit, cardiomyocytes against skeletal myonuclei
ax = mm_axes(fig, 150, B, 20, H)
style_axes(ax)
genes = ["ITGB6", "ITGAV", "ITGB1", "ITGB5", "ITGB8"]
for i, g in enumerate(genes):
    cm, sk = hs.loc[g, "cardiomyocyte_max"], hs.loc[g, "myonucleus_max"]
    ax.plot([i, i], [cm, sk], color=PAL["mid"], lw=0.7, zorder=2)
    ax.scatter(i, cm, s=12, zorder=3, **CELL["cardiomyocytes"])
    ax.scatter(i, sk, s=12, zorder=3, **CELL["skeletal myonuclei"])
ax.set_yscale("log")
ax.set_ylim(1, 2000)
ax.set_yticks([1, 10, 100, 1000])
ax.set_yticklabels(["1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_xticks(range(len(genes)))
ax.set_xticklabels([gene(g) for g in genes], rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(genes) - 0.4)
ax.set_ylabel("Highest cluster (nCPM)")
panel_letter(fig, ax, "D", dx_mm=-11)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
