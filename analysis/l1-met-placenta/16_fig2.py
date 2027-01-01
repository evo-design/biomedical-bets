#!/usr/bin/env python3
"""Figure 2 for l1-met-placenta: how much of the gapmer target exon reaches mature RNA, and from which promoter.

Target-exon share = J2 / (J2 + canonical MET exon 2 to 3 reads), pooled per group (15_target_exon.py). Each bar is split
by where the reads entering the exon start: inside the L1PA2 (the L1-MET promoter) or at canonical MET exon 1 or 2
(a minor cassette exon of ordinary MET mRNA).
A  Tumours, placental and maternal groups, adult tissue.  B  Every GTEx tissue with at least 500 exon 2 to 3 reads.
Writes figures/fig2.{pdf,png} and the site PNG."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = str(HERE / "figures" / "fig2")
SITE = REPO / "site" / "assets" / "figures" / "l1-met-placenta" / "fig2.png"
gr = pd.read_csv(RES / "target_exon_by_group.tsv", sep="\t").set_index("group")
gt = pd.read_csv(RES / "target_exon_gtex_tissue.tsv", sep="\t")
gt = gt[gt.H23 >= 500].sort_values("share", ascending=False).reset_index(drop=True)
C_L1, C_MET = PAL["magenta"], PAL["mid"]

fig = new_figure(height_mm=82)


def bars(ax, labels, l1, met, fs=6, h=0.62):
    y = np.arange(len(labels))[::-1]
    ax.barh(y, 100 * np.asarray(met), height=h, color=C_MET, edgecolor="none", label=f"from canonical {gene('MET')} exons")
    ax.barh(y, 100 * np.asarray(l1), left=100 * np.asarray(met), height=h, color=C_L1, edgecolor="none",
            label="from the L1PA2 (L1-MET)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=fs)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.6, len(labels) - 0.4)
    return y


# A: groups
order = [("TCGA primary tumours", "TCGA primary tumors"), ("Placental villi (all runs)", "Placental villi"),
         ("Decidua (all runs)", "Decidua"), ("Maternal endometrial stroma", "Endometrial stroma (decidualized)"),
         ("TCGA adjacent normal", "TCGA adjacent normal tissue"), ("GTEx, all samples", "GTEx, all adult samples"),
         ("GTEx Cells - Cultured fibroblasts", "GTEx cultured fibroblasts")]
sub = gr.loc[[k for k, _ in order]]
axA = mm_axes(fig, 52, 26, 40, 50)
style_axes(axA)
y = bars(axA, [lab for _, lab in order], sub.share_L1_part.fillna(0), sub.share_MET_part.fillna(sub.share))
for yy, (k, _) in zip(y, order):
    axA.text(100 * sub.loc[k, "share"] + 0.3, yy, f"{100 * sub.loc[k, 'share']:.1f}%", va="center", ha="left",
             fontsize=5.5)
axA.set_xlim(0, 16)
axA.set_xlabel("Target-exon share of exon 2 to 3 reads (%)")
axA.legend(loc="upper left", bbox_to_anchor=(-1.25, -0.24), frameon=False, fontsize=6, ncol=2, handlelength=1.2,
           columnspacing=1.2)
panel_letter(fig, axA, "A", dx_mm=-48, dy_mm=-1)

# B: GTEx tissues
axB = mm_axes(fig, 134, 12, 34, 66)
style_axes(axB)
labs = [t.replace("Cells - ", "").replace(" (Suprapubic)", "").replace(" (Lower leg)", "") for t in gt.group]
bars(axB, labs, gt.share_L1_part.fillna(0), gt.share_MET_part.fillna(gt.share), fs=5, h=0.7)
axB.set_xlim(0, 6)
axB.set_xlabel("Target-exon share (%)")
panel_letter(fig, axB, "B", dx_mm=-40, dy_mm=-1)

audit_text(fig)
save(fig, OUT)
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(OUT + ".png", SITE)
print("wrote", OUT + ".png", "and", SITE)
