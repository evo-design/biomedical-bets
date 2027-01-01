"""Figure 2: bulk lung and kidney across species, isoform shares, and the ventilation control."""
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mp
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, REPO, RES, SLUG  # noqa: E402

HUM, MOU, RAT, MAC = PAL["magenta"], PAL["blue"], PAL["dusty"], PAL["sage"]
b1 = pd.read_csv(RES / "bulk_gtex_tms.tsv", sep="\t")
b2 = pd.read_csv(RES / "bulk_bgee.tsv", sep="\t")
iso = pd.read_csv(RES / "gtex_isoforms.tsv", sep="\t")
smp = pd.read_csv(RES / "gtex_lung_kidney_samples.tsv", sep="\t")

fig = new_figure(height_mm=56)
ylab = f"{gene('IL1RL1')} / {gene('CDH5')}"

# (A) GTEx against Tabula Muris Senis bulk
ax = mm_axes(fig, 13, 10, 26, 40)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-11)
for i, tis in enumerate(["lung", "kidney"]):
    h = b1[(b1.species == "human") & (b1.tissue == tis)].iloc[0]
    m = b1[(b1.species == "mouse") & (b1.tissue == tis)].iloc[0]
    ax.bar(i - 0.19, h.IL1RL1_per_CDH5, width=0.36, color=HUM, lw=0)
    ax.bar(i + 0.19, m.IL1RL1_per_CDH5, width=0.36, color=MOU, lw=0)
ax.set_yscale("log")
ax.set_ylim(0.005, 60)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Lung", "Kidney"])
ax.tick_params(axis="x", length=0)
ax.set_ylabel(ylab)
ax.legend(handles=[mp.Patch(color=HUM, label="Human (GTEx)"), mp.Patch(color=MOU, label="Mouse (TMS)")],
          loc="upper right", bbox_to_anchor=(1.08, 1.08), fontsize=5.5)

# (B) one pipeline: human Body Map against mouse, rat, and rhesus macaque (GSE41637)
ax = mm_axes(fig, 52, 10, 36, 40)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-11)
species = [("Homo_sapiens", "Human", HUM), ("Macaca_mulatta", "Macaque", MAC), ("Rattus_norvegicus", "Rat", RAT),
           ("Mus_musculus", "Mouse", MOU)]
for ti, tis in enumerate(["lung", "kidney"]):
    for si, (sp, lab, col) in enumerate(species):
        v = b2[(b2.species == sp) & (b2.tissue == tis)].IL1RL1_per_CDH5.values
        x = ti * 5 + si
        ax.scatter(np.full(len(v), x) + np.linspace(-0.15, 0.15, len(v)), v, s=8, color=col, lw=0, zorder=2)
        ax.plot([x - 0.3, x + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=0.6, zorder=3)
ax.set_yscale("log")
ax.set_ylim(0.002, 40)
ax.set_xticks([1.5, 6.5])
ax.set_xticklabels(["Lung", "Kidney"])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.8, 8.8)
ax.set_ylabel(ylab)
ax.legend(handles=[mp.Patch(color=c, label=l) for _, l, c in species], loc="upper right", ncol=2, fontsize=5.5,
          bbox_to_anchor=(1.03, 1.08), columnspacing=0.6)

# (C) ST2L share of IL1RL1 transcripts by GTEx tissue
ax = mm_axes(fig, 102, 10, 30, 40)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-11)
names = {"Lung": "Lung", "Kidney_Cortex": "Kidney cortex", "Adipose_Visceral_Omentum": "Adipose, visceral",
         "Adipose_Subcutaneous": "Adipose, subcut.", "Heart_Left_Ventricle": "Heart", "Artery_Aorta": "Aorta",
         "Skin_Not_Sun_Exposed_Suprapubic": "Skin", "Spleen": "Spleen", "Whole_Blood": "Whole blood"}
iso = iso.set_index("tissue").loc[list(names)]
y = np.arange(len(iso))[::-1]
cols = [HUM if t in ("Lung", "Kidney_Cortex") else PAL["mid"] for t in iso.index]
ax.barh(y, 100 * iso.st2l_share, color=cols, height=0.7, lw=0)
ax.set_yticks(y)
ax.set_yticklabels([names[t] for t in iso.index], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("ST2L share of transcripts (%)")
ax.set_xlim(0, 16)

# (D) GTEx lung IL1RL1 by circumstance of death
ax = mm_axes(fig, 145, 10, 24, 40)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-11)
d = smp[smp.tissue == "Lung"]
groups = [("ventilator", "Ventilator"), ("fast", "Fast"), ("slow", "Slow")]
data = [d.loc[d.stratum == g, "IL1RL1"].values for g, _ in groups]
bp = ax.boxplot(data, positions=range(3), widths=0.55, patch_artist=True, showfliers=False,
                medianprops=dict(color=PAL["ink"], lw=0.8), whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5),
                boxprops=dict(lw=0.5))
for b in bp["boxes"]:
    b.set_facecolor(PAL["magenta_light"])
ax.set_xticks(range(3))
ax.set_xticklabels([l for _, l in groups])
ax.tick_params(axis="x", length=0)
ax.set_yscale("log")
ax.set_ylabel(f"Lung {gene('IL1RL1')} (TPM)")
ax.set_xlabel("Circumstance of death")

audit_text(fig)
out = AN / "figures" / "fig2"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", dst / "fig2.png")
