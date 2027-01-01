"""Figure 2: the ethylmalonate-raising allele raises LYPLAL1 mRNA, lowers the divergent transcript LYPLAL1-DT, shares
a causal variant with LYPLAL1 expression in two tissues, and nudges LYPLAL1 protein upward.

Reads results/ and numbers.json only. Writes figures/fig2.{pdf,png} and copies the PNG to the site.
"""
import shutil
import sys

import pandas as pd

from common import HERE, RESULTS
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import figstyle as fs  # noqa: E402

PAL = fs.PAL
UP, DOWN = PAL["blue"], PAL["mid"]

NICE = {"Cells_Cultured_fibroblasts": "fibroblasts (cultured)", "Cells_EBV-transformed_lymphocytes": "lymphocytes (EBV)",
        "Adipose_Visceral_Omentum": "adipose, visceral", "Skin_Sun_Exposed_Lower_leg": "skin, sun-exposed",
        "Heart_Left_Ventricle": "heart, left ventricle", "Brain_Frontal_Cortex_BA9": "brain, frontal cortex",
        "Brain_Putamen_basal_ganglia": "brain, putamen", "Brain_Nucleus_accumbens_basal_ganglia": "brain, n. accumbens",
        "Muscle_Skeletal": "skeletal muscle", "Esophagus_Mucosa": "esophagus, mucosa",
        "Esophagus_Muscularis": "esophagus, muscularis", "Artery_Tibial": "artery, tibial", "Artery_Aorta": "artery, aorta",
        "Nerve_Tibial": "nerve, tibial", "Colon_Sigmoid": "colon, sigmoid", "Brain_Hypothalamus": "brain, hypothalamus",
        "Brain_Hippocampus": "brain, hippocampus", "Brain_Cortex": "brain, cortex", "Thyroid": "thyroid"}


# eQTL Catalogue tissue labels, written as in panels A and B
CNICE = {"fibroblast": "fibroblasts (cultured)", "artery (tibial)": "artery, tibial", "muscle": "skeletal muscle",
         "adipose (visceral)": "adipose, visceral", "adipose": "adipose, subcutaneous",
         "esophagus (mucosa)": "esophagus, mucosa", "kidney (cortex)": "kidney, cortex", "blood": "whole blood"}


def gsym(symbol):
    """Italic gene symbol with an upright hyphen (mathtext would set a hyphen as a spaced minus sign)."""
    return "-".join(fs.gene(part) for part in symbol.split("-"))


def nice(t):
    return NICE.get(t, t.replace("_", " ").lower())


g = pd.read_csv(RESULTS / "gtex_portal_eqtl.tsv", sep="\t")
co = pd.read_csv(RESULTS / "coloc.tsv", sep="\t")
pq = pd.read_csv(RESULTS / "pqtl.tsv", sep="\t")

fig = fs.new_figure(64)
H, Y0 = 46, 12

# ------------------------------------------------------------------ (A) LYPLAL1, GTEx v8 portal
s = g[g.gene == "LYPLAL1"].sort_values("nes", ascending=False)
ax = fs.mm_axes(fig, 27, Y0, 15, H)
fs.style_axes(ax)
ax.barh(range(len(s)), s.nes, height=0.62, color=UP, lw=0)
ax.set_yticks(range(len(s)))
ax.set_yticklabels([nice(t) for t in s.tissue], fontsize=6)
ax.set_ylim(len(s) - 0.4, -0.6)
ax.set_xlim(0, 0.6)
ax.set_xticks([0, 0.3, 0.6])
ax.set_xlabel(f"{fs.gene('LYPLAL1')} NES")
fs.panel_letter(fig, ax, "A", dx_mm=-25)

# ------------------------------------------------------------------ (B) LYPLAL1-DT, GTEx v8 portal
s = g[g.gene == "LYPLAL1-DT"].sort_values("nes")
ax = fs.mm_axes(fig, 69, Y0, 15, H)
fs.style_axes(ax)
ax.barh(range(len(s)), s.nes, height=0.62, color=DOWN, lw=0)
ax.set_yticks(range(len(s)))
ax.set_yticklabels([nice(t) for t in s.tissue], fontsize=6)
ax.set_ylim(len(s) - 0.4, -0.6)
ax.set_xlim(-0.8, 0)
ax.set_xticks([-0.8, -0.4, 0])
ax.set_xticklabels(["−0.8", "−0.4", "0"])
ax.set_xlabel(f"{gsym('LYPLAL1-DT')} NES")
fs.panel_letter(fig, ax, "B", dx_mm=-25)

# ------------------------------------------------------------------ (C) colocalisation with CLSA ethylmalonate
ly = co[co.gene == "LYPLAL1"].sort_values("PP4", ascending=False).reset_index(drop=True)
order = {t: i for i, t in enumerate(ly.tissue)}
ax = fs.mm_axes(fig, 109, Y0, 17, H)
fs.style_axes(ax)
ax.barh(range(len(ly)), ly.PP4, height=0.62, color=UP, lw=0, label=fs.gene("LYPLAL1"))
for gname, mk, col in (("LYPLAL1-DT", "o", PAL["ink2"]), ("LYPLAL1-AS1", "D", PAL["violet"])):
    s = co[co.gene == gname]
    ax.scatter(s.PP4, [order[t] for t in s.tissue], s=9 if mk == "o" else 7, marker=mk, facecolor="white",
               edgecolor=col, lw=0.7, zorder=3, label=gsym(gname))
top = -3.5   # room above the first row for the legend
ax.axvline(0.8, ymax=(len(ly) - 0.4 + 0.6) / (len(ly) - 0.4 - top), color=PAL["ink2"], lw=0.5, ls=(0, (4, 3)))
ax.set_yticks(range(len(ly)))
ax.set_yticklabels([CNICE.get(t, t) for t in ly.tissue], fontsize=6)
ax.set_ylim(len(ly) - 0.4, top)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("PP4, shared variant")
hs, ls = ax.get_legend_handles_labels()
ax.legend([hs[-1]] + hs[:-1], [ls[-1]] + ls[:-1], loc="upper right", bbox_to_anchor=(1.04, 1.02), fontsize=6, handlelength=0.9, handletextpad=0.3,
          labelspacing=0.25, borderaxespad=0.1, frameon=False)
fs.panel_letter(fig, ax, "C", dx_mm=-22)

# ------------------------------------------------------------------ (D) LYPLAL1 protein QTLs
order_p = ["pqtl_knight_csf", "pqtl_interval", "pqtl_knight_plasma", "pqtl_ages", "pqtl_aask"]
p = pq.set_index("file").loc[order_p]
ax = fs.mm_axes(fig, 152, Y0, 17, H)
fs.style_axes(ax)
ax.barh(range(len(p)), p.z, height=0.62, color=[UP if z > 0 else DOWN for z in p.z], lw=0)
ax.set_yticks(range(len(p)))
ax.set_yticklabels(p.cohort, fontsize=6)
ax.set_ylim(len(p) - 0.4, -0.6)
ax.set_xlim(-1.5, 4)
ax.set_xticks([0, 2, 4])
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_xlabel("LYPLAL1 protein, z")
fs.panel_letter(fig, ax, "D", dx_mm=-20)

fs.audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
fs.save(fig, str(out / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "lyplal1-ethylmalonate"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig2.png", site / "fig2.png")
print("wrote", out / "fig2.png")
