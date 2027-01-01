"""Figure 1: mouse and rat livers carry SLC6A9 (GlyT1) mRNA that primate and rabbit livers lack, and in mouse livers it
sits in hepatocytes, not in blood (single-cell panels: mice aged 3 months or more). Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies
fig1.png to the site."""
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
cm = pd.read_csv(RES / "cm_adult.tsv", sep="\t")
rbo = pd.read_csv(RES / "ratbodymap_organs.tsv", sep="\t", index_col=0)
tl = pd.read_csv(RES / "tms_liver_samples.tsv", sep="\t", index_col=0)
mmc = pd.read_csv(RES / "sc_mouse_liver_celltypes.tsv", sep="\t")

SP = ["human", "macaque", "rabbit", "opossum", "rat", "mouse"]
COL = {"human": PAL["blue"], "macaque": PAL["violet_mid"], "rabbit": PAL["sage"], "opossum": PAL["dusty_dark"],
       "rat": PAL["peach"], "mouse": PAL["magenta"]}
rng = np.random.default_rng(11)
FLOOR = 0.05

fig = new_figure(118)
TOP, BOT, H = 72, 18, 38

# (A) adult liver SLC6A9 in six mammals (raw RPKM), with the adult brain median as a positive control
ax = mm_axes(fig, 13, TOP, 34, H)
style_axes(ax)
for i, sp in enumerate(SP):
    r = cm[(cm.organ == "Liver") & (cm.gene == "SLC6A9") & (cm.species == sp)].iloc[0]
    v = np.array(r["values"].split(";"), dtype=float)
    ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), np.maximum(v, FLOOR), s=6, color=COL[sp], lw=0, alpha=0.9, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [r["raw_median"]] * 2, color=INK, lw=0.8, zorder=4)
    b = cm[(cm.organ == "Brain") & (cm.gene == "SLC6A9") & (cm.species == sp)].iloc[0]["raw_median"]
    ax.scatter([i + 0.38], [b], s=14, marker="D", facecolor="white", edgecolor=COL[sp], lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(FLOOR * 0.8, 500)
ax.set_yticks([0.1, 1, 10, 100])
ax.set_yticklabels(["0.1", "1", "10", "100"])
ax.minorticks_off()
ax.set_xticks(range(len(SP)))
ax.set_xticklabels(SP, rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(SP) - 0.2)
ax.set_ylabel(f"Adult {gene('SLC6A9')} (RPKM)")
ax.scatter([0.0], [320], s=6, color=PAL["mid2"], lw=0)
ax.text(0.25, 320, "liver samples", fontsize=6, va="center")
ax.scatter([0.0], [170], s=14, marker="D", facecolor="white", edgecolor=PAL["mid2"], lw=0.8)
ax.text(0.25, 170, "brain median", fontsize=6, va="center")
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) fold difference, rodent over primate, in every bulk comparison
ax = mm_axes(fig, 92, TOP, 28, H)
style_axes(ax)
F = NUM["folds"]
rows = [("Atlas, mouse vs human", "cm_mouse_human"), ("Atlas, rat vs human", "cm_rat_human"),
        ("Atlas, mouse vs macaque", "cm_mouse_macaque"), ("Atlas, rat vs macaque", "cm_rat_macaque"),
        ("TMS vs GTEx, TPM", "tms_gtex_raw"), ("TMS vs GTEx, rescaled", "tms_gtex_renorm"),
        ("Rat BodyMap vs GTEx", "rat_gtex_renorm"), ("Merkin, mouse vs macaque", "merkin_mouse_macaque"),
        ("Merkin, rat vs macaque", "merkin_rat_macaque")]
for j, (lab, key) in enumerate(rows):
    y = len(rows) - 1 - j
    c = PAL["magenta"] if ("mouse" in lab or "TMS" in lab) else PAL["peach"]
    ax.plot([1, F[key]], [y, y], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter([F[key]], [y], s=14, color=c, lw=0, zorder=3)
ax.axvline(10, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xscale("log")
ax.set_xlim(1, 400)
ax.set_xticks([1, 10, 100])
ax.set_xticklabels(["1", "10", "100"])
ax.minorticks_off()
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Rodent over primate (fold)")
panel_letter(fig, ax, "B", dx_mm=-31)

# (C) rat BodyMap: Slc6a9 in 11 adult organs
ax = mm_axes(fig, 141, TOP, 27, H)
style_axes(ax)
ORG = {"Brn": "brain", "Lvr": "liver", "Lng": "lung", "Spl": "spleen", "Adr": "adrenal", "Utr": "uterus",
       "Tst": "testis", "Kdn": "kidney", "Hrt": "heart", "Msc": "muscle", "Thm": "thymus"}
for j, (o, r) in enumerate(rbo.iterrows()):
    y = len(rbo) - 1 - j
    ax.barh(y, r["Slc6a9"], height=0.7, color=PAL["peach"] if o == "Lvr" else PAL["mid2"], lw=0)
ax.set_yticks(range(len(rbo)))
ax.set_yticklabels([ORG[o] for o in rbo.index][::-1])
ax.set_ylim(-0.6, len(rbo) - 0.4)
ax.tick_params(axis="y", length=0)
ax.set_xlabel(f"Rat {gene('Slc6a9')} (FPKM)")
ax.set_xlim(0, 1800)
ax.set_xticks([0, 500, 1000, 1500])
ax.set_xticklabels(["0", "500", "1,000", "1,500"])
panel_letter(fig, ax, "C", dx_mm=-15)

# (D) TMS livers: Slc6a9 against the hemoglobin gene Hbb-bs, with the level expected if all Slc6a9 came from blood
# (liver Hbb-bs x the median Slc6a9/Hbb-bs ratio of spleen); the least-squares fit is reported in the text
ax = mm_axes(fig, 13, BOT, 34, H)
style_axes(ax)
if set(tl.sex) - {"m", "f"}:
    raise ValueError(f"unexpected sex labels in TMS livers: {set(tl.sex)}")
ml, fl = tl[tl.sex == "m"], tl[tl.sex == "f"]          # filled, male livers; open, female livers
ax.scatter(ml["Hbb_bs_cpm"], ml["Slc6a9_cpm"], s=6, color=PAL["magenta"], lw=0, alpha=0.8, zorder=3)
ax.scatter(fl["Hbb_bs_cpm"], fl["Slc6a9_cpm"], s=6, facecolor="white", edgecolor=PAL["magenta"], lw=0.6, zorder=3)
bc = pd.read_csv(RES / "blood_check.tsv", sep="\t").set_index(["dataset", "reference", "marker"])
spl_ratio = float(bc.loc[("tms", "spleen", "Hbb-bs"), "ref_ratio"])
xx = np.array([0, tl["Hbb_bs_cpm"].max() * 1.05])
ax.plot(xx, spl_ratio * xx, color=PAL["ink2"], lw=0.8, ls=(0, (2, 2)), zorder=4)
ymax = tl["Slc6a9_cpm"].max() * 1.1
ax.set_xlim(0, xx[1])
ax.set_ylim(0, ymax)
ax.set_xlabel(f"Mouse liver {gene('Hbb')}-{gene('bs')} (CPM)")
ax.set_ylabel(f"Mouse liver {gene('Slc6a9')} (CPM)")
ax.text(xx[1] * 0.99, ymax * 0.12, "expected from blood", fontsize=6, va="center", ha="right")
panel_letter(fig, ax, "D", dx_mm=-11)

# (E) mouse liver cell types: fraction of cells with any Slc6a9 count (at least 30 cells)
ax = mm_axes(fig, 84, BOT, 34, H)
style_axes(ax)
LBL = {"hepatocyte": "hepatocyte", "endothelial cell of hepatic sinusoid": "sinusoidal EC", "Kupffer cell": "Kupffer",
       "B cell": "B cell", "natural killer cell": "NK cell", "myeloid leukocyte": "myeloid", "mature NK T cell": "NK T cell",
       "hepatic stellate cell": "stellate", "CD8-positive, alpha-beta T cell": "CD8 T cell",
       "CD4-positive, alpha-beta T cell": "CD4 T cell", "T cell": "T cell", "neutrophil": "neutrophil",
       "plasmacytoid dendritic cell": "pDC"}
keep = ["hepatocyte", "endothelial cell of hepatic sinusoid", "Kupffer cell", "B cell", "natural killer cell",
        "myeloid leukocyte"]
w = 0.38
for k, (ds, c) in enumerate([("smartseq2", PAL["magenta"]), ("10x", PAL["magenta_light"])]):
    d = mmc[(mmc.dataset == ds) & (mmc.n_cells >= 30)].set_index("cell_type")
    for i, ct in enumerate(keep):
        if ct in d.index:
            ax.bar(i + (k - 0.5) * w, 100 * d.loc[ct, "Slc6a9_frac"], width=w, color=c, lw=0)
ax.set_xticks(range(len(keep)))
ax.set_xticklabels([LBL[c] for c in keep], rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(keep) - 0.4)
ax.set_ylim(0, 32)
ax.set_ylabel(f"Cells with {gene('Slc6a9')} (%)")
for k, (lab, c) in enumerate([("plate", PAL["magenta"]), ("droplet", PAL["magenta_light"])]):
    ax.scatter([2.9], [30 - k * 3.2], s=10, marker="s", color=c, lw=0)
    ax.text(3.15, 30 - k * 3.2, lab, fontsize=6, va="center")
panel_letter(fig, ax, "E", dx_mm=-11)

# (F) hepatocytes across species: fraction with any SLC6A9 count
ax = mm_axes(fig, 134, BOT, 34, H)
style_axes(ax)
S = NUM["sc"]
HH = S["human_hepatocytes"]
bars = [("mouse, plate", S["smartseq2"]["hbneg_frac"], PAL["magenta"]),
        ("mouse, droplet", S["10x"]["hbneg_frac"], PAL["magenta_light"]),
        ("human, TS", HH["tabula_sapiens_cell"]["frac"], PAL["blue"]),
        ("human, Andrews", HH["andrews_cell"]["frac"], PAL["blue"]),
        ("Andrews nuclei", HH["andrews_nucleus"]["frac"], PAL["blue"]),
        ("Guilliams nuclei", HH["guilliams_nucleus"]["frac"], PAL["blue"])]
for i, (lab, v, c) in enumerate(bars):
    ax.bar(i, 100 * v, width=0.65, color=c, lw=0)
ax.set_xticks(range(len(bars)))
ax.set_xticklabels([b[0] for b in bars], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(bars) - 0.4)
ax.set_ylim(0, 32)
ax.set_ylabel(f"Hepatocytes with {gene('SLC6A9')} (%)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
