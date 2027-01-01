"""Figure 1: adult primate hearts carry far more RAMP1 RNA than mouse and rat hearts, and in human hearts it sits mostly
in cardiomyocytes. Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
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
cm = pd.read_csv(RES / "cm_adult_heart.tsv", sep="\t")
traj = pd.read_csv(RES / "cm_stage_heart.tsv", sep="\t")
hs = pd.read_csv(RES / "sc_human_heart_celltypes.tsv", sep="\t").set_index("cell_type")
hsus = pd.read_csv(RES / "sc_human_heart_celltype_suspension.tsv", sep="\t")
hnuc = hsus[hsus.suspension_type == "nucleus"].set_index("cell_type")   # nuclei only, like the cardiomyocytes
mm = pd.read_csv(RES / "sc_mouse_heart_celltypes.tsv", sep="\t")

SP = ["human", "macaque", "rabbit", "rat", "mouse"]
COL = {"human": PAL["blue"], "macaque": PAL["violet_mid"], "rabbit": PAL["sage"], "rat": PAL["peach"],
       "mouse": PAL["magenta"]}
rng = np.random.default_rng(11)

fig = new_figure(112)
TOP, BOT, H = 66, 12, 38

# (A) adult heart RAMP1 in five mammals (organ development atlas, rescaled RPKM)
ax = mm_axes(fig, 13, TOP, 30, H)
style_axes(ax)
r1 = cm[cm.gene == "RAMP1"].set_index("species")
for i, sp in enumerate(SP):
    v = np.array([float(x) for x in str(r1.loc[sp, "norm_values"]).split(";")])
    ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=6, color=COL[sp], lw=0, alpha=0.9, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [r1.loc[sp, "norm_median"]] * 2, color=INK, lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.8, 1500)
ax.set_yticks([1, 10, 100, 1000])
ax.set_yticklabels(["1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_xticks(range(len(SP)))
ax.set_xticklabels(SP, rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(SP) - 0.4)
ax.set_ylabel(f"Adult heart {gene('RAMP1')} (rescaled RPKM)")
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) fold difference, primate over rodent, in every comparison
ax = mm_axes(fig, 95, TOP, 28, H)
style_axes(ax)
F = NUM["folds"]
rows = [("Atlas, human vs mouse", "cm_human_mouse"), ("Atlas, human vs rat", "cm_human_rat"),
        ("Atlas, macaque vs mouse", "cm_macaque_mouse"), ("Atlas, macaque vs rat", "cm_macaque_rat"),
        ("GTEx vs TMS, rescaled", "gtex_tms_renorm"), ("GTEx vs TMS, TPM", "gtex_tms_raw"),
        ("GTEx vs rat BodyMap", "gtex_rat_renorm"), ("Brawand, human vs mouse", "brawand_human_mouse"),
        ("Merkin, macaque vs mouse", "merkin_rhesus_mouse"), ("Merkin, macaque vs rat", "merkin_rhesus_rat")]
for j, (lab, key) in enumerate(rows):
    y = len(rows) - 1 - j
    rodent = PAL["magenta"] if "mouse" in lab or "TMS" in lab else PAL["peach"]
    ax.plot([1, F[key]], [y, y], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter([F[key]], [y], s=14, color=rodent, lw=0, zorder=3)
ax.axvline(10, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xscale("log")
ax.set_xlim(1, 300)
ax.set_xticks([1, 10, 100])
ax.set_xticklabels(["1", "10", "100"])
ax.minorticks_off()
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Primate over rodent (fold)")
panel_letter(fig, ax, "B", dx_mm=-31)

# (C) RAMP1 through heart development; stages placed relative to birth
ax = mm_axes(fig, 137, TOP, 31, H)
style_axes(ax)
BIRTH = {"human": "newborn", "macaque": "P0", "rabbit": "P0", "mouse": "P0", "rat": "P0"}
for sp in SP:
    d = traj[traj.species == sp].sort_values("order")
    b = int(d[d.stage == BIRTH[sp]]["order"].iloc[0])
    x = d["order"].values - b
    ax.plot(x, d["median_rpkm"].values, color=COL[sp], lw=0.9, zorder=3)
    a = d[d.adult]
    ax.scatter(a["order"].values - b, a["median_rpkm"].values, s=7, color=COL[sp], lw=0, zorder=4)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yscale("log")
ax.set_ylim(0.5, 1000)
ax.set_yticks([1, 10, 100, 1000])
ax.set_yticklabels(["1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_xlabel("Stages before and after birth")
ax.set_ylabel(f"Heart {gene('RAMP1')} (RPKM)")
ax.text(0.3, 700, "birth", fontsize=6, ha="left", va="center")
panel_letter(fig, ax, "C", dx_mm=-11)
# legend for species colors (A and C)
lg = mm_axes(fig, 47, TOP + 8, 12, 26)
lg.axis("off")
for k, sp in enumerate(SP):
    lg.scatter([0.1], [1 - k * 0.22], s=10, color=COL[sp], lw=0)
    lg.text(0.35, 1 - k * 0.22, sp, fontsize=6, va="center")
lg.set_xlim(0, 1.6)
lg.set_ylim(-0.05, 1.1)

# (D) human heart cell types ranked by RAMP1 (cell types with >= 1,000 cells)
ax = mm_axes(fig, 37, BOT, 26, H)
style_axes(ax)
big = hs[hs.n_cells >= 1000].sort_values("RAMP1_cp10k", ascending=False).head(10)
LBL = {"regular ventricular cardiac myocyte": "ventricular cardiomyocyte", "regular atrial cardiac myocyte": "atrial cardiomyocyte",
       "native cell": "unassigned", "natural killer cell": "NK cell", "mature NK T cell": "NK T cell",
       "smooth muscle cell": "smooth muscle", "endothelial cell": "endothelial", "capillary endothelial cell": "capillary endothelial",
       "CD4-positive, alpha-beta cytotoxic T cell": "CD4 T cell", "neural cell": "neural", "dendritic cell": "dendritic",
       "fibroblast": "fibroblast", "pericyte": "pericyte", "macrophage": "macrophage", "B cell": "B cell",
       "mast cell": "mast cell", "vein endothelial cell": "vein endothelial", "endothelial cell of artery": "arterial endothelial"}
for j, (ct, r) in enumerate(big.iterrows()):
    y = len(big) - 1 - j
    c = PAL["blue"] if "cardiac myocyte" in ct else PAL["mid2"]
    ax.barh(y, r["RAMP1_cp10k"], height=0.7, color=c, lw=0)
ax.set_yticks(range(len(big)))
ax.set_yticklabels([LBL.get(ct, ct) for ct in big.index][::-1])
ax.set_ylim(-0.6, len(big) - 0.4)
ax.tick_params(axis="y", length=0)
ax.set_xlabel(f"{gene('RAMP1')} (CP10K)")
ax.set_xlim(0, 1.8)
panel_letter(fig, ax, "D", dx_mm=-35)

# (E) RAMP1 and its receptor partners in nuclei of human ventricular cardiomyocytes, endothelial cells, and fibroblasts
ax = mm_axes(fig, 84, BOT, 34, H)
style_axes(ax)
cts = [("regular ventricular cardiac myocyte", "ventricular myocyte"), ("capillary endothelial cell", "capillary EC"),
       ("vein endothelial cell", "vein EC"), ("fibroblast", "fibroblast")]
gs = [("RAMP1", PAL["blue"]), ("CALCRL", PAL["ink2"]), ("CALCR", PAL["mid"])]  # grays, so partner genes are not read as species colors
w = 0.26
FLOOR = 0.003
for i, (ct, _) in enumerate(cts):
    for k, (g, c) in enumerate(gs):
        v = max(hnuc.loc[ct, f"{g}_cp10k"], FLOOR)
        ax.bar(i + (k - 1) * w, v, width=w, color=c, lw=0, bottom=0)
ax.set_yscale("log")
ax.set_ylim(FLOOR, 20)
ax.set_yticks([0.01, 0.1, 1, 10])
ax.set_yticklabels(["0.01", "0.1", "1", "10"])
ax.minorticks_off()
ax.set_xticks(range(len(cts)))
ax.set_xticklabels([c[1] for c in cts], rotation=30, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.55, len(cts) - 0.45)
ax.set_ylabel("Mean CP10K")
for k, (g, c) in enumerate(gs):
    ax.scatter([-0.42], [14 / (2.2 ** k)], s=10, marker="s", color=c, lw=0)
    ax.text(-0.27, 14 / (2.2 ** k), gene(g), fontsize=6, va="center")
panel_letter(fig, ax, "E", dx_mm=-11)

# (F) cardiomyocytes across species: mean CP10K and fraction of cells with any RAMP1 count
ax = mm_axes(fig, 134, BOT, 34, H)
style_axes(ax)
H_ = NUM["human_sc"]["vcm"]
M1, M2 = NUM["mouse_sc"]["ss2_vcm"], NUM["mouse_sc"]["tenx_cm"]
bars = [("human\nnuclei", H_["cp10k"], H_["frac"], PAL["blue"]), ("mouse\nplate", M1["cp10k"], M1["frac"], PAL["magenta"]),
        ("mouse\ndroplet", M2["cp10k"], M2["frac"], PAL["magenta_light"])]
for i, (lab, v, f, c) in enumerate(bars):
    ax.bar(i, v, width=0.6, color=c, lw=0)
ax.set_xticks(range(len(bars)))
ax.set_xticklabels([b[0] for b in bars], fontsize=6)
ax.set_xlim(-0.6, len(bars) - 0.4)
ax.set_ylim(0, 1.7)
ax.set_ylabel(f"Cardiomyocyte {gene('RAMP1')} (CP10K)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
