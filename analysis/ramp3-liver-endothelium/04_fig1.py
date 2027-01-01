"""Figure 1: adult primate livers carry far more RAMP3 RNA than mouse and rat livers, and in human livers it sits in
sinusoidal endothelial cells. Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png
to the site."""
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
cm = pd.read_csv(RES / "cm_adult_liver.tsv", sep="\t")
traj = pd.read_csv(RES / "cm_stage_liver.tsv", sep="\t")
gl = pd.read_csv(RES / "gtex_liver_samples.tsv", sep="\t", index_col=0)
hs = pd.read_csv(RES / "sc_human_liver_celltypes.tsv", sep="\t")
mm = pd.read_csv(RES / "sc_mouse_liver_celltypes.tsv", sep="\t")

SP = ["human", "macaque", "opossum", "rat", "mouse"]
COL = {"human": PAL["blue"], "macaque": PAL["violet_mid"], "opossum": PAL["sage"], "rat": PAL["peach"],
       "mouse": PAL["magenta"]}
rng = np.random.default_rng(11)
FLOOR = 0.01

fig = new_figure(112)
TOP, BOT, H = 66, 12, 38

# (A) adult liver RAMP3 in five mammals (organ development atlas, rescaled RPKM)
ax = mm_axes(fig, 13, TOP, 30, H)
style_axes(ax)
r3 = cm[cm.gene == "RAMP3"].set_index("species")
for i, sp in enumerate(SP):
    v = np.array([float(x) for x in str(r3.loc[sp, "norm_values"]).split(";")])
    ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), np.maximum(v, FLOOR), s=6, color=COL[sp], lw=0, alpha=0.9, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [max(r3.loc[sp, "norm_median"], FLOOR)] * 2, color=INK, lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(FLOOR * 0.8, 100)
ax.set_yticks([0.01, 0.1, 1, 10, 100])
ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
ax.minorticks_off()
ax.set_xticks(range(len(SP)))
ax.set_xticklabels(SP, rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(SP) - 0.4)
ax.set_ylabel(f"Adult liver {gene('RAMP3')} (rescaled RPKM)")
panel_letter(fig, ax, "A", dx_mm=-11)
# species legend (A and F)
lg = mm_axes(fig, 47, TOP + 8, 12, 26)
lg.axis("off")
for k, sp in enumerate(SP):
    lg.scatter([0.1], [1 - k * 0.22], s=10, color=COL[sp], lw=0)
    lg.text(0.35, 1 - k * 0.22, sp, fontsize=6, va="center")
lg.set_xlim(0, 1.6)
lg.set_ylim(-0.05, 1.1)

# (B) fold difference, primate over rodent: liver comparisons, then heart comparisons for contrast
ax = mm_axes(fig, 95, TOP, 28, H)
style_axes(ax)
FL, FH = NUM["folds_liver"], NUM["folds_heart"]
rows = [("Atlas, human vs mouse", FL["cm_human_mouse"], "mouse", True),
        ("Atlas, human vs rat", FL["cm_human_rat"], "rat", True),
        ("Atlas, macaque vs mouse", FL["cm_macaque_mouse"], "mouse", True),
        ("Atlas, macaque vs rat", FL["cm_macaque_rat"], "rat", True),
        ("GTEx vs TMS, rescaled", FL["gtex_tms_renorm"], "mouse", True),
        ("GTEx vs TMS, TPM", FL["gtex_tms_raw"], "mouse", True),
        ("Brawand, human vs mouse", FL["brawand_human_mouse"], "mouse", True),
        ("Brawand, macaque vs mouse", FL["brawand_macaque_mouse"], "mouse", True),
        ("Merkin, macaque vs mouse", FL["merkin_macaque_mouse"], "mouse", True),
        ("Merkin, macaque vs rat", FL["merkin_macaque_rat"], "rat", True),
        ("Heart: atlas, human vs mouse", FH["cm_human_mouse"], "mouse", False),
        ("Heart: GTEx vs TMS, TPM", FH["gtex_tms_raw"], "mouse", False),
        ("Heart: Brawand", FH["brawand_human_mouse"], "mouse", False),
        ("Heart: Merkin", FH["merkin_macaque_mouse"], "mouse", False)]
n = len(rows)
for j, (lab, v, rod, liver) in enumerate(rows):
    y = n - 1 - j + (0 if liver else -0.6)
    c = (PAL["magenta"] if rod == "mouse" else PAL["peach"]) if liver else PAL["mid2"]
    ax.plot([1, v], [y, y], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter([v], [y], s=12, color=c, lw=0, zorder=3)
ax.axvline(10, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xscale("log")
ax.set_xlim(0.8, 300)
ax.set_xticks([1, 10, 100])
ax.set_xticklabels(["1", "10", "100"])
ax.minorticks_off()
ys = [n - 1 - j + (0 if r[3] else -0.6) for j, r in enumerate(rows)]
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows], fontsize=5.5)
ax.set_ylim(min(ys) - 0.6, n - 0.4)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Primate over rodent (fold)")
panel_letter(fig, ax, "B", dx_mm=-33)

# (C) GTEx liver samples: RAMP3 tracks the sinusoidal endothelial marker CLEC4G
ax = mm_axes(fig, 137, TOP, 31, H)
style_axes(ax)
ax.scatter(gl["CLEC4G"] + 0.1, gl["RAMP3"] + 0.1, s=4, color=PAL["blue"], lw=0, alpha=0.7)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(min(0.3, float((gl["CLEC4G"] + 0.1).min()) * 0.8), max(400, float((gl["CLEC4G"] + 0.1).max()) * 1.25))
ax.set_ylim(min(0.3, float((gl["RAMP3"] + 0.1).min()) * 0.8), max(100, float((gl["RAMP3"] + 0.1).max()) * 1.25))
ax.set_xticks([1, 10, 100])
ax.set_xticklabels(["1", "10", "100"])
ax.set_yticks([1, 10])
ax.set_yticklabels(["1", "10"])
ax.minorticks_off()
ax.set_xlabel(f"{gene('CLEC4G')} (TPM)")
ax.set_ylabel(f"Liver {gene('RAMP3')} (TPM)")
rho = NUM["gtex_tms"]["Liver"]["spearman"]
ax.text(0.4, 70, f"Spearman rho {rho['CLEC4G']:.2f}", fontsize=6, va="center")
ax.text(0.4, 42, f"rho with {gene('ALB')} {rho['ALB']:.2f}", fontsize=6, va="center")
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) human liver cell types (Tabula Sapiens, at least 30 cells) ranked by RAMP3
ax = mm_axes(fig, 37, BOT, 26, H)
style_axes(ax)
ts = hs[(hs.dataset == "tabula_sapiens") & (hs.n_cells >= 30)].sort_values("RAMP3_cp10k", ascending=False).head(10)
LBL = {"endothelial cell of hepatic sinusoid": "sinusoidal endothelial", "endothelial cell": "other endothelial",
       "mature NK T cell": "NK T cell", "intrahepatic cholangiocyte": "cholangiocyte",
       "liver dendritic cell": "dendritic cell"}
for j, r in enumerate(ts.itertuples()):
    y = len(ts) - 1 - j
    c = PAL["blue"] if r.cell_type == "endothelial cell of hepatic sinusoid" else PAL["mid2"]
    ax.barh(y, r.RAMP3_cp10k, height=0.7, color=c, lw=0)
ax.set_yticks(range(len(ts)))
ax.set_yticklabels([LBL.get(c, c) for c in ts.cell_type][::-1])
ax.set_ylim(-0.6, len(ts) - 0.4)
ax.tick_params(axis="y", length=0)
ax.set_xlabel(f"{gene('RAMP3')} (CP10K)")
ax.set_xlim(0, 4.5)
panel_letter(fig, ax, "D", dx_mm=-35)

# (E) sinusoidal endothelial cells: RAMP3, RAMP2 and CALCRL in human and mouse
ax = mm_axes(fig, 84, BOT, 34, H)
style_axes(ax)
S = NUM["sc"]
grp = [("human, TS", S["ts_lsec"]), ("human, Andrews", S["andrews_lsec_cell"]), ("human, Guilliams", S["guilliams_ec_cell"]),
       ("mouse, plate", S["mouse_ss2_lsec"]), ("mouse, droplet", S["mouse_10x_lsec"])]
gs = [("RAMP3", PAL["blue"]), ("RAMP2", PAL["mid"]), ("CALCRL", PAL["ink2"])]  # gene colors kept apart from species colors
w = 0.26
for i, (_, d) in enumerate(grp):
    for k, (gname, c) in enumerate(gs):
        ax.bar(i + (k - 1) * w, d[gname], width=w, color=c, lw=0)
ax.set_xticks(range(len(grp)))
ax.set_xticklabels([g[0] for g in grp], rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.55, len(grp) - 0.45)
ax.set_ylim(0, 16)
ax.set_ylabel("Mean CP10K")
for k, (gname, c) in enumerate(gs):
    ax.scatter([-0.35], [15 - k * 1.6], s=10, marker="s", color=c, lw=0)
    ax.text(-0.2, 15 - k * 1.6, gene(gname), fontsize=6, va="center")
panel_letter(fig, ax, "E", dx_mm=-11)

# (F) RAMP3 through liver development; stages placed relative to birth
ax = mm_axes(fig, 134, BOT, 34, H)
style_axes(ax)
BIRTH = {"human": "newborn", "macaque": "P0", "mouse": "P0", "rat": "P0"}
for sp in ["human", "macaque", "rat", "mouse"]:
    d = traj[traj.species == sp].sort_values("order")
    b = int(d[d.stage == BIRTH[sp]]["order"].iloc[0])
    x = d["order"].values - b
    ax.plot(x, np.maximum(d["median_rpkm"].values, FLOOR), color=COL[sp], lw=0.9, zorder=3)
    a = d[d.adult]
    ax.scatter(a["order"].values - b, np.maximum(a["median_rpkm"].values, FLOOR), s=7, color=COL[sp], lw=0, zorder=4)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yscale("log")
ax.set_ylim(FLOOR * 0.8, 100)
ax.set_yticks([0.01, 0.1, 1, 10, 100])
ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
ax.minorticks_off()
ax.set_xlabel("Stage, counted from birth")
ax.set_ylabel(f"Liver {gene('RAMP3')} (RPKM)")
ax.text(0.3, 70, "birth", fontsize=6, ha="left", va="center")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
