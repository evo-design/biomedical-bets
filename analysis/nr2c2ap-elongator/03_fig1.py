#!/usr/bin/env python3
"""Figure 1: NR2C2AP's CRISPR fitness profile tracks the Elongator / tRNA wobble-uridine modification pathway.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and site/assets/figures/nr2c2ap-elongator/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, save, style_axes  # noqa: E402

RES = HERE / "results"
NJ = json.loads((HERE / "numbers.json").read_text())
N1, D = NJ["01_compute"], NJ["02_derived"]
PW, OTH, FOC, INK2 = PAL["blue"], PAL["mid"], PAL["magenta"], PAL["ink2"]
ELONGATOR = ["ELP1", "ELP2", "ELP3", "ELP4", "ELP5", "ELP6"]
PATHWAY = ELONGATOR + ["KTI12", "DPH3", "ALKBH8", "TRMT112", "CTU1", "CTU2", "URM1", "MOCS3"]
CORE9 = ELONGATOR + ["KTI12", "CTU2", "URM1"]


def letter(fig, x_mm, y_mm, s):
    W, H = fig.get_size_inches() * 25.4
    fig.text(x_mm / W, y_mm / H, s, fontsize=9, fontweight="bold", color=INK, ha="left", va="top")


H_MM = 118
fig = new_figure(H_MM)

# ------------------------------------------------------------------ A: schematic of the mcm5s2U34 pathway
ax = mm_axes(fig, 2, 64, 54, 50)
ax.set_xlim(0, 54)
ax.set_ylim(0, 50)
ax.axis("off")
steps = [(46.0, "U34"), (33.0, "cm5U34"), (20.0, "mcm5U34"), (7.0, "mcm5s2U34")]
for y, lab in steps:
    ax.add_patch(FancyBboxPatch((3.0, y - 2.6), 15.0, 5.2, boxstyle="round,pad=0,rounding_size=1.4",
                                facecolor=PAL["light"], edgecolor="none"))
    ax.text(10.5, y, lab, fontsize=6, ha="center", va="center")
enz = [("Elongator (ELP1-6)\nwith KTI12 and DPH3", PAL["blue_light"]), ("ALKBH8 with TRMT112", PAL["blue_light"]),
       ("CTU1-CTU2 with\nURM1 and MOCS3", PAL["blue_light"])]
for k, (lab, col) in enumerate(enz):
    y0, y1 = steps[k][0] - 2.9, steps[k + 1][0] + 2.9
    ax.annotate("", xy=(10.5, y1), xytext=(10.5, y0),
                arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.6, mutation_scale=6))
    ym = (steps[k][0] + steps[k + 1][0]) / 2
    ax.add_patch(FancyBboxPatch((21.0, ym - 3.4), 21.5, 6.8, boxstyle="round,pad=0,rounding_size=1.4",
                                facecolor=col, edgecolor="none"))
    ax.text(31.75, ym, lab, fontsize=5.5, ha="center", va="center", linespacing=1.1)
    ax.plot([12.2, 21.0], [ym, ym], color=INK2, lw=0.4)
# NR2C2AP: co-essential with the enzymes, step unknown
ax.add_patch(FancyBboxPatch((44.0, 21.5), 10.0, 8.6, boxstyle="round,pad=0,rounding_size=1.4",
                            facecolor=PAL["magenta_light"], edgecolor="none"))
ax.text(49.0, 25.8, "NR2C2AP\n(step\nunknown)", fontsize=5.5, ha="center", va="center", linespacing=1.1)
for ym in [(steps[0][0] + steps[1][0]) / 2, (steps[2][0] + steps[3][0]) / 2]:
    ax.plot([49.0, 49.0, 42.5], [30.1 if ym > 25 else 21.5, ym, ym], color=FOC, lw=0.6, ls=(0, (2, 1.5)))
letter(fig, 1, 117, "A")

# ------------------------------------------------------------------ B: top DepMap partners
top = pd.read_csv(RES / "top_partners.tsv", sep="\t")
t = top[top["dataset"] == "DepMap PC5"].sort_values("rank").head(15)
named = pd.read_csv(RES / "named_partners.tsv", sep="\t")
nr = named[(named["dataset"] == "DepMap PC5") & (named["gene"] == "NR2C2")].iloc[0]
ax = mm_axes(fig, 73, 66, 34, 47)
style_axes(ax)
labels = list(t["gene"]) + ["NR2C2"]
vals = list(t["r"]) + [nr["r"]]
cols = [PW if g in PATHWAY else OTH for g in t["gene"]] + [PAL["wheat"]]
ypos = list(range(len(t))) + [len(t) + 1.2]
ax.barh(ypos, vals, color=cols, height=0.72, edgecolor="none")
ax.set_yticks(ypos)
ax.set_yticklabels([gene(g) for g in labels], fontsize=5.5)
ax.invert_yaxis()
ax.set_xlim(0, 0.5)
ax.set_xticks([0, 0.2, 0.4])
ax.set_xlabel(f"Correlation with {gene('NR2C2AP')}")
ax.text(max(nr["r"], 0) + 0.012, len(t) + 1.2, f"rank {int(nr['rank']):,}", fontsize=5.5, va="center")
ax.tick_params(axis="y", length=0, pad=1.5)
ax.spines["left"].set_visible(False)
letter(fig, 58, 117, "B")

# ------------------------------------------------------------------ C: genome-wide core-set score
sc = pd.read_csv(RES / "depmap_pc5_core9_score.tsv", sep="\t")
ax = mm_axes(fig, 122, 66, 46, 47)
style_axes(ax)
bins = np.linspace(-0.15, 0.45, 61)
ax.hist(sc["meanr_core9"], bins=bins, color=OTH, edgecolor="none", log=True)
p99 = N1["depmap_pc5"]["random9_p99"]
ax.axvline(p99, color=INK2, lw=0.6, ls=(0, (2, 1.5)))
ax.text(p99 + 0.008, 3000, "random sets,\n99th percentile", fontsize=5.5, va="center", ha="left", linespacing=1.1)
lab = {"NR2C2AP": FOC, "MOCS3": PW, "CTU1": PW, "DPH3": PW, "ALKBH8": PW}
ys = {"NR2C2AP": 60, "MOCS3": 22, "CTU1": 4.5, "DPH3": 9, "ALKBH8": 22}
for g, col in lab.items():
    v = float(sc.loc[sc["gene"] == g, "meanr_core9"].iloc[0])
    ax.plot([v, v], [0.7, ys[g] * 0.75], color=col, lw=0.8)
    ax.text(v, ys[g], gene(g), fontsize=5.5, ha="center", va="bottom")
ax.set_xlim(-0.15, 0.48)
ax.set_ylim(0.7, 2e4)
ax.set_xlabel("Mean correlation with nine core genes")
ax.set_ylabel("Genes")
letter(fig, 109, 117, "C")

# ------------------------------------------------------------------ D: DepMap against Project Score
b = pd.read_csv(RES / "depmap_vs_projectscore.tsv", sep="\t")
ax = mm_axes(fig, 12, 11, 40, 40)
style_axes(ax)
o = b[~b["in_pathway"]]
ax.scatter(o["r_depmap"], o["r_projectscore"], s=1.2, color=OTH, edgecolor="none", rasterized=True)
p = b[b["in_pathway"]]
ax.scatter(p["r_depmap"], p["r_projectscore"], s=9, color=PW, edgecolor="white", linewidth=0.3, zorder=3)
for g, (dx, dy, ha) in {"ELP4": (-0.012, 0.012, "right"), "KTI12": (0.012, 0.0, "left"),
                        "CTU2": (0.012, -0.02, "left"), "DPH3": (-0.012, 0.012, "right"),
                        "TRMT112": (0.012, 0.0, "left")}.items():
    r = b[b["gene"] == g].iloc[0]
    ax.text(r["r_depmap"] + dx, r["r_projectscore"] + dy, gene(g), fontsize=5.5, ha=ha, va="center")
ax.set_xlim(-0.25, 0.5)
ax.set_ylim(-0.3, 0.6)
ax.set_xticks([-0.2, 0, 0.2, 0.4])
ax.set_xlabel("Correlation in DepMap")
ax.set_ylabel("Correlation in Project Score")
letter(fig, 1, 57, "D")

# ------------------------------------------------------------------ E: specificity by gene group
g = named[named["dataset"] == "DepMap PC5"]
order = ["Elongator", "Thiolation", "Methylation", "DPH3", "Diphthamide only", "Cytosolic Fe-S assembly",
         "Other tRNA modification", "Namesake"]
short = {"Elongator": f"Elongator and {gene('KTI12')}", "Thiolation": "Thiolation",
         "Methylation": f"{gene('ALKBH8')}, {gene('TRMT112')}", "DPH3": gene("DPH3"),
         "Diphthamide only": "Diphthamide only", "Cytosolic Fe-S assembly": "Cytosolic Fe-S",
         "Other tRNA modification": "Other tRNA enzymes", "Namesake": f"{gene('NR2C2')}, {gene('NR2C1')}"}
ax = mm_axes(fig, 84, 11, 30, 40)
style_axes(ax)
rng = np.random.default_rng(7)
for i, grp in enumerate(order):
    x = g[g["group"] == grp]
    col = PW if grp in ("Elongator", "Thiolation", "Methylation", "DPH3") else (PAL["wheat"] if grp == "Namesake" else OTH)
    jit = rng.uniform(-0.18, 0.18, len(x))
    ax.scatter(x["r"], i + jit, s=7, color=col, edgecolor="white", linewidth=0.3, zorder=3)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
for gname, dy in [("TRMT112", 0.0), ("MMS19", -0.38), ("GLRX3", 0.38), ("ADAT2", 0.0)]:
    r = g[g["gene"] == gname].iloc[0]
    yi = order.index(r["group"])
    ax.text(r["r"] + 0.02, yi + dy, gene(gname), fontsize=5.0, va="center", ha="left")
ax.set_yticks(range(len(order)))
ax.set_yticklabels([short[k] for k in order], fontsize=5.5)
ax.invert_yaxis()
ax.set_xlim(-0.1, 0.5)
ax.set_xticks([0, 0.2, 0.4])
ax.set_xlabel(f"Correlation with {gene('NR2C2AP')}")
ax.tick_params(axis="y", length=0, pad=1.5)
ax.spines["left"].set_visible(False)
letter(fig, 57, 57, "E")

# ------------------------------------------------------------------ F: pathway pairs, DepMap against HAP1
pp = pd.read_csv(RES / "pathway_pairs.tsv", sep="\t")
hap = N1["hap1"]["target_r"]
deptr = {k: v for k, v in N1["depmap_pc5"]["r"].items() if k in hap}
ax = mm_axes(fig, 130, 11, 38, 40)
style_axes(ax)
for i, ds in enumerate(["DepMap PC5", "HAP1 qGI"]):
    x = pp[pp["dataset"] == ds]["r"].to_numpy()
    jit = rng.uniform(-0.16, 0.16, len(x))
    ax.scatter(i - 0.2 + jit, x, s=5, color=PW, edgecolor="none", alpha=0.85, zorder=3)
    ax.plot([i - 0.38, i - 0.02], [np.median(x)] * 2, color=INK, lw=0.8, zorder=4)
    y = np.array(list((deptr if i == 0 else hap).values()))
    jit = rng.uniform(-0.12, 0.12, len(y))
    ax.scatter(i + 0.22 + jit, y, s=5, color=FOC, edgecolor="none", alpha=0.9, zorder=3)
    ax.plot([i + 0.06, i + 0.38], [np.median(y)] * 2, color=INK, lw=0.8, zorder=4)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks([0, 1])
ax.set_xticklabels(["DepMap", "HAP1 genetic\ninteractions"])
ax.set_xlim(-0.55, 1.55)
ax.set_ylim(-0.25, 0.85)
ax.set_ylabel("Correlation")
ax.scatter([], [], s=6, color=PW, label="Pathway gene pairs")
ax.scatter([], [], s=6, color=FOC, label=f"{gene('NR2C2AP')} with pathway genes")
ax.legend(loc="upper right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.0)
letter(fig, 117, 57, "F")

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote fig1")
