"""Figure 1: rs56278466-G lowers plasma MRC1 and raises 160 plasma proteins, nearly all glycoproteins, enriched for
neural adhesion molecules; other MRC1-region variants do not all share the inverse pattern."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

RES = A / "results"
N = json.load(open(A / "numbers.json"))
hub = pd.read_csv(RES / "hub_effects.tsv", sep="\t").sort_values("beta", ascending=False).reset_index(drop=True)
rv = pd.read_csv(RES / "region_variants.tsv", sep="\t")
pt = pd.read_csv(RES / "point_rows.tsv", sep="\t").set_index("measure")
Z = 1.959964
C_NA, C_GLY, C_NON, C_MRC1 = PAL["violet"], PAL["blue_light"], PAL["mid"], PAL["magenta"]

fig = new_figure(height_mm=128)

# A. Effects of G on the 161 proteins with a curated association at rs56278466, ranked, colored by class
ax = mm_axes(fig, 14, 80, 154, 40)
style_axes(ax)
col = np.where(hub.neural_adhesion, C_NA, np.where(hub.glyco, C_GLY, C_NON))
x = np.arange(len(hub))
ax.bar(x, hub.beta, width=0.8, color=col, lw=0)
xm = len(hub) + 3
ax.bar([xm], [pt.loc["MRC1", "beta"]], width=0.8, color=C_MRC1, lw=0)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xlim(-1.5, xm + 2)
ax.set_ylim(-0.15, 0.25)
assert len(hub) == N["hub_n"]
ax.set_xticks([0, 39, 79, 119, N["hub_n"] - 1])
ax.set_xticklabels(["1", "40", "80", "120", str(N["hub_n"])])
ax.set_xlabel("Proteins with a curated association at rs56278466, ranked by effect", labelpad=1)
ax.set_ylabel("Effect of G (SD per allele)")
ax.text(xm - 1.5, pt.loc["MRC1", "beta"] + 0.008, "MRC1 (cis)", ha="right", va="center", fontsize=6)
lab = ["PLXNB2", "NFASC", "NRCAM", "BCAN", "GOT1", "CNTN2", "TPK1", "NELL1", "ACAN", "L1CAM"]
last = -10
for p in lab:
    i = int(hub.index[hub.protein == p][0])
    b = hub.beta[i]
    xl = max(i, last + 3.2)
    last = xl
    ax.plot([i, i, xl], [b + 0.004, b + 0.012, b + 0.018], color=PAL["ink2"], lw=0.4)
    ax.text(xl, b + 0.02, p, rotation=90, ha="center", va="bottom", fontsize=6)
i = int(hub.index[hub.protein == "CLEC4G"][0])
ax.text(i - 1.5, hub.beta[i] + 0.012, "CLEC4G", ha="right", va="center", fontsize=6)
ax.legend(handles=[Patch(color=C_NA, label="Neural adhesion glycoprotein"),
                   Patch(color=C_GLY, label="Other glycoprotein"),
                   Patch(color=C_NON, label="Not annotated as glycoprotein"),
                   Patch(color=C_MRC1, label="MRC1 (cis effect)")],
          loc="upper right", bbox_to_anchor=(1.0, 1.02), fontsize=6, ncol=1)
panel_letter(fig, ax, "A", dx_mm=-12)

# B. Classes among the 161 proteins and the rest of the Olink panel
ax = mm_axes(fig, 37, 12, 26, 50)
style_axes(ax)
en, wi = N["enrichment"], N["enrichment_within"]
rows = [("Glycoprotein", en["glyco"]), ("Secreted or membrane", en["secreted_or_membrane"]),
        ("Cell adhesion", en["adhesion"]), ("Neural", en["neural"]), ("Neural adhesion", en["neural_adhesion"]),
        ("Neural adhesion,\namong glycoproteins", wi["glyco:neural_adhesion"]), ("Proteoglycan", en["proteoglycan"]),
        ("Cytosolic", en["cytosolic"])]
for k, (name, e) in enumerate(rows):
    y = len(rows) - 1 - k
    ax.barh(y + 0.19, 100 * e["hub_frac"], height=0.36, color=C_NA if "Neural adhesion" in name else PAL["violet_mid"])
    ax.barh(y - 0.19, 100 * e["rest_frac"], height=0.36, color=C_NON)
    o = e["odds_ratio"]
    ax.text(103, y, f"OR {o:.2f}" if o < 1 else f"OR {o:.1f}", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_xlabel("Proteins in class (%)")
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.legend(handles=[Patch(color=PAL["violet_mid"], label=f"{N['hub_n']} at rs56278466"),
                   Patch(color=C_NON, label=f"Rest of panel ({N['panel_rest']:,})")],
          loc="lower right", bbox_to_anchor=(1.02, 0.1), fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-25)

# C. MRC1-region variants: effects on plasma MRC1 and BCAN, oriented to the allele that raises BCAN
ax = mm_axes(fig, 92, 12, 34, 50)
style_axes(ax)
ax.axhline(0, color=INK, lw=0.5)
ax.axvline(0, color=INK, lw=0.5)
pc = {"inverse": PAL["violet"], "same direction": PAL["magenta"], "MRC1 only": PAL["blue"], "BCAN only": PAL["sage"],
      "neither": PAL["mid"]}
PNAME = {"inverse": "Inverse", "same direction": "Same direction", "MRC1 only": "MRC1 only", "BCAN only": "BCAN only",
         "neither": "Neither"}
for pat, g in rv.groupby("pattern"):
    big = g.rsid == "rs56278466"
    ax.scatter(g.MRC1_z[~big], g.BCAN_z[~big], s=9, color=pc[pat], lw=0, label=f"{PNAME[pat]} ({len(g)})", zorder=3)
    if big.any():
        ax.scatter(g.MRC1_z[big], g.BCAN_z[big], s=22, color=pc[pat], edgecolor=INK, lw=0.6, zorder=4)
LBL = {"rs72778312": "rs72778312/39", "rs201477480": "rs201477480\nrs181922661"}
for rs, dx, dy, ha in [("rs56278466", -1.5, 0.0, "right"), ("rs12359178", 1.5, -1.4, "right"),
                       ("rs4748422", 0.0, -1.4, "center"), ("rs72778312", 0.0, 1.6, "center"),
                       ("rs201477480", 0.5, 2.4, "left")]:
    r = rv[rv.rsid == rs].iloc[0]
    ax.text(r.MRC1_z + dx, r.BCAN_z + dy, LBL.get(rs, rs), ha=ha, va="center", fontsize=5.5)
assert rv.MRC1_z.min() > -38 and rv.MRC1_z.max() < 24
ax.set_xlim(-38, 24)
ax.set_xticks([-30, -20, -10, 0, 10, 20])
ax.set_xticklabels(["\u221230", "\u221220", "\u221210", "0", "10", "20"])
ax.set_ylim(-3, 21)
ax.set_xlabel("Plasma MRC1 (z)")
ax.set_ylabel("Plasma BCAN (z)")
ax.legend(loc="upper right", bbox_to_anchor=(1.08, 1.04), fontsize=5.5, handletextpad=0.1, labelspacing=0.2)
panel_letter(fig, ax, "C", dx_mm=-12)

# D. rs56278466-G on four proteins and five blood measures in the UK Biobank
ax = mm_axes(fig, 145, 12, 24, 50)
style_axes(ax)
groups = [("Proteins", ["MRC1", "CLEC4G", "BCAN", "CNTN2"]),
          ("Blood measures", ["AST", "albumin", "GGT", "monocytes", "neutrophils"])]
names = {"AST": "AST", "albumin": "Albumin", "GGT": "GGT", "monocytes": "Monocytes", "neutrophils": "Neutrophils"}
y, ticks, tl, heads = 0, [], [], []
for gname, ms in groups[::-1]:
    for m in ms[::-1]:
        r = pt.loc[m]
        c = C_MRC1 if m == "MRC1" else (C_NA if m in ("BCAN", "CNTN2") else PAL["ink2"])
        ax.errorbar(r.beta, y, xerr=Z * r.se, fmt="o", ms=2.8, color=c, ecolor=c, elinewidth=0.7, capsize=0)
        ticks.append(y)
        tl.append(names.get(m, m))
        y += 1
    heads.append((gname, y))
    y += 1.3
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(ticks)
ax.set_yticklabels(tl)
for gname, yy in heads:
    ax.text(0.03, yy - 0.15, gname, ha="left", va="center", fontsize=6, transform=ax.get_yaxis_transform())
ax.set_ylim(-0.7, y - 0.6)
ax.set_xlim(-0.17, 0.17)
ax.set_xticks([-0.15, 0, 0.15])
ax.set_xticklabels(["\u22120.15", "0", "0.15"])
ax.set_xlabel("Effect of G (SD)")
panel_letter(fig, ax, "D", dx_mm=-17)

audit_text(fig)
out = A / "figures" / "fig1"
save(fig, str(out))
site = A.parents[1] / "site" / "assets" / "figures" / "mrc1-glycoprotein-hub"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
