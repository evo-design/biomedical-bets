"""Figure 1: same-patient biopsies whose expression identities look exchanged (reads results/ and numbers.json only)."""
import json
import shutil
import sys

import matplotlib
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import FIG, HERE, RES, SLUG

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
ide = json.load(open(RES / "identity.json"))
t = pd.read_csv(RES / "identity_all.tsv", sep="\t")
rp = pd.read_csv(RES / "reciprocal_patients.tsv", sep="\t")
kinds = pd.read_csv(RES / "reciprocal_kinds.tsv", sep="\t")

ILE, COL, SWAP, META = PAL["blue"], PAL["mid"], PAL["magenta"], PAL["violet"]
ILE_L, COL_L = PAL["blue_light"], PAL["light"]
core = t[t.core_patient]
cc = core[core.region.isin(["Rectum", "Sigmoid", "LeftColon"]) & core.ileal_A]
ci = core[(core.region == "Ileum") & core.colonic_A]
pairs = cc.merge(ci, on="patient", suffixes=("_c", "_i"))
hcut, fcut = N["healthy"]["HOXA13_cut"], N["healthy"]["FABP6_cut"]

fig = new_figure(height_mm=118)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 2, 66, 44, 48)
ax.set_xlim(0, 44)
ax.set_ylim(0, 48)
ax.axis("off")
tubes = [("ileum", ILE_L, COL_L, 6), ("rectum", COL_L, ILE_L, 19), ("sigmoid", COL_L, COL_L, 32)]
for lab, exp_c, got_c, x in tubes:
    ax.add_patch(mpatches.FancyBboxPatch((x, 25), 8, 12, boxstyle="round,pad=0.4", facecolor=got_c,
                                         edgecolor=SWAP if exp_c != got_c else PAL["ink2"], lw=0.9 if exp_c != got_c else 0.5))
    ax.text(x + 4, 39.5, f"label:\n{lab}", ha="center", va="bottom", fontsize=6)
ax.text(10, 31, "colon", ha="center", va="center", fontsize=6)
ax.text(23, 31, "ileum", ha="center", va="center", fontsize=6)
ax.text(36, 31, "colon", ha="center", va="center", fontsize=6)
ax.annotate("", xy=(21.5, 23.5), xytext=(8.5, 23.5),
            arrowprops=dict(arrowstyle="<|-|>", color=SWAP, lw=0.7, mutation_scale=6, connectionstyle="arc3,rad=0.45"))
ax.text(15, 14.5, "labels exchanged\nwithin one patient", ha="center", va="top", fontsize=6)
ax.text(22, 4.5, "fill: expression identity", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-0.5, dy_mm=-3)

# ---------------- B: HOXA13 against FABP6 ----------------
ax = mm_axes(fig, 58, 72, 46, 40)
style_axes(ax)
oth = t[~t.index.isin(cc.index) & ~t.index.isin(ci.index)]  # every biopsy except the 18 flagged ones
ax.scatter(oth.loc[oth.region != "Ileum", "HOXA13"], oth.loc[oth.region != "Ileum", "FABP6"], s=1.2, c=COL, lw=0,
           alpha=0.6, rasterized=True, label="colon label")
ax.scatter(oth.loc[oth.region == "Ileum", "HOXA13"], oth.loc[oth.region == "Ileum", "FABP6"], s=1.2, c=ILE, lw=0,
           alpha=0.5, rasterized=True, label="ileum label")
for r in pairs.itertuples():
    ax.plot([r.HOXA13_c, r.HOXA13_i], [r.FABP6_c, r.FABP6_i], color=SWAP, lw=0.4, alpha=0.7, zorder=3)
ax.scatter(cc.HOXA13, cc.FABP6, s=9, c=SWAP, lw=0, zorder=4, label="flagged, colon label")
ax.scatter(ci.HOXA13, ci.FABP6, s=9, facecolors="white", edgecolors=SWAP, lw=0.7, zorder=4, label="flagged, ileum label")
ax.axvline(hcut, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.axhline(fcut, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
ax.set_xlabel(f"{gene('HOXA13')} (log2 CPM)")
ax.set_ylabel(f"{gene('FABP6')} (log2 CPM)")
ax.set_xlim(-0.3, 7.3)
ax.set_ylim(-0.5, 15)
ax.legend(loc="upper right", fontsize=5.5, markerscale=1.5, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------- C: gene programs ----------------
ax = mm_axes(fig, 118, 72, 46, 40)
style_axes(ax)
ctrl = t[t.diseasebi == "Control"]
ax.scatter(ctrl.loc[ctrl.region != "Ileum", "ileal_prog"], ctrl.loc[ctrl.region != "Ileum", "colonic_prog"], s=1.5,
           c=COL, lw=0, alpha=0.7, rasterized=True, label="healthy colon")
ax.scatter(ctrl.loc[ctrl.region == "Ileum", "ileal_prog"], ctrl.loc[ctrl.region == "Ileum", "colonic_prog"], s=1.5,
           c=ILE, lw=0, alpha=0.7, rasterized=True, label="healthy ileum")
for r in pairs.itertuples():
    ax.plot([r.ileal_prog_c, r.ileal_prog_i], [r.colonic_prog_c, r.colonic_prog_i], color=SWAP, lw=0.4, alpha=0.7, zorder=3)
ax.scatter(cc.ileal_prog, cc.colonic_prog, s=9, c=SWAP, lw=0, zorder=4)
ax.scatter(ci.ileal_prog, ci.colonic_prog, s=9, facecolors="white", edgecolors=SWAP, lw=0.7, zorder=4)
hc = t[t.biopsy == json.load(open(RES / "metaplasia.json"))["highest_colonic"]["biopsy"]].iloc[0]
ax.scatter([hc.ileal_prog], [hc.colonic_prog], s=14, marker="D", c=META, lw=0, zorder=5, label="top non-ileal\nmetaplasia")
ax.set_xlabel("ileal program (scaled)")
ax.set_ylabel("colonic program (scaled)")
ax.set_xlim(-0.35, 1.45)
ax.set_ylim(-0.35, 1.45)
ax.legend(loc="upper right", fontsize=5.5, markerscale=1.5, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------- D: reciprocal patients by rule, against chance ----------------
ax = mm_axes(fig, 15, 12, 40, 40)
style_axes(ax)
labels = ["two markers,\ndistal colon", "two markers,\nany colon", "composite,\nlog2 CPM", "composite,\nadjusted", "gene\nprograms"]
obs = [N["rules"]["A_distal"], N["rules"]["A_any_colon"], N["rules"]["B_log2cpm"], N["rules"]["B_adjusted"],
       N["rules"]["programs"]]
exp = [ide["chance_ruleA_distal"]["expected"], ide["chance_ruleA_any_colon"]["expected"],
       ide["chance_ruleB_log2cpm"]["expected"], ide["chance_ruleB_adjusted"]["expected"], ide["chance_programs"]["expected"]]
y = np.arange(len(labels))[::-1]
ax.barh(y, obs, height=0.6, color=PAL["magenta_light"], edgecolor=SWAP, lw=0.6, label="observed")
ax.scatter(exp, y, marker="|", s=40, c=PAL["ink"], lw=1.0, zorder=3, label="expected by chance")
for yy, o in zip(y, obs):
    ax.text(o + 0.4, yy, str(o), va="center", fontsize=6)
ax.set_yticks(y)
ax.set_yticklabels(labels, fontsize=5.5)
ax.set_xlabel("patients with reciprocal identities")
ax.set_xlim(0, 20)
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=5.5, borderaxespad=0.2, columnspacing=0.8)
panel_letter(fig, ax, "D", dx_mm=-14, dy_mm=5)

# ---------------- E: per-patient biopsies, label against identity ----------------
ax = mm_axes(fig, 72, 4, 98, 56)
ax.axis("off")
order = rp.assign(num=rp.patient.str.extract(r"(\d+)$")[0].astype(int)).sort_values(["n_rules", "num"], ascending=[False, True])
pats = order.patient.tolist()
ABBR = {"Ileum": "I", "Cecum": "C", "RightColon": "R", "Transverse": "T", "LeftColon": "L", "Sigmoid": "S",
        "Rectum": "Re"}


def fill(row):
    if row.identity == "ileal":
        return ILE
    if row.identity == "colonic":
        return PAL["light"] if row.colon_part == "HOXA13-low" else PAL["mid"]
    return "white"


matplotlib.rcParams["hatch.linewidth"] = 0.3   # light hatching for intermediate identity, so letters stay legible
W = 100 / max(len(pats), 1)
ax.set_xlim(0, 100)
ax.set_ylim(0, 56)
for j, p in enumerate(pats):
    sub = t[t.patient == p].copy()
    sub["bnum"] = sub.biopsy.str.extract(r"_Biopsy_(\d+)$")[0].astype(int)
    sub = sub.sort_values("bnum")
    x = W * (j + 0.5)
    for k, row in enumerate(sub.itertuples()):
        yy = 38 - k * 9
        wrong = (row.region == "Ileum") != (row.identity == "ileal") and row.identity != "intermediate"
        ax.add_patch(mpatches.FancyBboxPatch((x - 2.0, yy - 3.0), 4.0, 6.0, boxstyle="round,pad=0.25",
                                             facecolor=fill(row), edgecolor=SWAP if wrong else PAL["ink2"],
                                             lw=0.9 if wrong else 0.4,
                                             hatch="///" if row.identity == "intermediate" else None))
        ax.text(x, yy, ABBR[row.region], ha="center", va="center", fontsize=5.5)
    ax.text(x, 15.5, p.split("_")[-1], ha="center", va="top", fontsize=5.5, rotation=90)
    kind = kinds.set_index("patient").kind.get(p, "")
    if kind.startswith("rotation"):
        ax.text(x, 42.5, "rot.", ha="center", va="bottom", fontsize=5.5)
nall = int((order.n_rules == 5).sum())
ax.plot([W * 0.1, W * (nall - 0.1)], [46.5, 46.5], color=PAL["ink2"], lw=0.5)
ax.text(W * nall / 2, 47.2, "flagged by all five rules", ha="center", va="bottom", fontsize=5.5)
ax.text(-1.0, 38, "biopsy 1", ha="right", va="center", fontsize=5.5)
ax.text(-1.0, 29, "2", ha="right", va="center", fontsize=5.5)
ax.text(-1.0, 20, "3", ha="right", va="center", fontsize=5.5)
ax.text(-1.0, 12, "patient", ha="right", va="center", fontsize=5.5)
panel_letter(fig, ax, "E", dx_mm=-12, dy_mm=-2)

# fill legend drawn as a separate small axis under panel C area
lg = mm_axes(fig, 72, 56, 98, 5)
lg.axis("off")
lg.set_xlim(0, 98)
lg.set_ylim(0, 5)
items = [("ileal", ILE, None), ("colonic, low " + gene("HOXA13"), PAL["light"], None),
         ("colonic, high " + gene("HOXA13"), PAL["mid"], None), ("intermediate", "white", "///")]
xs = [12, 26, 50, 74]
for (lab, col, hatch), x0 in zip(items, xs):
    lg.add_patch(mpatches.FancyBboxPatch((x0, 1.0), 2.0, 3, boxstyle="round,pad=0.15", facecolor=col,
                                         edgecolor=PAL["ink2"], lw=0.4, hatch=hatch))
    lg.text(x0 + 3.2, 2.5, lab, va="center", fontsize=5.5)
lg.text(0, 2.5, "identity:", va="center", fontsize=5.5)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", site / "fig1.png")
print("fig1 written")
