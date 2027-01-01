#!/usr/bin/env python3
"""Figure 1 for safe-antigen-calibration: documented toxicity sites against a tolerated antigen in two collections.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and site/assets/figures/<slug>/fig1.png."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import POS, LABEL  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "safe-antigen-calibration" / "fig1.png"
C_MISS, C_HIT, C_NEG = PAL["magenta"], PAL["blue"], PAL["ink2"]
FLOOR = 1e-5

num = json.load(open(HERE / "numbers.json"))
cs = pd.read_csv(RES / "cxg_sites.tsv", sep="\t").set_index("gene")
cn = pd.read_csv(RES / "cxg_negatives.tsv", sep="\t").set_index("gene")
hs = pd.read_csv(RES / "hpa_sites.tsv", sep="\t").set_index("gene")
hn = pd.read_csv(RES / "hpa_negatives.tsv", sep="\t").set_index("gene")
ct = pd.read_csv(RES / "cxg_tradeoff.tsv", sep="\t")
ht = pd.read_csv(RES / "hpa_tradeoff.tsv", sep="\t")
cxg, hpa = num["cellxgene"], num["hpa"]

SHORT_SITE = {"CEACAM5": "colon epithelium", "CA9": "bile duct", "ERBB2": "lung epithelium",
              "MAGEA12": "brain neurons", "TNFRSF17": "brain neurons", "PSCA": "bladder epithelium",
              "MLANA": "melanocytes", "PMEL": "melanocytes", "CLDN18": "stomach epithelium",
              "GPRC5D": "tongue keratinocytes"}
order = cs.sort_values("lb", ascending=False).index.tolist()

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 62, 46, 44)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
rows = [(7.4, f"{gene('CTAG2')} in spleen dendritic cells", "tolerated in patients", 2, PAL["mid"]),
        (2.4, f"{gene('GPRC5D')} in tongue keratinocytes", "toxicity in patients", 0, C_MISS)]
for y, lab, sub, k, col in rows:
    axA.text(0.2, y + 0.9, lab, ha="left", va="bottom")
    axA.text(0.2, y - 0.9, sub, ha="left", va="top")
    for i in range(10):
        x = 0.7 + i * 0.95
        filled = i < k
        axA.add_patch(Circle((x, y), 0.38, facecolor=(col if filled else PAL["faint"]),
                             edgecolor=(col if filled else PAL["mid"]), lw=0.5))
panel_letter(fig, axA, "A", dx_mm=0)


# ------------------------------------------------------------------ B, C: site levels against the safe antigen
def levels(ax, sites, negs, thr, which):
    style_axes(ax)
    y = 0
    ticks, labels = [], []
    for g in order:
        r = sites.loc[g]
        if which == "hpa" and not bool(r.evaluable):
            v = r.any_size_lb
            ax.plot(100 * max(v, FLOOR), y, marker="o", ms=3.2, mfc="white", mec=PAL["ink2"], mew=0.6, ls="none",
                    zorder=3)
        else:
            v = r.lb
            col = C_MISS if v <= thr else C_HIT
            ax.plot(100 * max(v, FLOOR), y, marker="<" if v <= FLOOR else "o", ms=3.6, color=col, ls="none",
                    zorder=3)
        ticks.append(y)
        labels.append(f"{LABEL[g]}, {SHORT_SITE[g]}")
        y -= 1
    y -= 0.5
    w = negs.loc["WT1"]
    ax.plot(100 * w.lb, y, marker="s", ms=3.2, mfc="white", mec=C_NEG, mew=0.6, ls="none", zorder=3)
    ticks.append(y)
    labels.append("WT1, podocytes" if which == "cxg" else f"WT1, {w.cell_type}")
    ax.axvline(100 * thr, color=INK, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(100 * FLOOR * 0.6, 160)
    ax.set_xticks([1e-3, 1e-1, 10])
    ax.set_xticklabels(["0.001", "0.1", "10"])
    ax.minorticks_off()
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels)
    ax.set_ylim(y - 0.7, 0.7)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Cells with RNA, lower bound (%)")


axB = mm_axes(fig, 82, 68, 36, 38)
levels(axB, cs, cn, cxg["threshold_lb"], "cxg")
axB.text(100 * cxg["threshold_lb"] / 1.2, 0.55, f"{gene('CTAG2')} maximum", ha="right", va="bottom", fontsize=6)
# GPRC5D in the later Census release: tongue epithelium and the best skin site context (open diamonds)
c25 = json.load(open(RES / "census2025_gprc5d.json"))
yg = -order.index("GPRC5D")
for b, lab in ((c25["tongue_epithelial_best"], "tongue"), (c25["site_best"], "skin")):
    axB.plot(100 * b["lb"], yg, marker="D", ms=3.0, mfc="white", mec=C_MISS if b["lb"] <= cxg["threshold_lb"] else C_HIT,
             mew=0.7, ls="none", zorder=4)
    axB.text(100 * b["lb"], yg - 0.32, lab, ha="center", va="top", fontsize=5.5)
panel_letter(fig, axB, "B", dx_mm=-31)
axC = mm_axes(fig, 132, 68, 36, 38)
levels(axC, hs, hn, hpa["threshold_lb"], "hpa")
axC.set_yticklabels([])
axC.text(100 * hpa["threshold_lb"] / 1.2, 0.55, f"{gene('CTAG2')} maximum", ha="right", va="bottom", fontsize=6)
panel_letter(fig, axC, "C", dx_mm=-4)

# ------------------------------------------------------------------ D: what flagging every site would cost
axD = mm_axes(fig, 16, 12, 64, 36)
style_axes(axD)
for t, col, lab, key in [(ct, PAL["blue"], "CELLxGENE", "n_neg_ctx_flagged"), (ht, PAL["violet"], "HPA", "n_neg_clusters_flagged")]:
    t = t.sort_values("site_lb", ascending=False).reset_index(drop=True)
    xs = t[key].to_numpy() + 1
    ys = np.arange(1, len(t) + 1)
    axD.step(np.r_[1, xs], np.r_[0, ys], where="post", color=col, lw=0.9, label=lab)
    axD.plot(xs, ys, marker="o", ms=2.4, color=col, ls="none")
axD.set_xscale("log")
axD.set_xlabel("Tolerated-antigen cell types flagged + 1")
axD.set_ylabel("Toxicity sites flagged")
axD.set_ylim(0, 10.6)
axD.set_yticks([0, 2, 4, 6, 8, 10])
axD.legend(loc="lower right")
panel_letter(fig, axD, "D", dx_mm=-12)

# ------------------------------------------------------------------ E: which sites miss under each definition
rules_all = num["rule_matrix"]["rules"]
keep = ["CELLxGENE", "adult per cell", "HPA", "HPA nCPM"]
cols = [rules_all.index(r) for r in keep]
mat = num["rule_matrix"]["matrix"]  # gene -> list of "miss" / "hit" / "na"
axE = mm_axes(fig, 120, 12, 30, 36)
axE.set_xlim(-0.5, len(keep) - 0.5)
axE.set_ylim(len(order) - 0.5, -0.5)
for i, g in enumerate(order):
    for j, c in enumerate(cols):
        v = mat[g][c]
        fc = {"miss": C_MISS, "hit": PAL["blue_light"], "na": "white"}[v]
        ec = {"miss": C_MISS, "hit": PAL["blue_light"], "na": PAL["mid"]}[v]
        axE.plot(j, i, marker="o", ms=5, mfc=fc, mec=ec, mew=0.5, ls="none")
axE.set_yticks(range(len(order)))
axE.set_yticklabels([LABEL[g] for g in order])
axE.set_xticks(range(len(keep)))
axE.set_xticklabels(keep, rotation=35, ha="right")
axE.tick_params(length=0)
for sp in axE.spines.values():
    sp.set_visible(False)
panel_letter(fig, axE, "E", dx_mm=-16)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
