#!/usr/bin/env python3
"""Figure 2: K562 inhibitor screens, the joint HAP1 x K562 ranking, the cost of losing each gene, and galactose.

Reads results/ and numbers.json only. Writes figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

SLUG = "timm21-atp-synthase"
HERE = Path(__file__).resolve().parent
R = HERE / "results"
NUM = json.load(open(HERE / "numbers.json"))["analysis (02_analysis.py)"]
SITE = HERE.parents[1] / "site/assets/figures" / SLUG
SITE.mkdir(parents=True, exist_ok=True)
(HERE / "figures").mkdir(exist_ok=True)

MAG, BLUE, VIOLET = PAL["magenta"], PAL["blue"], PAL["violet"]
GREY, LGREY = PAL["mid"], PAL["light"]
TO_HIT = 4.8
GROUP_COL = {"Complex I": BLUE, "Other mitochondrial": VIOLET, "Not mitochondrial": GREY}

fig = new_figure(height_mm=62)

# ------------------------------------------------------------------ A: To 2019 dZ, seven inhibitors
d = pd.read_csv(R / "k562_drugs_focus.tsv", sep="\t")
short = {"Antimycin": "Antimycin", "Antimycin + oligomycin": "Antimycin +\noligomycin",
         "Chloramphenicol": "Chloram-\nphenicol", "Ethidium bromide": "Ethidium\nbromide", "Metformin": "Metformin",
         "Oligomycin": "Oligomycin", "Piericidin A": "Piericidin A"}
order = ["Oligomycin", "Antimycin + oligomycin", "Antimycin", "Piericidin A", "Metformin", "Chloramphenicol",
         "Ethidium bromide"]
d = d.set_index("drug").loc[order]
ax = mm_axes(fig, 12, 18, 40, 38); style_axes(ax)
x = np.arange(len(d))
ax.vlines(x, d["ci_q1"], d["ci_q3"], color=PAL["blue_light"], lw=5, zorder=1, label="Complex I subunits (IQR)")
ax.hlines(d["ci_median"], x - 0.22, x + 0.22, color=BLUE, lw=1.0, zorder=2)
ax.scatter(x + 0.0, d["cox14"], marker="^", s=14, color=PAL["blue_dark"], edgecolors="white", linewidths=0.4, zorder=4,
           label=gene("COX14"))
ax.scatter(x + 0.0, d["timm21"], s=18, color=MAG, edgecolors="white", linewidths=0.5, zorder=5, label=gene("TIMM21"))
ax.axhline(TO_HIT, color=INK, lw=0.6, ls=(0, (3, 2)))
ax.axhline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_xticks(x); ax.set_xticklabels([short[k] for k in d.index], rotation=90, fontsize=5.5)
ax.tick_params(axis="x", length=0)
ax.set_ylim(-1.0, 9.5); ax.set_xlim(-0.6, len(d) - 0.4)
ax.set_ylabel("Buffering score in K562 (dZ)")
ax.legend(loc="upper right", fontsize=5.5, handletextpad=0.3, borderaxespad=0.0, bbox_to_anchor=(1.02, 1.04))
panel_letter(fig, ax, "A", dx_mm=-10)

# ------------------------------------------------------------------ B: joint HAP1 x K562 percentiles
j = pd.read_csv(R / "joint_hap1_k562.tsv.gz", sep="\t", index_col="entrez")
z = j[(j["hap1_pct"] >= 95) & (j["k562_pct"] >= 95)]
ax = mm_axes(fig, 64, 18, 36, 38); style_axes(ax)
for g in ["Not mitochondrial", "Other mitochondrial", "Complex I"]:
    s = z[(z["group"] == g) & (z["symbol"] != "TIMM21")]
    ax.scatter(s["hap1_pct"], s["k562_pct"], s=6, color=GROUP_COL[g], linewidths=0, label=g, zorder=2)
tm = j[j["symbol"] == "TIMM21"].iloc[0]
ax.scatter([tm["hap1_pct"]], [tm["k562_pct"]], s=22, color=MAG, edgecolors="white", linewidths=0.6, zorder=5)
ax.annotate(gene("TIMM21"), (tm["hap1_pct"], tm["k562_pct"]), xytext=(96.9, 99.45), fontsize=6, va="center",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
lp = j[j["symbol"] == "LIPT1"].iloc[0]
ax.annotate(gene("LIPT1"), (lp["hap1_pct"], lp["k562_pct"]), xytext=(97.4, 100.0), fontsize=6, va="center",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
ax.axvline(99, color=INK, lw=0.5, ls=(0, (3, 2))); ax.axhline(99, color=INK, lw=0.5, ls=(0, (3, 2)))
ax.set_xlim(95, 100.1); ax.set_ylim(95, 100.1)
ax.set_xticks([95, 96, 97, 98, 99, 100]); ax.set_yticks([95, 96, 97, 98, 99, 100])
ax.set_xlabel("HAP1 percentile (matched)")
ax.set_ylabel("K562 percentile (matched)")
handles, labels = ax.get_legend_handles_labels()
order_l = ["Complex I", "Other mitochondrial", "Not mitochondrial"]
hl = [handles[labels.index(k)] for k in order_l]
fig.legend(hl, order_l, loc="lower left", bbox_to_anchor=(62 / 171.9, 0.03), ncol=3, fontsize=5.5, markerscale=1.5,
           handletextpad=0.2, columnspacing=1.0, borderaxespad=0.2)
panel_letter(fig, ax, "B", dx_mm=-10)

# ------------------------------------------------------------------ C: cost of losing each of the joint top genes
b = pd.read_csv(R / "joint_both_ge99.tsv", sep="\t", index_col="entrez")
b["group"] = j.loc[b.index, "group"]
ax = mm_axes(fig, 112, 18, 22, 38); style_axes(ax)
rng = np.random.default_rng(0)
for g in ["Complex I", "Other mitochondrial", "Not mitochondrial"]:
    s = b[(b["group"] == g) & (b["symbol"] != "TIMM21")]
    ax.scatter(rng.uniform(-0.18, 0.18, len(s)), s["dep_median"], s=8, color=GROUP_COL[g], linewidths=0, zorder=2)
    ax.scatter(1 + rng.uniform(-0.18, 0.18, len(s)), s["smf_minimal"], s=8, color=GROUP_COL[g], linewidths=0,
               zorder=2)
t = b[b["symbol"] == "TIMM21"].iloc[0]
ax.scatter([0, 1], [t["dep_median"], t["smf_minimal"]], s=22, color=MAG, edgecolors="white", linewidths=0.6, zorder=5)
ax.axhline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_xticks([0, 1]); ax.set_xticklabels(["DepMap\nmedian", "HAP1"], fontsize=5.5)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.5, 1.5); ax.set_ylim(-3.0, 0.4); ax.set_yticks([-3, -2, -1, 0])
ax.set_ylabel("Fitness effect of knockout")
panel_letter(fig, ax, "C", dx_mm=-10)

# ------------------------------------------------------------------ D: galactose death screen
a = pd.read_csv(R / "arroyo_galactose.tsv.gz", sep="\t", index_col="entrez")
a["nlp"] = -np.log10(a["p"].clip(lower=1e-7))
ax = mm_axes(fig, 145, 18, 23, 38); style_axes(ax)
o = a[~a["oxphos_sub"]]; s = a[a["oxphos_sub"]]
ax.scatter(o["rank"], o["nlp"], s=1.0, color=LGREY, linewidths=0, rasterized=True)
ax.scatter(s["rank"], s["nlp"], s=4, color=BLUE, linewidths=0, zorder=3, label="OXPHOS subunits")
for sy, mk, c, sz in (("COX14", "^", PAL["blue_dark"], 16), ("TIMM21", "o", MAG, 22)):
    r = a[a["symbol"] == sy].iloc[0]
    ax.scatter([r["rank"]], [r["nlp"]], marker=mk, s=sz, color=c, edgecolors="white", linewidths=0.5, zorder=5)
    ax.annotate(gene(sy), (r["rank"], r["nlp"]), xytext=((r["rank"] * 6, r["nlp"] + 1.3) if sy == "COX14" else (12, 0.9)),
                fontsize=6, arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=2))
ax.set_xscale("log"); ax.set_xlim(0.8, 3e4)
ax.set_xticks([1, 100, 10000]); ax.set_xticklabels(["1", "100", "10,000"], fontsize=5.5)
ax.set_ylim(-0.2, 7.5)
ax.set_xlabel("Rank in galactose")
ax.set_ylabel("−log10 P (cell death)")
ax.legend(loc="upper right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.0, markerscale=1.5)
panel_letter(fig, ax, "D", dx_mm=-10)

audit_text(fig)
save(fig, str(HERE / "figures/fig2"))
shutil.copyfile(HERE / "figures/fig2.png", SITE / "fig2.png")
print("wrote figures/fig2 and", SITE / "fig2.png")
