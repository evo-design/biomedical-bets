"""Figure 1: human and macaque hearts carry F10 RNA that mouse and rat hearts barely have, across six bulk datasets."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, REPO, RES, SLUG  # noqa: E402

FLOOR = 0.01
rng = np.random.default_rng(1)
SPC = {"human": PAL["magenta"], "macaque": PAL["mauve"], "opossum": PAL["wheat"], "rabbit": PAL["mid"],
       "mouse": PAL["blue"], "rat": PAL["dusty_dark"], "rhesus": PAL["mauve"], "cow": PAL["mid"]}
LAB = {"human": "Human", "macaque": "Macaque", "opossum": "Opossum", "rabbit": "Rabbit", "mouse": "Mouse", "rat": "Rat",
       "rhesus": "Macaque", "cow": "Cow"}


def logy(ax, lo=FLOOR, hi=300):
    ax.set_yscale("log")
    ax.set_ylim(lo * 0.7, hi)
    ax.set_yticks([0.01, 0.1, 1, 10, 100])
    ax.set_yticklabels(["≤0.01", "0.1", "1", "10", "100"])
    ax.minorticks_off()


def strip(ax, x, vals, color, w=0.28, s=6):
    v = np.maximum(np.asarray(vals, float), FLOOR)
    ax.scatter(x + rng.uniform(-w / 2, w / 2, len(v)), v, s=s, color=color, edgecolor="none", alpha=0.75, zorder=3)
    ax.plot([x - w * 0.8, x + w * 0.8], [np.median(v)] * 2, color=PAL["ink"], lw=0.9, zorder=4)


fig = new_figure(height_mm=104)

# A. Cardoso-Moreira adult heart, six species
cm = pd.read_csv(RES / "cm_adult_heart.tsv", sep="\t")
cm = cm[cm.gene == "F10"]
order = ["human", "macaque", "opossum", "rabbit", "rat", "mouse"]
ax = mm_axes(fig, 12, 58, 40, 40)
style_axes(ax)
for i, sp in enumerate(order):
    strip(ax, i, cm[cm.species == sp].rpkm, SPC[sp])
ax.set_xticks(range(len(order)))
ax.set_xticklabels([LAB[s] for s in order], rotation=40, ha="right")
ax.set_xlim(-0.6, len(order) - 0.4)
logy(ax)
ax.set_ylabel(f"Adult heart {gene('F10')} (RPKM)")
panel_letter(fig, ax, "A", dx_mm=-11)

# B. Developmental trajectories
st = pd.read_csv(RES / "cm_heart_stages.tsv", sep="\t")
ax = mm_axes(fig, 66, 58, 44, 40)
style_axes(ax)
BIRTH = {"human": "newborn", "macaque": "P0", "mouse": "P0", "rat": "P0"}
for sp in ["human", "macaque", "rat", "mouse"]:
    d = st[st.species == sp].sort_values("stage_index")
    k = list(d.stage).index(BIRTH[sp])
    # x: prenatal stages spread over [0, 1), postnatal over [1, 2]
    pre, post = d.iloc[:k], d.iloc[k:]
    x = np.r_[np.linspace(0, 0.92, len(pre)), np.linspace(1, 2, len(post))]
    ax.plot(x, np.maximum(d.median_rpkm, FLOOR), color=SPC[sp], lw=1.0, marker="o", ms=2, label=LAB[sp])
ax.axvline(1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["Earliest\nembryo", "Birth", "Adult"])
ax.set_xlim(-0.08, 2.08)
logy(ax)
ax.set_ylabel(f"Heart {gene('F10')} (RPKM)")
ax.legend(loc="upper center", ncol=4, fontsize=5.5, columnspacing=0.6, handlelength=0.9, bbox_to_anchor=(0.5, 1.02))
panel_letter(fig, ax, "B", dx_mm=-11)

# C. GTEx, Tabula Muris Senis, rat BodyMap
g = pd.read_csv(RES / "gtex_heart_samples.tsv", sep="\t")
t = pd.read_csv(RES / "tms_samples.tsv", sep="\t")
rb = pd.read_csv(RES / "ratbodymap_heart.tsv", sep="\t")
groups = [("Human\natrium", g[g.tissue == "Heart - Atrial Appendage"].F10, PAL["magenta"]),
          ("Human\nventricle", g[g.tissue == "Heart - Left Ventricle"].F10, PAL["magenta_light"]),
          ("Mouse\nheart", t[t.organ == "Heart"].F10, PAL["blue"]),
          ("Rat\nheart", rb[rb.age_weeks >= 6].F10, PAL["dusty_dark"])]
ax = mm_axes(fig, 124, 58, 44, 40)
style_axes(ax)
for i, (lab, v, col) in enumerate(groups):
    strip(ax, i, v, col, w=0.5, s=2.5)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([x[0] for x in groups])
ax.set_xlim(-0.6, len(groups) - 0.4)
logy(ax, hi=600)
ax.set_ylabel(f"{gene('F10')} (TPM)")
panel_letter(fig, ax, "C", dx_mm=-11)

# D. Brawand (Expression Atlas summaries)
b = pd.read_csv(RES / "brawand_heart.tsv", sep="\t").set_index("species")
ax = mm_axes(fig, 12, 12, 30, 30)
style_axes(ax)
bo = ["human", "macaque", "opossum", "mouse"]
for i, sp in enumerate(bo):
    ax.plot([i, i], [b.at[sp, "fpkm_min"], b.at[sp, "fpkm_max"]], color=SPC[sp], lw=1.2)
    ax.scatter([i], [b.at[sp, "fpkm_median"]], s=14, color=SPC[sp], edgecolor=PAL["ink"], lw=0.4, zorder=3)
ax.set_xticks(range(len(bo)))
ax.set_xticklabels([LAB[s] for s in bo], rotation=40, ha="right")
ax.set_xlim(-0.6, len(bo) - 0.4)
logy(ax)
ax.set_ylabel(f"Heart {gene('F10')} (FPKM)")
panel_letter(fig, ax, "D", dx_mm=-11)

# E. Merkin (Cufflinks FPKM per individual)
mk = pd.read_csv(RES / "merkin_heart.tsv", sep="\t")
mk = mk[mk.gene == "F10"]
ax = mm_axes(fig, 56, 12, 30, 30)
style_axes(ax)
mo = ["rhesus", "cow", "rat", "mouse"]
for i, sp in enumerate(mo):
    strip(ax, i, mk[mk.species == sp].fpkm, SPC[sp], w=0.3, s=10)
ax.set_xticks(range(len(mo)))
ax.set_xticklabels([LAB[s] for s in mo], rotation=40, ha="right")
ax.set_xlim(-0.6, len(mo) - 0.4)
logy(ax)
ax.set_ylabel(f"Heart {gene('F10')} (FPKM)")
panel_letter(fig, ax, "E", dx_mm=-11)

# F. Organ breadth: GTEx vs Tabula Muris Senis medians
op = pd.read_csv(RES / "organ_pairs.tsv", sep="\t")
ax = mm_axes(fig, 106, 12, 62, 32)
style_axes(ax)
op = op.sort_values("fold_F10", ascending=False).reset_index(drop=True)
y = np.arange(len(op))[::-1]
col = [PAL["magenta"] if "Heart" in l else PAL["violet_mid"] for l in op.label]
ax.barh(y, np.log2(op.fold_F10), color=col, height=0.7, zorder=2)
ax.axvline(0, color=PAL["ink"], lw=0.5)
ax.set_yticks(y)
ax.set_yticklabels(op.label, fontsize=5.5)
ax.set_xticks(np.log2([0.25, 1, 4, 16, 64]))
ax.set_xticklabels(["0.25", "1", "4", "16", "64"])
ax.set_xlabel(f"Human / mouse {gene('F10')} (median TPM)")
ax.set_ylim(-0.6, len(op) - 0.4)
panel_letter(fig, ax, "F", dx_mm=-24)

audit_text(fig)
out = AN / "figures" / "fig1"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", dst / "fig1.png")
print("fig1 written")
