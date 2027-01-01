"""Figure 1: human hearts carry mostly PMCA4 protein and full-length RNA; mouse and rat hearts carry mostly PMCA1."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
COL = {"human": PAL["violet"], "primate": PAL["lavender"], "large mammal": PAL["blue"],
       "rodent or rabbit": PAL["sage"], "marsupial": PAL["mid"], "mouse": PAL["sage"], "rat": PAL["sage"],
       "pig": PAL["blue"]}
rng = np.random.default_rng(1)
fig = new_figure(118)


def half_line(ax, horizontal=True):
    (ax.axhline if horizontal else ax.axvline)(0.5, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=0)


def share_axis(ax, label=True, horizontal=True):
    lim = (0, 1.02)
    ticks = [0, 0.25, 0.5, 0.75, 1]
    if horizontal:
        ax.set_ylim(*lim); ax.set_yticks(ticks); ax.set_yticklabels(["0", "", "0.5", "", "1"])
        if label:
            ax.set_ylabel("PMCA4 share")
    else:
        ax.set_xlim(*lim); ax.set_xticks(ticks); ax.set_xticklabels(["0", "", "0.5", "", "1"])
        if label:
            ax.set_xlabel("PMCA4 share")


# ---------------- A: same-laboratory proteomes
ax = mm_axes(fig, 13, 70, 36, 40); style_axes(ax)
L = pd.read_csv(RES / "linscheid_samples.tsv", sep="\t")
order = ["human", "pig", "mouse", "rat"]
mk = {"LA": "^", "RA": "v", "LV": "o", "RV": "s"}
for i, sp in enumerate(order):
    g = L[L.species == sp]
    for ch, gg in g.groupby("chamber"):
        x = i + rng.uniform(-0.18, 0.18, len(gg))
        ax.scatter(x, gg["share"], s=9, marker=mk[ch], color=COL[sp], edgecolor=INK, linewidth=0.3, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [g["share"].median()] * 2, color=INK, lw=0.8, zorder=4)
half_line(ax)
ax.set_xticks(range(4)); ax.set_xticklabels(["Human", "Pig", "Mouse", "Rat"])
ax.set_xlim(-0.6, 3.6); share_axis(ax)
for j, (ch, m) in enumerate(mk.items()):
    ax.scatter(2.55 + 0.42 * j, 0.97, s=7, marker=m, color="white", edgecolor=INK, linewidth=0.4, clip_on=False)
    ax.text(2.55 + 0.42 * j, 0.89, ch, ha="center", va="top", fontsize=5)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---------------- B: further proteomes
ax = mm_axes(fig, 62, 70, 50, 40); style_axes(ax)
Ps = pd.read_csv(RES / "proteome_samples.tsv", sep="\t")
sets = [("PXD083434", None, "human", "Septum"), ("E-PROT-62", None, "human", "Chambers, 7 patients"),
        ("PXD043768", None, "human", "LV"), ("PXD042155", None, "human", "Donor, ICM LV, RV"),
        ("PXD074772", None, "mouse", "LV, RV"), ("PXD057325", None, "mouse", "LV"),
        ("PXD054712", "vehicle", "mouse", "Infarct edge")]
for i, (ds, grp, sp, lab) in enumerate(sets):
    g = Ps[Ps.dataset == ds]
    if grp:
        g = g[g.group == grp]
    g = g[g["share"].notna()]
    v = g["share"]
    x = i + rng.uniform(-0.22, 0.22, len(v))
    icm = (g["group"] == "ICM").values  # PXD042155: ischemic cardiomyopathy hearts drawn open, donors filled
    ax.scatter(x[~icm], v[~icm], s=3, color=COL[sp], alpha=0.7, linewidth=0, zorder=2)
    ax.scatter(x[icm], v[icm], s=4, facecolors="none", edgecolors=COL[sp], linewidth=0.5, zorder=2)
    ax.plot([i - 0.32, i + 0.32], [v.median()] * 2, color=INK, lw=0.9, zorder=4)
half_line(ax)
ax.axvline(3.5, color=PAL["light"], lw=0.5)
ax.set_xticks(range(len(sets))); ax.set_xticklabels([s[3] for s in sets], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(sets) - 0.4); share_axis(ax, label=False)
ax.text(1.5, 1.07, "Human", ha="center", va="bottom", fontsize=6, transform=ax.transData)
ax.text(5, 1.07, "Mouse", ha="center", va="bottom", fontsize=6, transform=ax.transData)
panel_letter(fig, ax, "B", dx_mm=-6)

# ---------------- C: adult heart RNA across mammals (Bgee)
ax = mm_axes(fig, 140, 63, 28, 49); style_axes(ax)
B = pd.read_csv(RES / "bgee_species.tsv", sep="\t").sort_values("share")
y = np.arange(len(B))
for yi, (_, r) in zip(y, B.iterrows()):
    ax.plot([r.min_exp, r.max_exp], [yi, yi], color=PAL["mid"], lw=0.6, zorder=1)
    ax.scatter(r["share"], yi, s=10, color=COL[r.group], edgecolor=INK, linewidth=0.3, zorder=3)
ax.set_yticks(y); ax.set_yticklabels(B["name"], fontsize=5.5)
ax.set_ylim(-0.7, len(B) - 0.3)
half_line(ax, horizontal=False); share_axis(ax, horizontal=False)
panel_letter(fig, ax, "C", dx_mm=-26)

# ---------------- D: within-series human vs mouse (Bgee)
ax = mm_axes(fig, 13, 12, 26, 38); style_axes(ax)
W = pd.read_csv(RES / "bgee_within_series.tsv", sep="\t")
for _, r in W.iterrows():
    ax.plot([0, 1], [r.human, r.mouse], color=PAL["mid"], lw=0.6, zorder=1)
    ax.scatter([0], [r.human], s=10, color=COL["human"], edgecolor=INK, linewidth=0.3, zorder=3)
    ax.scatter([1], [r.mouse], s=10, color=COL["mouse"], edgecolor=INK, linewidth=0.3, zorder=3)
half_line(ax)
ax.set_xticks([0, 1]); ax.set_xticklabels(["Human", "Mouse"]); ax.set_xlim(-0.4, 1.4)
share_axis(ax)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------- E: isolated ventricular cells vs tissue (GSE204885)
ax = mm_axes(fig, 52, 12, 34, 38); style_axes(ax)
G = pd.read_csv(RES / "gse204885_libraries.tsv", sep="\t")
grp = [("Ventricle Isolated Cells", "ventricle", "Isolated\nventricular\ncells"),
       ("Heart tissue", "ventricle", "Ventricle\ntissue"), ("Heart tissue", "atrium", "Atrial\ntissue")]
for i, (g0, c0, lab) in enumerate(grp):
    v = G[(G.group == g0) & (G.chamber_class == c0)]["share"]
    ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=9, color=COL["human"], edgecolor=INK, linewidth=0.3, zorder=3)
    ax.plot([i - 0.25, i + 0.25], [v.median()] * 2, color=INK, lw=0.8, zorder=4)
half_line(ax)
ax.set_xticks(range(3)); ax.set_xticklabels([g[2] for g in grp], fontsize=5.5)
ax.set_xlim(-0.6, 2.6); share_axis(ax, label=False)
panel_letter(fig, ax, "E", dx_mm=-6)

# ---------------- F: non-myocyte markers depleted in isolated cells
ax = mm_axes(fig, 100, 12, 30, 38); style_axes(ax)
iso = G[(G.group == "Ventricle Isolated Cells")]
tis = G[(G.group == "Heart tissue") & (G.chamber_class == "ventricle")]
marks = [("DCN_tpm", "DCN"), ("PECAM1_tpm", "PECAM1"), ("MYH11_tpm", "MYH11")]
w = 0.34
for i, (c, lab) in enumerate(marks):
    for dx, d, col in ((-w / 2, tis, PAL["mid2"]), (w / 2, iso, COL["human"])):
        ax.bar(i + dx, d[c].median(), width=w, color=col, edgecolor=INK, linewidth=0.3, zorder=2)
        ax.scatter(i + dx + rng.uniform(-0.06, 0.06, len(d)), d[c], s=2.5, color=INK, linewidth=0, zorder=3)
ax.set_yscale("log"); ax.set_ylim(0.5, 2000)
ax.set_xticks(range(3)); ax.set_xticklabels([gene(m[1]) for m in marks])
ax.set_ylabel("TPM"); ax.set_xlim(-0.6, 2.6)
ax.bar([0], [0], color=PAL["mid2"], edgecolor=INK, linewidth=0.3, label="Ventricle tissue")
ax.bar([0], [0], color=COL["human"], edgecolor=INK, linewidth=0.3, label="Isolated cells")
ax.legend(loc="upper right", fontsize=5, bbox_to_anchor=(1.05, 1.08))
panel_letter(fig, ax, "F", dx_mm=-11)

# ---------------- G: species-group legend for colors (C)
ax = mm_axes(fig, 140, 12, 28, 30); ax.axis("off")
for j, (lab, key) in enumerate([("Human", "human"), ("Other primates", "primate"), ("Large mammals", "large mammal"),
                                ("Rodents and rabbit", "rodent or rabbit"), ("Opossum", "marsupial")]):
    ax.scatter(0.05, 0.9 - j * 0.17, s=12, color=COL[key], edgecolor=INK, linewidth=0.3, transform=ax.transAxes)
    ax.text(0.14, 0.9 - j * 0.17, lab, va="center", fontsize=6, transform=ax.transAxes)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "pmca4-human-heart"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig1.png")
print("wrote", out)
