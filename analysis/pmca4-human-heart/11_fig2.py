"""Figure 2: the species difference holds in every kind of measurement, absolute shares depend on the method, and the
same data recover the known human-rodent switch in cardiac myosin."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
HUM, MOU, OTH = PAL["violet"], PAL["sage"], PAL["blue"]
rng = np.random.default_rng(2)
fig = new_figure(62)

Ps = pd.read_csv(RES / "proteome_datasets.tsv", sep="\t")
Be = pd.read_csv(RES / "bgee_experiments.tsv", sep="\t")
Cg = pd.read_csv(RES / "census_groups.tsv", sep="\t")
Ls = pd.read_csv(RES / "linscheid_samples.tsv", sep="\t")
M = pd.read_csv(RES / "proteome_myh_control.tsv", sep="\t")
M = M[(M.dataset != "PXD054712") | (M.group == "vehicle")]  # PXD054712: vehicle group only, as for the PMCA4 share


def pick(ds, grp="ALL"):
    return float(Ps[(Ps.dataset == ds) & (Ps.group == grp)].median_share.iloc[0])


lin = lambda sp, col="share": [float(Ls[(Ls.species == sp) & (Ls.chamber == "LV")][col].median())]
# Plate-based whole-cell methods: modified STRT-seq (human adult cardiomyocytes picked one by one into tubes under a microscope;
# 3'-end counting with UMIs) and Smart-seq2 (mouse; full-length). All other whole-cell assays here capture cells in
# droplets or microwells and count 3' ends.
PLATE = ["modified STRT-seq", "Smart-seq2"]
cen = lambda org, susp, col="share", plate=None: list(
    Cg[(Cg.organism == org) & (Cg.suspension_type == susp) &
       (Cg.assay.isin(PLATE) if plate is True else ~Cg.assay.isin(PLATE) if plate is False else True)][col])

rows = [
    ("Protein, one laboratory (LV)", lin("human"), lin("mouse")),
    ("Protein, other studies", [pick("PXD083434"), pick("E-PROT-62", "heart left ventricle"), pick("PXD043768"),
                                pick("PXD042155")],
     [pick("PXD074772"), pick("PXD057325"), pick("PXD054712", "vehicle")]),
    ("Bulk RNA (Bgee experiments)", list(Be[Be.species == "Homo_sapiens"].share), list(Be[Be.species == "Mus_musculus"].share)),
    ("Isolated ventricular cells", [N["gse204885"]["isolated"]["share_median"]], []),
    ("Whole cells, plate-based", cen("homo_sapiens", "cell", plate=True), cen("mus_musculus", "cell", plate=True)),
    ("Whole cells, droplet or microwell", cen("homo_sapiens", "cell", plate=False), cen("mus_musculus", "cell", plate=False)),
    ("Nuclei, short reads", cen("homo_sapiens", "nucleus"), []),
    ("Nuclei, long reads", [N["longread"]["cardiomyocyte_like"]["share"]], []),
]

# ---------------- A: PMCA4 share by kind of measurement
ax = mm_axes(fig, 40, 9, 42, 47); style_axes(ax)
for i, (lab, h, m) in enumerate(rows):
    yi = len(rows) - 1 - i
    ax.axhline(yi, color=PAL["faint"], lw=3, zorder=0)
    ax.scatter(m, yi + rng.uniform(-0.12, 0.12, len(m)), s=11, color=MOU, edgecolor=INK, linewidth=0.3, zorder=3)
    ax.scatter(h, yi + rng.uniform(-0.12, 0.12, len(h)), s=11, color=HUM, edgecolor=INK, linewidth=0.3, zorder=3)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.5)
ax.set_ylim(-0.6, len(rows) + 0.2)
ax.axvline(0.5, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.set_xlim(0, 1.02); ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_xticklabels(["0", "", "0.5", "", "1"])
ax.set_xlabel("PMCA4 share")
for x0, col, lab in ((0.56, HUM, "Human"), (0.8, MOU, "Mouse")):
    ax.scatter([x0], [len(rows) - 0.15], s=11, color=col, edgecolor=INK, linewidth=0.3, clip_on=False)
    ax.text(x0 + 0.04, len(rows) - 0.15, lab, va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-38)

# ---------------- B: control, MYH7 share of MYH6 + MYH7
ax = mm_axes(fig, 113, 9, 22, 47); style_axes(ax)
mh = lambda ds: [float(M[M.dataset == ds]["share"].median())]
crow = [
    ("Protein, one laboratory (LV)", lin("human", "myh7_share"), lin("mouse", "myh7_share")),
    ("Protein, other studies", mh("PXD083434") + mh("PXD043768"), mh("PXD074772") + mh("PXD054712") + mh("PXD061636")),
    ("Whole cells", cen("homo_sapiens", "cell", "myh7_share"), cen("mus_musculus", "cell", "myh7_share")),
]
for i, (lab, h, m) in enumerate(crow):
    yi = len(crow) - 1 - i
    ax.axhline(yi, color=PAL["faint"], lw=3, zorder=0)
    ax.scatter(m, yi + rng.uniform(-0.12, 0.12, len(m)), s=11, color=MOU, edgecolor=INK, linewidth=0.3, zorder=3)
    ax.scatter(h, yi + rng.uniform(-0.12, 0.12, len(h)), s=11, color=HUM, edgecolor=INK, linewidth=0.3, zorder=3)
ax.set_yticks(range(len(crow))); ax.set_yticklabels([r[0] for r in crow][::-1], fontsize=5.5)
ax.set_ylim(-0.6, len(crow) - 0.4)
ax.set_xlim(0, 1.02); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel(f"{gene('MYH7')} share")
panel_letter(fig, ax, "B", dx_mm=-30)

# ---------------- C: one bulk RNA study of five species
ax = mm_axes(fig, 147, 9, 22, 47); style_axes(ax)
Z = pd.read_csv(RES / "gse325522_heart.tsv", sep="\t")
order = [("cyno", "Macaque", PAL["lavender"]), ("dog", "Dog", OTH), ("pig", "Pig", OTH), ("mouse", "Mouse", MOU),
         ("rat", "Rat", MOU)]
if set(Z.species) != {o[0] for o in order}:
    raise SystemExit(f"unexpected species in gse325522_heart.tsv: {sorted(set(Z.species))}")
for i, (sp, lab, col) in enumerate(order):
    v = Z[Z.species == sp]["share"]
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=4, color=col, edgecolor=INK, linewidth=0.2, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [v.median()] * 2, color=INK, lw=0.8, zorder=4)
ax.axhline(0.5, color=PAL["mid"], lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.set_xticks(range(len(order))); ax.set_xticklabels([o[1] for o in order], rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylim(0, 1.02); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"])
ax.set_ylabel("PMCA4 share"); ax.set_xlim(-0.6, len(order) - 0.4)
panel_letter(fig, ax, "C", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "pmca4-human-heart"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(str(out) + ".png", site / "fig2.png")
print("wrote", out)
