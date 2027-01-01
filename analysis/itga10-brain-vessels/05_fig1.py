"""Figure 1: ITGA10 in human, monkey, and mouse brain vessels. Reads results/ and numbers.json only.

    python3 analysis/itga10-brain-vessels/05_fig1.py
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
REPO = HERE.parents[1]
SLUG = HERE.name
N = json.load(open(HERE / "numbers.json"))
G = "ITGA10"
COL = {"human": PAL["blue"], "marmoset": PAL["violet_mid"], "mouse": PAL["peach"], "cell": PAL["blue_light"],
       "gbm": PAL["magenta"]}
rng = np.random.default_rng(7)


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def tr(v):
    return np.log10(np.asarray(v, dtype=float) + 1)


def column(ax, x, donors, pooled, color, transform=lambda v: v, marker="o", size=9):
    """Per-donor dots (jittered) and a horizontal bar at the pooled or median value."""
    if donors is not None and len(donors):
        xs = x + rng.uniform(-0.18, 0.18, len(donors))
        ax.scatter(xs, transform(donors), s=size, color=color, edgecolor="none", alpha=0.85, zorder=3)
    ax.plot([x - 0.3, x + 0.3], [transform(pooled)] * 2, color=PAL["ink"], lw=1.0, zorder=4, solid_capstyle="butt")
    if donors is None or not len(donors):
        ax.scatter([x], [transform(pooled)], s=14, marker="D", color=color, edgecolor="none", zorder=5)


def log_axis(ax, ticks=(0, 1, 3, 10, 30, 100, 300)):
    ax.set_yticks(tr(ticks))
    ax.set_yticklabels([str(t) for t in ticks])
    ax.set_ylim(tr(0) - 0.08, tr(max(ticks)) + 0.05)


at = rd("atlas_cpm.tsv")
at = at[at.gene == G]
wd = rd("walchli_donor_cpm.tsv")
wd = wd[(wd.gene == G) & (wd.gate == "EC")]


def donors(ds, cls):
    return at[(at.dataset == ds) & (at.cls == cls) & (at.donor != "all")].sort_values("donor").cpm.values


def pooled(ds, cls):
    return float(at[(at.dataset == ds) & (at.cls == cls) & (at.donor == "all")].cpm.iloc[0])


fig = new_figure(height_mm=118)

# ---- A: endothelial cells across datasets ----
ax = mm_axes(fig, 13, 70, 66, 40)
style_axes(ax)
cols = [("Temporal lobe,\nsorted", wd[wd.tissue == "control"].cpm.values, N["sorted"]["control_median"], "human"),
        ("Motor\ncortex", donors("M1_human", "EC"), pooled("M1_human", "EC"), "human"),
        ("Brain Cell\nAtlas", donors("HBCA", "EC"), pooled("HBCA", "EC"), "human"),
        ("Prefrontal\ncortex", donors("DLPFC", "EC"), pooled("DLPFC", "EC"), "human"),
        ("Marmoset\nmotor cortex", donors("M1_marmoset", "EC"), pooled("M1_marmoset", "EC"), "marmoset"),
        ("Mouse\nmotor cortex", donors("M1_mouse", "EC"), pooled("M1_mouse", "EC"), "mouse"),
        ("Mouse brain,\nsorted", None, N["sorted"]["mouse"], "mouse")]
for i, (lab, d, p, sp) in enumerate(cols):
    column(ax, i, d, p, COL[sp], transform=tr)
ax.set_xticks(range(len(cols)))
ax.set_xticklabels([c[0] for c in cols], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(cols) - 0.4)
log_axis(ax)
ax.set_ylabel(f"Endothelial {gene(G)} RNA (CPM)")
for sp, y in (("human", 0.98), ("marmoset", 0.90), ("mouse", 0.82)):
    ax.scatter([0.83], [y], s=9, color=COL[sp], transform=ax.transAxes, clip_on=False)
    ax.text(0.86, y, sp.capitalize(), transform=ax.transAxes, va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---- B: pericytes and smooth muscle cells ----
ax = mm_axes(fig, 92, 70, 44, 40)
style_axes(ax)
cols = [("Atlas", "HBCA", "pericyte", "human"), ("Prefrontal", "DLPFC", "pericyte", "human"),
        ("Marmoset", "M1_marmoset", "pericyte", "marmoset"), ("Mouse", "M1_mouse", "pericyte", "mouse"),
        ("Atlas", "HBCA", "SMC", "human"), ("Prefrontal", "DLPFC", "SMC", "human"),
        ("Mouse", "M1_mouse", "SMC", "mouse")]
xs = [0, 1, 2, 3, 4.6, 5.6, 6.6]
for x, (lab, ds, cls, sp) in zip(xs, cols):
    column(ax, x, donors(ds, cls), pooled(ds, cls), COL[sp], transform=tr)
ax.set_xticks(xs)
ax.set_xticklabels([c[0] for c in cols], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 7.2)
log_axis(ax)
ax.set_ylabel(f"{gene(G)} RNA (CPM)")
ax.text(1.5, tr(300), "Pericytes", ha="center", va="bottom", fontsize=6)
ax.text(5.6, tr(300), "Smooth muscle", ha="center", va="bottom", fontsize=6)
ax.axvline(3.8, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
panel_letter(fig, ax, "B", dx_mm=-11)

# ---- C: genome-wide background of the human-to-mouse endothelial ratio ----
ax = mm_axes(fig, 146, 70, 24, 40)
style_axes(ax)
bg = rd("sorted_ec_background_genes.tsv")
bins = np.arange(-12, 12.01, 0.5)
ax.hist(bg.log2_ratio.clip(-11.9, 11.9), bins=bins, orientation="horizontal", color=PAL["mid2"], edgecolor="none")
v = N["sorted"]["background"]["log2"]
ax.axhline(v, color=COL["human"], lw=1.0)
ax.text(ax.get_xlim()[1] * 0.98, v + 0.4, gene(G), ha="right", va="bottom", fontsize=6)
ax.set_ylim(-12, 12)
ax.set_yticks([-10, -5, 0, 5, 10])
ax.set_ylabel("log$_2$ human / mouse, endothelial")
ax.set_xlabel("Genes")
panel_letter(fig, ax, "C", dx_mm=-11)

# ---- D: microvessel proteome, whole brain, and cultured endothelial cells ----
p = rd("proteome_genes.tsv")
p = p[p.gene == G]


def pv(species, group):
    row = p[(p.species == species) & (p.group == group)].iloc[0]
    return np.array([float(x) for x in row.values_ppm.split(";")]), float(row.median_ppm)


ax = mm_axes(fig, 13, 12, 80, 36)
style_axes(ax)
cols = [("Human", "human", "BMV", "human"), ("Monkey", "monkey", "BMV", "marmoset"), ("Mouse", "mouse", "BMV", "mouse"),
        ("Human", "human", "brain", "human"), ("Monkey", "monkey", "brain", "marmoset"), ("Mouse", "mouse", "brain", "mouse"),
        ("hCMEC/D3", "human", "hCMEC_D3", "cell"), ("HBMEC", "human", "HBMEC_cib", "cell"),
        ("Primary", "human", "prBME", "cell"), ("HUVEC", "human", "HUVEC", "cell"),
        ("MBEC4", "mouse", "MBEC4", "mouse")]
xs = [0, 1, 2, 3.5, 4.5, 5.5, 7, 8, 9, 10, 11]
for x, (lab, sp, grp, c) in zip(xs, cols):
    vals, med = pv(sp, grp)
    column(ax, x, vals, med, COL[c])
ax.set_xticks(xs)
ax.set_xticklabels([c[0] for c in cols], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 11.6)
ax.set_ylim(-1, 25)
ax.set_ylabel("Integrin α10 protein (ppm)")
for x, lab in ((1, "Microvessels"), (4.5, "Whole brain"), (9, "Cultured endothelial cells")):
    ax.text(x, 25, lab, ha="center", va="bottom", fontsize=6)
for x in (2.75, 6.25):
    ax.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
panel_letter(fig, ax, "D", dx_mm=-11)

# ---- E: laser-captured microvessel RNA ----
ax = mm_axes(fig, 108, 12, 17, 36)
style_axes(ax)
column(ax, 0, N["lcm"]["human_values"], N["lcm"]["human_median_tpm"], COL["human"])
column(ax, 1, N["lcm"]["mouse_values"], N["lcm"]["mouse_median_tpm"], COL["mouse"])
ax.set_xticks([0, 1])
ax.set_xticklabels(["Human", "Mouse"], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(-2, 45)
ax.set_ylabel(f"Microvessel {gene(G)} RNA (TPM)")
panel_letter(fig, ax, "E", dx_mm=-11)

# ---- F: glioblastoma against temporal-lobe endothelial cells ----
ax = mm_axes(fig, 141, 12, 21, 36)
style_axes(ax)
column(ax, 0, wd[wd.tissue == "control"].cpm.values, N["sorted"]["control_median"], COL["human"])
column(ax, 1, wd[wd.tissue == "GBM"].cpm.values, N["sorted"]["gbm_median"], COL["gbm"])
ax.set_xticks([0, 1])
ax.set_xticklabels(["Temporal\nlobe", "Glioblastoma"], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 200)
ax.set_ylabel(f"Endothelial {gene(G)} RNA (CPM)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote figures/fig1.png and the site copy")
