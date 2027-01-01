"""Figure 1: MGST2 in human, monkey, and mouse brain vessels. Reads results/ and numbers.json only.

    python3 analysis/mgst2-brain-vessels/05_fig1.py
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
G = "MGST2"
COL = {"human": PAL["blue"], "primate": PAL["violet_mid"], "mouse": PAL["peach"], "cell": PAL["blue_light"]}
rng = np.random.default_rng(7)


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def tr(v):
    return np.log10(np.asarray(v, dtype=float) + 1)


def column(ax, x, donors, pooled, color, transform=lambda v: v, size=9, width=0.3):
    """Per-donor dots (jittered) and a horizontal bar at the pooled or median value; a diamond if no donors."""
    if donors is not None and len(donors):
        xs = x + rng.uniform(-0.6 * width, 0.6 * width, len(donors))
        ax.scatter(xs, transform(donors), s=size, color=color, edgecolor="none", alpha=0.85, zorder=3)
    ax.plot([x - width, x + width], [transform(pooled)] * 2, color=PAL["ink"], lw=1.0, zorder=4, solid_capstyle="butt")
    if donors is None or not len(donors):
        ax.scatter([x], [transform(pooled)], s=14, marker="D", color=color, edgecolor="none", zorder=5)


def log_axis(ax, ticks):
    ax.set_yticks(tr(ticks))
    ax.set_yticklabels([str(t) for t in ticks])
    ax.set_ylim(tr(0) - 0.08, tr(max(ticks)) + 0.05)


at = rd("atlas_cpm.tsv")
wd = rd("walchli_donor_cpm.tsv")
wd = wd[(wd.gate == "EC") & (wd.tissue == "control")]
mo = rd("vanlandewijck_mouse_cpm.tsv")
lu = rd("vanlandewijck_mouse_lung_cpm.tsv")


def donors(ds, cls, g=G):
    return at[(at.dataset == ds) & (at.cls == cls) & (at.donor != "all") & (at.gene == g)].sort_values("donor").cpm.values


def pooled(ds, cls, g=G):
    return float(at[(at.dataset == ds) & (at.cls == cls) & (at.donor == "all") & (at.gene == g)].cpm.iloc[0])


def sorted_mouse(df, g, gate="EC"):
    return float(df[(df.gate == gate) & (df.gene == g)].cpm.iloc[0])


fig = new_figure(height_mm=126)

# ---- A: endothelial MGST2 across datasets ----
ax = mm_axes(fig, 13, 78, 70, 40)
style_axes(ax)
cols = [("Temporal lobe, sorted", wd[wd.gene == G].cpm.values, float(wd[wd.gene == G].cpm.median()), "human"),
        ("Motor cortex", donors("M1_human", "EC"), pooled("M1_human", "EC"), "human"),
        ("Brain Cell Atlas", donors("HBCA", "EC"), pooled("HBCA", "EC"), "human"),
        ("Prefrontal cortex", donors("DLPFC", "EC"), pooled("DLPFC", "EC"), "human"),
        ("Marmoset cortex", donors("M1_marmoset", "EC"), pooled("M1_marmoset", "EC"), "primate"),
        ("Mouse cortex", donors("M1_mouse", "EC"), pooled("M1_mouse", "EC"), "mouse"),
        ("Mouse brain, Smart-seq2", donors("TMS_mouse", "EC"), pooled("TMS_mouse", "EC"), "mouse"),
        ("Mouse brain, sorted", None, sorted_mouse(mo, G), "mouse"),
        ("Mouse lung, sorted", None, sorted_mouse(lu, G), "mouse")]
for i, (lab, d, p, sp) in enumerate(cols):
    column(ax, i, d, p, COL[sp], transform=tr)
ax.set_xticks(range(len(cols)))
ax.set_xticklabels([c[0] for c in cols], rotation=45, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(cols) - 0.4)
log_axis(ax, (0, 1, 3, 10, 30, 100, 300, 1000))
ax.set_ylabel(f"Endothelial {gene(G)} RNA (CPM)")
for sp, lab, y in (("human", "Human", 0.98), ("primate", "Marmoset", 0.90), ("mouse", "Mouse", 0.82)):
    ax.scatter([0.83], [y], s=9, color=COL[sp], transform=ax.transAxes, clip_on=False)
    ax.text(0.86, y, lab, transform=ax.transAxes, va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-11)

# ---- B: the leukotriene C4-forming enzymes and ALOX5AP in brain endothelial cells, pooled per dataset ----
ax = mm_axes(fig, 97, 78, 44, 40)
style_axes(ax)
genes = ["MGST2", "MGST3", "LTC4S", "ALOX5AP"]
for j, g in enumerate(genes):
    hv = [float(wd[wd.gene == g].cpm.median())] + [pooled(ds, "EC", g) for ds in ("M1_human", "HBCA", "DLPFC")]
    mv = [pooled(ds, "EC", g) for ds in ("M1_mouse", "TMS_mouse")] + [sorted_mouse(mo, g)]
    x0 = 2.4 * j
    ax.scatter(x0 - 0.4 + rng.uniform(-0.2, 0.2, len(hv)), tr(hv), s=10, color=COL["human"], edgecolor="none", zorder=3)
    ax.scatter(x0 + 0.4 + rng.uniform(-0.2, 0.2, len(mv)), tr(mv), s=10, color=COL["mouse"], edgecolor="none", zorder=3)
ax.set_xticks([2.4 * j for j in range(len(genes))])
ax.set_xticklabels([gene(g) for g in genes], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-1.0, 2.4 * (len(genes) - 1) + 1.0)
log_axis(ax, (0, 1, 3, 10, 30, 100, 300, 1000))
ax.set_ylabel("Endothelial RNA (CPM)")
panel_letter(fig, ax, "B", dx_mm=-11)

# ---- C: genome-wide background of the human-to-mouse endothelial ratio ----
ax = mm_axes(fig, 150, 78, 20, 40)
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


def pv(species, group, g=G):
    row = p[(p.species == species) & (p.group == group) & (p.gene == g)].iloc[0]
    return np.array([float(x) for x in row.values_ppm.split(";")]), float(row.median_ppm)


ax = mm_axes(fig, 13, 12, 76, 36)
style_axes(ax)
cols = [("Human", "human", "BMV", "human"), ("Monkey", "monkey", "BMV", "primate"), ("Mouse", "mouse", "BMV", "mouse"),
        ("Human", "human", "brain", "human"), ("Monkey", "monkey", "brain", "primate"), ("Mouse", "mouse", "brain", "mouse"),
        ("hCMEC/D3", "human", "hCMEC_D3", "cell"), ("HBMEC", "human", "HBMEC_cib", "cell"),
        ("Primary", "human", "prBME", "cell"), ("HUVEC", "human", "HUVEC", "cell"), ("MBEC4", "mouse", "MBEC4", "mouse")]
xs = [0, 1, 2, 3.5, 4.5, 5.5, 7, 8, 9, 10, 11]
for x, (lab, sp, grp, c) in zip(xs, cols):
    vals, med = pv(sp, grp)
    column(ax, x, vals, med, COL[c])
ax.set_xticks(xs)
ax.set_xticklabels([c[0] for c in cols], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 11.6)
ax.set_ylim(-40, 1400)
ax.set_ylabel("MGST2 protein (ppm)")
for x, lab in ((1, "Microvessels"), (4.5, "Whole brain"), (9, "Cultured endothelial cells")):
    ax.text(x, 1400, lab, ha="center", va="bottom", fontsize=6)
for x in (2.75, 6.25):
    ax.axvline(x, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
panel_letter(fig, ax, "D", dx_mm=-11)

# ---- E: the three leukotriene C4-forming enzymes in microvessels ----
ax = mm_axes(fig, 103, 12, 34, 36)
style_axes(ax)
for j, g in enumerate(["MGST2", "MGST3", "LTC4S"]):
    for k, (sp, c) in enumerate((("human", "human"), ("monkey", "primate"), ("mouse", "mouse"))):
        vals, med = pv(sp, "BMV", g)
        column(ax, 3.4 * j + k, vals, med, COL[c], transform=tr, width=0.35)
ax.set_xticks([3.4 * j + 1 for j in range(3)])
ax.set_xticklabels(["MGST2", "MGST3", "LTC4S"])
ax.set_xlim(-0.7, 3.4 * 2 + 2.7)
log_axis(ax, (0, 1, 3, 10, 30, 100, 300, 1000))
ax.set_ylim(tr(0) - 0.08, tr(1600))
ax.set_ylabel("Microvessel protein (ppm)")
panel_letter(fig, ax, "E", dx_mm=-11)

# ---- F: laser-captured microvessel RNA ----
ax = mm_axes(fig, 152, 12, 17, 36)
style_axes(ax)
column(ax, 0, N["lcm"]["human_values"], N["lcm"]["human_median_tpm"], COL["human"])
column(ax, 1, N["lcm"]["mouse_values"], N["lcm"]["mouse_median_tpm"], COL["mouse"])
ax.set_xticks([0, 1])
ax.set_xticklabels(["Human", "Mouse"], rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(-1, 27)
ax.set_ylabel(f"Microvessel {gene(G)} RNA (TPM)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote figures/fig1.png and the site copy")
