"""Figure 2: gene assignment and compartments. Signal 1 shares variants only with CPZ molecular QTLs, signal 2 with
many genes; alleles that raise SOD3 raise CPZ protein in plasma at both signals; the signals also colocalize with
body traits. Reads results/ and numbers.json only."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402
from common import read_tsv  # noqa: E402

fig = new_figure(height_mm=62)

# ---------------------------------------------------------------- A: QTL credible sets sharing SOD3 signal variants
O = read_tsv("qtl_overlap_by_gene.tsv")
O = O[O.signal.isin(["S1", "S2"])].copy()
O["label"] = [g if g.startswith("ENSG") else "-".join(gene(x) for x in g.split("-")) for g in O.gene]
ax = mm_axes(fig, 33, 12, 28, 44)
style_axes(ax)
ylab, yv, cols, y = [], [], [], 0
for s, c in (("S2", PAL["blue"]), ("S1", PAL["magenta"])):
    d = O[O.signal == s].sort_values("n_sets")
    for _, r in d.iterrows():
        yv.append((y, r.n_sets, c))
        ylab.append(r.label)
        y += 1
    y += 0.8
for yy, n, c in yv:
    ax.barh(yy, n, color=c, height=0.7, lw=0)
    ax.text(n * 1.15, yy, str(int(n)), va="center", ha="left", fontsize=5.5)
ax.set_xscale("log")
ax.set_xlim(0.8, 400)
ax.set_xticks([1, 10, 100])
ax.set_xticklabels(["1", "10", "100"])
ax.minorticks_off()
ax.set_yticks([v[0] for v in yv])
ax.set_yticklabels(ylab, fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("QTL credible sets sharing\nSOD3 signal variants", linespacing=1.0)
n2 = sum(1 for v in yv if v[0] < len(O[O.signal == "S2"]))
ax.text(600, (len(O[O.signal == "S2"]) - 1) / 2, "signal 2", rotation=-90, ha="center", va="center", fontsize=6)
ax.text(600, len(O[O.signal == "S2"]) + 0.8 + 0.5, "signal 1", rotation=-90, ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-30)

# ---------------------------------------------------------------- B: CPZ protein per SOD3-raising allele
L = read_tsv("lookups.tsv").set_index(["accession", "snp"])
rows = [("GCST90470706", "Plasma SOD3, Olink"), ("GCST90240599", "Plasma CPZ, SomaScan"),
        ("GCST90426728", "CSF CPZ, SomaScan"), ("GCST90942032", "CSF CPZ, Olink")]
sig = [("rs3796735", -1, "signal 1 (rs3796735-C)", PAL["magenta"], 0.15),
       ("rs3103067", 1, "signal 2 (rs3103067-G)", PAL["blue"], -0.15)]
ax = mm_axes(fig, 97, 12, 25, 44)
style_axes(ax)
for i, (acc, lab) in enumerate(rows):
    y = len(rows) - 1 - i
    for rs, sgn, slab, c, off in sig:
        x = L.loc[(acc, rs)]
        b = sgn * x.beta
        ax.plot([b - 1.96 * x.se, b + 1.96 * x.se], [y + off, y + off], color=c, lw=0.9, solid_capstyle="butt")
        ax.scatter([b], [y + off], s=9, color=c, lw=0, zorder=3, label=slab if i == 0 else None)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([lab for _, lab in rows][::-1])
ax.set_ylim(-0.6, len(rows) - 0.2)
ax.set_xlim(-0.06, 0.4)
ax.set_xticks([0, 0.2, 0.4])
ax.set_xlabel("Effect per SOD3-raising\nallele (SD)", linespacing=1.0)
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.legend(loc="upper right", fontsize=5.5, bbox_to_anchor=(1.05, 1.04))
panel_letter(fig, ax, "B", dx_mm=-28)

# ---------------------------------------------------------------- C: traits colocalizing with the SOD3 signals
T = read_tsv("sod3_coloc.tsv")


def simple(t):
    t = str(t)
    if t.startswith("Pulse pressure"):
        return "Pulse pressure"
    if "FVC" in t:
        return "Lung function (FVC)"
    if "height" in t.lower() or "Height" in t:
        return "Height"
    if "veins" in t.lower():
        return "Vein or lymph node disease"
    if "Body size" in t:
        return "Body size, fat distribution"
    return t


T["trait"] = T.other_traitFromSource.map(simple)
agg = T.sort_values("h4", ascending=False).drop_duplicates(["signal", "trait"])
agg = agg.sort_values(["signal", "h4"], ascending=[False, True])
ax = mm_axes(fig, 152, 12, 15, 44)
style_axes(ax)
yy, labs = [], []
y = 0
for s, c in (("S2", PAL["blue"]), ("S1", PAL["magenta"])):
    d = agg[agg.signal == s]
    for _, r in d.iterrows():
        hatch = None
        fc = c
        if r.betaRatioSignAverage == -1:
            fc = PAL[{"S1": "magenta_light", "S2": "blue_light"}[s]]
        ax.barh(y, r.h4, color=fc, edgecolor=c, lw=0.5, height=0.7)
        if r.betaRatioSignAverage == -1:
            ax.text(0.04, y, "opposite sign", va="center", ha="left", fontsize=5)
        yy.append(y)
        labs.append(r.trait)
        y += 1
    y += 0.8
ax.set_yticks(yy)
ax.set_yticklabels(labs, fontsize=5.5)
ax.set_xlim(0, 1.0)
ax.set_xticks([0, 0.5, 1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Colocalization\nposterior (H4)", linespacing=1.0)
nS2 = (agg.signal == "S2").sum()
ax.text(1.12, (nS2 - 1) / 2, "signal 2", rotation=-90, ha="center", va="center", fontsize=6)
ax.text(1.12, nS2 + 0.8 + ((agg.signal == "S1").sum() - 1) / 2, "signal 1", rotation=-90, ha="center", va="center",
        fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-31)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "cpz-sod3-tail"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
