#!/usr/bin/env python3
"""Figure 2: the nerve signal is not an alignment artefact, holds under other usage definitions, recurs in independent
SRA libraries (adult dorsal root ganglia, melanocytes), and sits among normal neural tissues in a GTEx and TCGA atlas.
Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from sema import CORD, FIG, HERE, MET, NERVE, PRIM, RES, SITE, ADRENAL  # noqa: E402

C_MEL, C_NERVE, C_CNS, C_GREY = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
N = json.load(open(HERE / "numbers.json"))
tg, sra = N["tcga_gtex"], N["sra"]
P = pd.read_csv(RES / "persample_tcga_gtex.tsv.gz", sep="\t")
I = pd.read_csv(RES / "sra_informative.tsv.gz", sep="\t")
A = pd.read_csv(RES / "atlas.tsv", sep="\t")
rng = np.random.default_rng(11)
fig = new_figure(height_mm=100)

# ---- A: J1 against J2 per library ----
ax = mm_axes(fig, 13, 56, 40, 38)
style_axes(ax)
for grp, c, lab in [(NERVE, C_NERVE, "Tibial nerve"), (MET, C_MEL, "Metastatic melanoma")]:
    z = P[P.grp == grp]
    jx = rng.uniform(-0.18, 0.18, len(z))
    jy = rng.uniform(-0.18, 0.18, len(z))
    ax.scatter(np.log10(z.J1 + 1) + jx * 0.1, np.log10(z.J2 + 1) + jy * 0.1, s=2.5, color=c, lw=0, alpha=0.6, label=lab)
ticks = [0, 1, 3, 10, 30, 100, 300]
ax.set_xticks(np.log10(np.array(ticks) + 1))
ax.set_xticklabels([str(t) for t in ticks])
ax.set_yticks(np.log10(np.array(ticks) + 1))
ax.set_yticklabels([str(t) for t in ticks])
ax.set_xlim(-0.1, np.log10(301))
ax.set_ylim(-0.1, np.log10(301))
ax.set_xlabel("J1 reads")
ax.set_ylabel("J2 reads")
ax.legend(loc="upper left", fontsize=5.5, markerscale=2.5, frameon=False, borderaxespad=0.1)
panel_letter(fig, ax, "A", dx_mm=-11, dy_mm=2.5)

# ---- B: nerve / melanoma ratio of median usage under three definitions ----
h = tg["headline"]
ax = mm_axes(fig, 86, 56, 26, 38)
style_axes(ax)
rows = [("J1/(J1 + S)", h["usage"]), ("J1/(all reads from\nthe exon 17 donor)", h["usage_donor"]),
        ("Mean of J1 and J2\nincluding the\nalternative donor", h["usage_cassette"])]
for i, (lab, d) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.plot([d["nerve_over_met_lo"], d["nerve_over_met_hi"]], [y, y], color=C_NERVE, lw=0.9)
    ax.scatter([d["nerve_over_met"]], [y], s=16, color=C_NERVE, zorder=3)
ax.axvline(1, color=INK, lw=0.5, zorder=0)
ax.set_xscale("log")
ax.set_xlim(0.5, 2)
ax.set_xticks([0.5, 1, 2])
ax.set_xticklabels(["0.5", "1", "2"])
ax.minorticks_off()
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.5)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Nerve / melanoma,\nmedian usage")
panel_letter(fig, ax, "B", dx_mm=-34, dy_mm=2.5)

# ---- C: atlas, abundance against usage ----
ax = mm_axes(fig, 126, 56, 43, 38)
style_axes(ax, grid=True)
At = A[(A.n_inf_inc >= 20)].copy()
hi = {MET: (C_MEL, "Metastatic\nmelanoma"), PRIM: (C_MEL, "Primary\nmelanoma"), NERVE: (C_NERVE, "Tibial nerve"),
      CORD: (C_CNS, "Spinal cord"), ADRENAL: (PAL["ink2"], "Adrenal")}
for r in At.itertuples(index=False):
    if r.grp in hi:
        continue
    tumor = r.grp.startswith("TCGA")
    ax.scatter([r.inc_per_M_jx_mean], [100 * r.usage_inc_median], s=7, marker="^" if tumor else "o",
               facecolor="white", edgecolor=C_GREY, lw=0.6, zorder=2)
off = {MET: (1.2, -0.6, "left"), PRIM: (1.1, 1.0, "left"), NERVE: (0.8, 0.9, "right"), CORD: (0.83, 0.9, "right"),
       ADRENAL: (1.2, -0.3, "left")}
for g, (c, lab) in hi.items():
    r = At[At.grp == g].iloc[0]
    x, y = r.inc_per_M_jx_mean, 100 * r.usage_inc_median
    ax.scatter([x], [y], s=16, marker="^" if g.startswith("TCGA") else "o", color=c, zorder=3)
    fx, dy, ha = off[g]
    ax.text(x * fx, y + dy, lab, fontsize=5.5, ha=ha, va="center")
ax.set_xscale("log")
ax.set_xlim(0.005, 4)
ax.set_xticks([0.01, 0.1, 1])
ax.set_xticklabels(["0.01", "0.1", "1"])
ax.set_ylim(0, 9)
ax.set_xlabel("Inclusion reads per $10^6$\njunction reads (mean)")
ax.set_ylabel("Median inclusion (%)")
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=2.5)

# ---- D: independent SRA libraries ----
ax = mm_axes(fig, 13, 10, 156, 32)
style_axes(ax, grid=True)
pr = sra["projects"]
groups = [(I[I.cls == "melanoma"].usage, "Melanoma\n(82 projects)", C_MEL),
          (I[I.cls == "melanocyte"].usage, "Normal melanocytes\n(20 projects)", PAL["mauve"]),
          (I[(I.cls == "DRG") & (I.study == "SRP149781")].usage, "Adult dorsal root\nganglia", C_NERVE),
          (I[(I.cls == "DRG") & (I.study == "SRP113004")].usage, "Adult trigeminal\nganglia", C_NERVE),
          (I[(I.cls == "schwann") & (I.study == "SRP082143")].usage, "Schwann-cell\nmodels", C_GREY),
          (I[(I.cls == "spinal_cord") & (I.study == "ERP016243")].usage, "Fetal spinal\ncord", C_CNS),
          (I[(I.cls == "spinal_cord") & (I.study == "ERP108322")].usage, "Spinal cord\nprogenitors in vitro", C_CNS)]
cap = 40
for x, (v, lab, c) in enumerate(groups):
    v = np.asarray(v, float) * 100
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    ax.add_patch(mpatches.Rectangle((x - 0.3, q1), 0.6, max(q3 - q1, 0.15), fc=c, ec="none", alpha=0.3, zorder=1))
    ax.plot([x - 0.3, x + 0.3], [med, med], color=INK, lw=1.2, zorder=4)
    jit = rng.uniform(-0.22, 0.22, len(v))
    inside = v <= cap
    size = 2.2 if len(v) >= 50 else 9
    ax.scatter(x + jit[inside], v[inside], s=size, color=c, lw=0, alpha=0.8, zorder=3)
    if (~inside).any():
        ax.scatter(x + jit[~inside], np.full((~inside).sum(), cap), s=9, marker="^", facecolor="white", edgecolor=c,
                   lw=0.6, zorder=3, clip_on=False)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[1] for g in groups], fontsize=5.5)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(0, cap)
ax.set_ylabel("Exon usage (%)")
panel_letter(fig, ax, "D", dx_mm=-11, dy_mm=2.5)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
