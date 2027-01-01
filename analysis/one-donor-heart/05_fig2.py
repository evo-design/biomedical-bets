#!/usr/bin/env python3
"""Figure 2: the TSP12 cardiomyocytes look fetal, and their CLDN6 is not ambient RNA from the hepatocyte-like cells.

Reads results/*.tsv and numbers.json only. Writes figures/fig2.{pdf,png} and copies fig2.png to the site.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())
MIN_CM = 50
rng = np.random.default_rng(1)
TS_C, REF_C, FET_C, GREY = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
FLOOR = 1e-5


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


fig = new_figure(height_mm=62)

# ---------------------------------------------------------------- A: troponin I isoform ratio
ax = mm_axes(fig, 14, 14, 62, 42)
style_axes(ax, grid=True)
D = rd("ts_current_cm_by_donor.tsv").set_index("donor_id")
oth = D.drop(index="TSP12")
R = rd("reference_cm_by_donor.tsv")
R = R[R.n_cm >= MIN_CM]
RE = rd("reichart_troponin_by_disease_donor.tsv")
F = rd("fetal_cm_by_stage.tsv").sort_values("week")
groups = [("TSP12", [D.loc["TSP12", "TNNI1_over_TNNI3"]], TS_C),
          ("other\nTS donors", oth[oth.n_cm >= MIN_CM].TNNI1_over_TNNI3.values, PAL["blue_light"]),
          ("Kanemaru", R[R.dataset == "Kanemaru 2023"].TNNI1_over_TNNI3.values, REF_C),
          ("Reichart\nnormal", RE[RE.disease == "normal"].TNNI1_over_TNNI3.values, REF_C),
          ("Reichart\nDCM", RE[RE.disease == "dilated cardiomyopathy"].TNNI1_over_TNNI3.values, GREY),
          ("fetal\n9–12 wk", F.TNNI1_over_TNNI3.values, FET_C)]
for i, (lab, v, c) in enumerate(groups):
    v = np.maximum(np.asarray(v, float), FLOOR)
    x = i + rng.uniform(-0.2, 0.2, len(v)) if len(v) > 1 else np.full(len(v), float(i))
    ax.scatter(x, v, s=8, color=c, edgecolor="white", linewidth=0.3, zorder=3)
ax.set_yscale("log")
ax.set_ylim(FLOOR / 2, 100)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[0] for g in groups], fontsize=6)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylabel(f"{gene('TNNI1')} / {gene('TNNI3')} in cardiomyocytes")
panel_letter(fig, ax, "A", dx_mm=-12)

# ---------------------------------------------------------------- B: ambient test
ax = mm_axes(fig, 92, 14, 38, 42)
style_axes(ax)
S = rd("ambient_source_genes.tsv")
for cls, c, z, s in [("other", GREY, 2, 7), ("hepatic", REF_C, 3, 9)]:
    x = S[S["class"] == cls]
    ax.scatter(x.r_endo, x.r_cm, s=s, color=c, edgecolor="white", linewidth=0.3, zorder=z)
AS = rd("ambient_summary.tsv").iloc[0]
ax.scatter([AS.cldn6_r_endo], [AS.cldn6_r_cm], s=16, color=TS_C, edgecolor="white", linewidth=0.3, zorder=4)
ax.annotate(gene("CLDN6"), (AS.cldn6_r_endo, AS.cldn6_r_cm), xytext=(4, -1),
            textcoords="offset points", fontsize=6, va="center")
lim = (3e-3, 3)
ax.plot(lim, lim, color=INK, lw=0.5, ls="--", zorder=1)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(*lim)
ax.set_ylim(*lim)
ax.set_xlabel("Endothelial cells / source")
ax.set_ylabel("Cardiomyocytes / source")
ax.scatter([], [], s=9, color=REF_C, label="secreted liver genes")
ax.scatter([], [], s=7, color=GREY, label="other source genes")
ax.legend(loc="lower right", fontsize=6, handletextpad=0.2, borderaxespad=0.0)
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- C: CLDN6 by capture route
ax = mm_axes(fig, 146, 14, 22, 42)
style_axes(ax, grid=True)
V = N["release1"]
bars = [("10x atria", V["atria_cldn6_pct"], TS_C),
        ("10x ventricle", V["ventricle_cldn6_pct"], TS_C),
        ("Smart-seq2", 100 * V["ss2_cm_cldn6"] / V["ss2_cm_n"], TS_C),
        ("Smart-seq2,\nother cells", 100 * V["ss2_other_cldn6"] / V["ss2_other_n"], GREY)]
for i, (lab, v, c) in enumerate(bars):
    ax.bar(i, v, width=0.65, color=c, edgecolor="none", zorder=3)
ax.set_xticks(range(len(bars)))
ax.set_xticklabels([b[0] for b in bars], rotation=45, ha="right", rotation_mode="anchor", fontsize=6)
ax.set_xlim(-0.6, len(bars) - 0.4)
ax.set_ylim(0, 80)
ax.set_ylabel(f"Cells with {gene('CLDN6')} RNA (%)")
panel_letter(fig, ax, "C", dx_mm=-12)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "one-donor-heart"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("05_fig2.py: wrote", out)
