#!/usr/bin/env python3
"""Figure 1: one donor supplies the Tabula Sapiens heart CLDN6 signal, which the other adult hearts examined lack.

Reads results/*.tsv and numbers.json only. Writes figures/fig1.{pdf,png} and copies fig1.png to the site.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())
MIN_CM = 50
rng = np.random.default_rng(1)
TS_C, REF_C, FET_C, GREY = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


fig = new_figure(height_mm=114)

# ---------------------------------------------------------------- A: who supplies the cardiomyocytes
ax = mm_axes(fig, 36, 78, 46, 20)
style_axes(ax)
D = rd("ts_current_cm_by_donor.tsv").set_index("donor_id")
rows = [("All cardiomyocytes", D.n_cm), (f"{gene('CLDN6')}+ cardiomyocytes", D.cldn6_pos)]
for i, (lab, s) in enumerate(rows):
    tot = s.sum()
    left = 0.0
    for d in ["TSP12"] + sorted(x for x in s.index if x != "TSP12"):
        w = 100 * s[d] / tot
        if w <= 0:
            continue
        ax.barh(1 - i, w, left=left, height=0.55, color=TS_C if d == "TSP12" else PAL["blue_light"],
                edgecolor="white", linewidth=0.4)
        left += w
ax.set_yticks([1, 0])
ax.set_yticklabels([r[0] for r in rows])
ax.set_xlim(0, 100)
ax.set_ylim(-0.6, 1.6)
ax.set_xlabel("Share of Tabula Sapiens heart (%)")
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.legend(handles=[Patch(color=TS_C, label="donor TSP12"), Patch(color=PAL["blue_light"], label="five other donors")],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-34)

# ---------------------------------------------------------------- B: per-donor CLDN6+ cardiomyocytes
ax = mm_axes(fig, 104, 71, 64, 38)
style_axes(ax, grid=True)
groups = []
DA = rd("ts_current_cm_by_donor_assay.tsv")
t12 = DA[(DA.donor_id == "TSP12") & (DA.assay_group == "10x")]
groups.append(("TSP12", 100 * t12.cldn6_frac.values, TS_C))
oth = D.drop(index="TSP12")
groups.append(("other TS donors", 100 * oth[oth.n_cm >= MIN_CM].cldn6_frac.values, PAL["blue_light"]))
R = rd("reference_cm_by_donor.tsv")
R = R[R.n_cm >= MIN_CM]
for ds, lab in [("Litvinukova 2020", "Litviňuková"), ("Kanemaru 2023", "Kanemaru"), ("Reichart 2022", "Reichart"),
                ("Eraslan 2022", "Eraslan")]:
    groups.append((lab, 100 * R[R.dataset == ds].cldn6_frac.values, REF_C))
F = rd("fetal_cm_by_stage.tsv").sort_values("week")
groups.append(("fetal, 9–12 wk", 100 * F.cldn6_frac.values, FET_C))
for i, (lab, v, c) in enumerate(groups):
    x = i + rng.uniform(-0.18, 0.18, len(v)) if len(v) > 1 else np.full(len(v), float(i))
    ax.scatter(x, v, s=9, color=c, edgecolor="white", linewidth=0.3, zorder=3)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[0] for g in groups], fontsize=6, rotation=40, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(-3, 80)
ax.set_ylabel(f"Cardiomyocytes with {gene('CLDN6')} RNA (%)")
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- C: GTEx bulk heart with calibration genes
ax = mm_axes(fig, 14, 14, 86, 34)
style_axes(ax, grid=True)
C = rd("gtex_calibration.tsv")
C = C[C.target == "CLDN6"].reset_index(drop=True)
order = [0] + list(C[C.role == "calibration"].sort_values("tpm_lv", ascending=False).index)
C = C.loc[order].reset_index(drop=True)
floor = 1e-2
for i, x in C.iterrows():
    c = TS_C if x.role == "target" else GREY
    ax.scatter([i - 0.15], [max(x.tpm_lv, floor)], s=10, marker="o", color=c, edgecolor="white", linewidth=0.3,
               zorder=3)
    ax.scatter([i + 0.15], [max(x.tpm_aa, floor)], s=10, marker="s", color=c, edgecolor="white", linewidth=0.3,
               zorder=3)
ax.axhline(1, color=INK, lw=0.5, ls="--", zorder=1)
ax.set_yscale("log")
ax.set_ylim(floor / 1.5, 600)
ax.set_xticks(range(len(C)))
ax.set_xticklabels([gene(s) for s in C.symbol], rotation=45, ha="right", rotation_mode="anchor", fontsize=6)
ax.set_xlim(-0.6, len(C) - 0.4)
ax.set_ylabel("GTEx heart, median TPM")
ax.scatter([], [], s=10, marker="o", color=GREY, label="left ventricle")
ax.scatter([], [], s=10, marker="s", color=GREY, label="atrial appendage")
ax.legend(loc="upper right", ncol=2, fontsize=6, bbox_to_anchor=(1.0, 1.12))
panel_letter(fig, ax, "C", dx_mm=-12)

# ---------------------------------------------------------------- D: five targets
ax = mm_axes(fig, 126, 14, 42, 34)
style_axes(ax)
T = rd("targets.tsv").iloc[::-1].reset_index(drop=True)
for i, x in T.iterrows():
    a, b = 100 * x.ref_max_donor_frac, 100 * x.tsp12_cm10x_frac_current
    ax.plot([a, b], [i, i], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter([b], [i], s=14, color=TS_C, edgecolor="white", linewidth=0.3, zorder=3)
    ax.scatter([a], [i], s=14, color=REF_C, marker="s", edgecolor="white", linewidth=0.3, zorder=3)
ax.set_xscale("log")
ax.set_xlim(0.1, 150)
ax.set_xticks([0.1, 1, 10, 100])
ax.set_xticklabels(["0.1", "1", "10", "100"])
ax.set_yticks(range(len(T)))
ax.set_yticklabels([gene(t) for t in T.target])
ax.set_ylim(-0.6, len(T) - 0.4)
ax.set_xlabel("Cardiomyocytes positive (%)")
ax.scatter([], [], s=14, color=TS_C, label="TSP12")
ax.scatter([], [], s=14, color=REF_C, marker="s", label="highest reference donor")
ax.legend(loc="lower left", bbox_to_anchor=(-0.05, 1.0), ncol=1, fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-14)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "one-donor-heart"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("04_fig1.py: wrote", out)
