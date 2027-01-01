"""Figure 2: inflamed blood gives false calls that depend on processing, and the base rate confines screening to
enriched cohorts. Reads results/scan_by_series.tsv, inflamed_variants.tsv, composition_corr.tsv and numbers.json only.
Aggregate counts only; no per-sample value is plotted."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text  # noqa: E402
from common import RES, FIG, SITE, wilson, ppv  # noqa: E402

nums = json.loads((HERE / "numbers.json").read_text())
S = pd.read_csv(RES / "scan_by_series.tsv", sep="\t")
V = pd.read_csv(RES / "inflamed_variants.tsv", sep="\t")
K = pd.read_csv(RES / "composition_corr.tsv", sep="\t")
MAG, GREY, BLUE = PAL["magenta"], PAL["mid"], PAL["blue"]

fig = new_figure(height_mm=100)

# ---------------- A: share of blood samples called, by diagnosis (scan, with quantile normalisation)
blood = S[(S.norm == "qnorm") & (S.tissue == "blood")].groupby("label")[["n", "call_qc"]].sum()
GROUPS = [("HC", "Healthy controls", GREY), ("SCZ", "Schizophrenia", GREY), ("BD", "Bipolar disorder", GREY),
          ("MDD", "Major depression", GREY), ("KD", "Kawasaki disease", BLUE), ("SLE", "Lupus (SLE)", BLUE),
          ("SARC", "Sarcoidosis", BLUE), ("TB", "Tuberculosis", BLUE), ("BACT", "Bacterial infection", BLUE),
          ("VIRAL", "Viral infection", BLUE)]
ax = mm_axes(fig, 30, 56, 40, 38)
for i, (lab, name, col) in enumerate(GROUPS):
    y = len(GROUPS) - 1 - i
    k, n = int(blood.loc[lab, "call_qc"]), int(blood.loc[lab, "n"])
    ax.barh(y, 100 * k / n, height=0.62, color=col, lw=0)
    ax.text(100 * k / n + 0.6, y, f"{k}/{n:,}", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(GROUPS)))
ax.set_yticklabels([g[1] for g in GROUPS][::-1])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(GROUPS) - 0.4)
ax.set_xlim(0, 30)
ax.set_xlabel("Samples called (%)")
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-28)

# ---------------- B: calls with and without quantile normalisation
inf = dict(nums["inflamed"])
# healthy controls of the 41 blood series of the scan: the cost of dropping quantile normalisation
inf["HC_blood"] = {"qnorm": nums["scan"]["blood"]["HC"]["calls"], "none": nums["scan"]["blood_noqn"]["HC"]["calls"],
                   "n": nums["scan"]["blood"]["HC"]["n"]}
ROWS = [("GSE59216_v4_carriers", "Carriers, GSE59216", MAG), ("GSE68004", "Kawasaki, GSE68004", BLUE),
        ("GSE73461", "Kawasaki, GSE73461", BLUE), ("GSE49454", "SLE, GSE49454", BLUE), ("GSE65391", "SLE, GSE65391", BLUE),
        ("HC_blood", "Healthy controls, 41 series", GREY)]
ax = mm_axes(fig, 110, 56, 34, 38)
for i, (key, name, col) in enumerate(ROWS):
    y = len(ROWS) - 1 - i
    d = inf[key]
    a, b = 100 * d["qnorm"] / d["n"], 100 * d["none"] / d["n"]
    ax.plot([a, b], [y, y], color=PAL["mid2"], lw=1.0, zorder=1)
    ax.plot([b], [y], marker="o", ms=5.4, mfc="white", mec=col, mew=0.8, ls="none", zorder=3)
    ax.plot([a], [y], marker="o", ms=3.6, color=col, ls="none", zorder=4)
    ax.text(103, y, f"{d['qnorm']} → {d['none']} of {d['n']:,}", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(ROWS)))
ax.set_yticklabels([r[1] for r in ROWS][::-1])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(ROWS) - 0.4)
ax.set_xlim(-3, 100)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("Samples called (%)")
style_axes(ax)
ax.plot([], [], marker="o", color=PAL["ink2"], ls="none", ms=3.6, label="with quantile normalization")
ax.plot([], [], marker="o", mfc="white", mec=PAL["ink2"], ls="none", ms=5.4, label="without")
ax.legend(loc="upper left", bbox_to_anchor=(0.02, 1.03), fontsize=6, ncol=1)
panel_letter(fig, ax, "B", dx_mm=-31)

# ---------------- C: region score against a lymphocyte-minus-neutrophil proxy, within series
ax = mm_axes(fig, 30, 10, 50, 30)
CROWS = [("HC", "Healthy controls", GREY), ("DEL22Q11", "Carriers", MAG), ("KD", "Kawasaki disease", BLUE),
         ("SLE", "Lupus (SLE)", BLUE)]
for i, (lab, name, col) in enumerate(CROWS):
    y = len(CROWS) - 1 - i
    d = K[(K.label == lab) & (K.tissue == "blood")].sort_values("stem")
    off = np.linspace(-0.22, 0.22, len(d)) if len(d) > 1 else np.zeros(1)
    ax.plot(d.rho.values, y + off, marker="o", ls="none", ms=2.8 if lab == "HC" else 4, color=col,
            mec="white", mew=0.3, alpha=0.9)
    if lab == "HC":
        ax.plot([np.median(d.rho)] * 2, [y - 0.32, y + 0.32], color=INK, lw=0.8)
ax.axvline(0, color=PAL["mid2"], lw=0.5, zorder=0)
ax.set_yticks(range(len(CROWS)))
ax.set_yticklabels([c[1] for c in CROWS][::-1])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(CROWS) - 0.4)
ax.set_xlim(-0.6, 1.0)
ax.set_xticks([-0.5, 0, 0.5, 1.0])
ax.set_xlabel("Spearman ρ, score against lymphocyte minus neutrophil genes")
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-28)

# ---------------- D: positive predictive value against carrier prevalence
fr = nums["scan"]["noninflamed_blood"]
k, n = fr["k"], fr["n"]
f = k / n
lo, hi = wilson(k, n)
prev = np.logspace(np.log10(1 / 20000), np.log10(0.05), 200)
ax = mm_axes(fig, 110, 10, 50, 28)
car = nums["carriers"]
for sens, col, lab in ((car["pooled_gse59216"]["k"] / car["pooled_gse59216"]["n"], MAG, "sensitivity 37/46"),
                       (car["tcell"]["del_rescaled_qc"] / car["tcell"]["n_del"], BLUE,
                        f"sensitivity {car['tcell']['del_rescaled_qc']}/{car['tcell']['n_del']}")):
    ax.fill_between(prev, 100 * ppv(sens, hi, prev), 100 * ppv(sens, lo, prev), color=col, alpha=0.18, lw=0)
    ax.plot(prev, 100 * ppv(sens, f, prev), color=col, lw=1.0, label=lab)
for p, txt in ((1 / 4000, "1 in 4,000"), (0.005, "0.5%")):
    ax.axvline(p, color=INK, lw=0.5, ls=(0, (3, 2)))
    ax.text(p * 1.12, 98, txt, ha="left", va="top", fontsize=6)
ax.set_xscale("log")
ax.set_xlim(prev[0], prev[-1])
ax.set_ylim(0, 100)
ax.set_xticks([1e-4, 1e-3, 1e-2])
ax.set_xticklabels(["0.01%", "0.1%", "1%"])
ax.set_xlabel("Carrier prevalence in the cohort")
ax.set_ylabel("Calls that are carriers (%)")
style_axes(ax)
ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), fontsize=6, ncol=2, columnspacing=1.0)
panel_letter(fig, ax, "D", dx_mm=-9, dy_mm=6)

audit_text(fig)
FIG.mkdir(exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
