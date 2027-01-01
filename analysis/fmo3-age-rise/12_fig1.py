"""Figure 1 (GTEx: FMO3 age slopes per tissue, genome-wide rank, FMO2 against FMO3 slopes, pancreas by age) from
results/ and numbers.json."""
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
F.mkdir(exist_ok=True)
SITE = A.parents[1] / "site" / "assets" / "figures" / "fmo3-age-rise"
N = json.load(open(A / "numbers.json"))
HI = {"Pancreas": PAL["magenta"], "Liver": PAL["blue"]}
BRAIN = PAL["violet_mid"]


def short(t):
    return re.sub(r"\s*\(.*\)", "", t).replace(" - ", ", ")


def color(t):
    return HI.get(t, BRAIN if t.startswith("Brain") else PAL["ink2"])


fig = new_figure(118)

# A: age slope of FMO3 in each tissue, with HC3 95% intervals
ax = mm_axes(fig, 40, 12, 52, 100)
style_axes(ax)
T = pd.read_csv(R / "gtex_tissues.tsv", sep="\t").sort_values("slope").reset_index(drop=True)
y = np.arange(len(T))
for i, r in T.iterrows():
    c = color(r.tissue)
    line = HI.get(r.tissue, PAL["violet_light"] if r.tissue.startswith("Brain") else PAL["mid"])
    ax.plot([r.lo_hc3, r.hi_hc3], [i, i], color=line, lw=0.7, zorder=1)
    ax.scatter([r.slope], [i], s=9, zorder=2, color=c if r.q < 0.05 else "white", edgecolor=c, lw=0.6)
ax.axvline(0, color=INK, lw=0.5, zorder=0)
ax.set_yticks(y)
ax.set_yticklabels([short(t) for t in T.tissue], fontsize=5)
ax.tick_params(axis="y", length=0, pad=1.5)
ax.set_ylim(-0.8, len(T) - 0.2)
ax.set_xlim(-0.16, 0.36)
ax.set_xticks([-0.1, 0, 0.1, 0.2, 0.3])
ax.set_xticklabels(["\u22120.1", "0", "0.1", "0.2", "0.3"])
ax.set_xlabel("Change in " + gene("FMO3") + " per decade of age\n(log2 of 1 + TPM)")
ax.scatter([], [], s=9, color=PAL["ink2"], label="q < 0.05")
ax.scatter([], [], s=9, color="white", edgecolor=PAL["ink2"], lw=0.6, label="q \u2265 0.05")
ax.scatter([], [], s=9, color=BRAIN, label="Brain")
ax.legend(loc="lower right", fontsize=5.5, handletextpad=0.2, borderaxespad=0.2)
panel_letter(fig, ax, "A", dx_mm=-38, dy_mm=2)

# B: genome-wide distribution of the mean age t statistic
ax = mm_axes(fig, 116, 88, 50, 24)
style_axes(ax)
rk = pd.read_csv(R / "gtex_rank.tsv", sep="\t")
bins = np.arange(-4, 5.5, 0.25)
ax.hist(rk.mean_t_expressed.clip(-4, 5.49), bins=bins, color=PAL["mid"], lw=0)
ax.set_yscale("log")
ax.set_ylim(0.7, 5000)
f3 = rk.loc[rk.symbol == "FMO3", "mean_t_expressed"].iloc[0]
ax.annotate(gene("FMO3"), xy=(f3, 1.2), xytext=(f3 - 0.1, 60), ha="center", fontsize=6, color=INK,
            arrowprops=dict(arrowstyle="-|>", color=PAL["magenta"], lw=0.7, mutation_scale=6))
f2 = rk.loc[rk.symbol == "FMO2", "mean_t_expressed"].iloc[0]
ax.annotate(gene("FMO2"), xy=(f2, 1.2), xytext=(f2 - 0.6, 12), ha="center", fontsize=6, color=INK,
            arrowprops=dict(arrowstyle="-|>", color=PAL["blue"], lw=0.7, mutation_scale=6))
e = rk.loc[rk.symbol == "EDA2R", "mean_t_expressed"].iloc[0]
ax.text(e, 1.6, gene("EDA2R"), ha="center", va="bottom", fontsize=5.5, color=INK)
ax.set_xlim(-4, 5.6)
ax.set_xlabel("Mean age t statistic across tissues")
ax.set_ylabel("Protein-coding genes")
panel_letter(fig, ax, "B", dx_mm=-14, dy_mm=2)

# C: FMO2 slope against FMO3 slope, one point per tissue
ax = mm_axes(fig, 116, 50, 50, 24)
style_axes(ax)
Fm = pd.read_csv(R / "gtex_fmo_family.tsv", sep="\t")
f2t = Fm[Fm.gene == "FMO2"]
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.scatter(f2t.fmo3_slope, f2t.slope, s=8, lw=0, zorder=2,
           color=[BRAIN if t.startswith("Brain") else PAL["blue"] for t in f2t.tissue])
ax.set_xlim(-0.03, 0.21)
ax.set_xticks([0, 0.1, 0.2])
ax.set_ylim(min(-0.1, f2t.slope.min() - 0.02), max(0.3, f2t.slope.max() + 0.02))
ax.set_xlabel(gene("FMO3") + " change per decade")
ax.set_ylabel(gene("FMO2") + " change\nper decade")
panel_letter(fig, ax, "C", dx_mm=-14, dy_mm=2)

# D: pancreas FMO3 by donor age bracket
ax = mm_axes(fig, 116, 12, 50, 24)
style_axes(ax)
P = pd.read_csv(R / "gtex_pancreas_donors.tsv", sep="\t")
br = sorted(P.age_bracket.unique())
rng = np.random.default_rng(1)  # fixed horizontal jitter
for i, b in enumerate(br):
    v = np.sort(P.loc[P.age_bracket == b, "log2_tpm"].values)
    x = i + rng.uniform(-0.26, 0.26, len(v))
    ax.scatter(x, v, s=3, color=PAL["magenta_light"], lw=0, zorder=1)
    ax.plot([i - 0.32, i + 0.32], [np.median(v)] * 2, color=PAL["magenta"], lw=1.1, zorder=2)
ax.set_xticks(range(len(br)))
ax.set_xticklabels(br)
ax.set_ylabel("Pancreas " + gene("FMO3") + "\n(log2 of 1 + TPM)")
ax.set_xlabel("Donor age (years)")
ax.set_ylim(0, max(3.6, float(P.log2_tpm.max()) + 0.15))  # cover every sample
panel_letter(fig, ax, "D", dx_mm=-14, dy_mm=2)

audit_text(fig)
save(fig, str(F / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(F / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
