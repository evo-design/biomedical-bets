"""Figure 1: in the Michigan deposit, free fatty acids track the protocol arm, not PAH. Reads results/ only."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "catheter-arm-fatty-acids"
NONINV, CATH = PAL["blue"], PAL["magenta"]
CROSS, WITHIN = PAL["violet"], PAL["sage"]
GROUPS = [("Healthy", "Healthy", NONINV), ("LowRisk", "Low-risk\nSSc", NONINV),
          ("Normal Pressures", "Normal\npressure", CATH), ("Borderline Pressures", "Borderline\npressure", CATH),
          ("PAH", "PAH", CATH)]

samples = pd.read_csv(RES / "ffa201_samples.tsv", sep="\t")
cf = pd.read_csv(RES / "contrasts_ffa201.tsv", sep="\t")
sp = pd.read_csv(RES / "ffa_species.tsv", sep="\t")
rest_n = samples[samples.exercise == "No"].groupby("group").size()

fig = new_figure(height_mm=118)

# ---------------------------------------------------------------- A: design schematic
ax = mm_axes(fig, 6, 66, 80, 46)
ax.set_xlim(0, 100)
ax.set_ylim(0, 62)
ax.axis("off")
for x0, w, col in ((1, 37, PAL["blue_light"]), (47, 52, PAL["magenta_light"])):
    ax.add_patch(FancyBboxPatch((x0, 4), w, 48, boxstyle="round,pad=0,rounding_size=3", fc=col, ec="none",
                                alpha=0.55, zorder=0))
ax.text(19.5, 55, "Non-invasive arm", ha="center", va="bottom")
ax.text(73, 55, "Catheterization arm", ha="center", va="bottom")
ax.text(19.5, 38, f"Healthy ({rest_n['Healthy']})", ha="center", va="center")
ax.text(19.5, 14, f"Low-risk SSc ({rest_n['LowRisk']})", ha="center", va="center")
ax.text(52, 42, f"Normal pressure ({rest_n['Normal Pressures']})", ha="left", va="center")
ax.text(52, 32, f"Borderline pressure ({rest_n['Borderline Pressures']})", ha="left", va="center")
ax.text(52, 14, f"PAH ({rest_n['PAH']})", ha="left", va="center")
# bracket around the catheterized groups without PAH
ax.plot([89, 91, 91, 89], [45, 45, 29, 29], color=WITHIN, lw=0.8)
# within-arm comparison: PAH vs catheterized without PAH
ax.add_patch(FancyArrowPatch((66, 14), (91, 37), arrowstyle="-|>,head_length=2.2,head_width=1.2",
                             connectionstyle="angle,angleA=0,angleB=90,rad=2", mutation_scale=1, lw=1.0,
                             color=WITHIN, shrinkA=1, shrinkB=0))
ax.text(92.5, 20, "Within\narm", ha="left", va="center", fontsize=6)
# published comparison: PAH vs low-risk SSc (crosses arms)
ax.add_patch(FancyArrowPatch((51, 14), (35, 14), arrowstyle="<|-|>,head_length=2.2,head_width=1.2",
                             mutation_scale=1, lw=1.0, color=CROSS, shrinkA=0, shrinkB=0))
ax.text(43, 11, "Published", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=1.5)

# ---------------------------------------------------------------- B: FFA(20:1) per resting sample
ax = mm_axes(fig, 100, 72, 68, 40)
style_axes(ax)
rng = np.random.default_rng(7)
rest = samples[samples.exercise == "No"]
for i, (gname, lab, col) in enumerate(GROUPS):
    v = rest.loc[rest.group == gname, "log2_ffa_20_1"].dropna().sort_values().values
    jit = rng.uniform(-0.22, 0.22, len(v))
    ax.scatter(i + jit, v, s=7, color=col, lw=0, alpha=0.85, zorder=2)
    ax.plot([i - 0.32, i + 0.32], [v.mean()] * 2, color=PAL["ink"], lw=1.0, zorder=3)
ax.axvspan(1.5, 4.5, color=PAL["faint"], zorder=0, lw=0)
ax.set_xticks(range(len(GROUPS)))
ax.set_xticklabels([lab for _, lab, _ in GROUPS])
ax.set_xlim(-0.6, 4.6)
ax.set_ylabel("FFA(20:1), log$_2$ intensity")
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- C: forest of fold changes (rest and exercise)
ax = mm_axes(fig, 47, 10, 46, 46)
style_axes(ax)
rows = [("PAH_vs_LowRisk", "PAH vs low-risk SSc", CROSS),
        ("NormalP_vs_LowRisk", "Normal pressure vs low-risk", CROSS),
        ("Borderline_vs_LowRisk", "Borderline vs low-risk", CROSS),
        ("CathNoPAH_vs_LowRisk", "Catheterized without PAH vs low-risk", CROSS),
        ("PAH_vs_NormalP", "PAH vs normal pressure", WITHIN),
        ("PAH_vs_Borderline", "PAH vs borderline", WITHIN),
        ("PAH_vs_CathNoPAH", "PAH vs catheterized without PAH", WITHIN),
        ("LowRisk_vs_Healthy", "Low-risk SSc vs healthy", WITHIN)]
for i, (key, lab, col) in enumerate(rows):
    yy = len(rows) - 1 - i
    for state, dy, face in (("rest", 0.14, col), ("peak", -0.14, "white")):
        r = cf[(cf.state == state) & (cf.contrast == key)].iloc[0]
        ax.plot([r.fc_lo, r.fc_hi], [yy + dy] * 2, color=col, lw=0.9, zorder=2)
        ax.scatter([r.fc], [yy + dy], s=14, facecolor=face, edgecolor=col, lw=0.9, zorder=3)
ax.axvline(1, color=PAL["mid"], lw=0.6, ls="--", zorder=1)
ax.axhline(3.5, color=PAL["light"], lw=0.6, zorder=0)
ax.set_xscale("log", base=2)
ax.set_xticks([0.5, 1, 2, 4])
ax.set_xticklabels(["0.5", "1", "2", "4"])
ax.set_xlim(0.6, 4.2)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([lab for _, lab, _ in rows][::-1])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("FFA(20:1) fold change (95% CI)")
ax.scatter([], [], s=14, facecolor=PAL["ink2"], edgecolor=PAL["ink2"], label="Rest")
ax.scatter([], [], s=14, facecolor="white", edgecolor=PAL["ink2"], label="Peak exercise")
ax.legend(loc="lower right", bbox_to_anchor=(1.02, -0.02), handletextpad=0.1)
panel_letter(fig, ax, "C", dx_mm=-44)

# ---------------------------------------------------------------- D: all 16 FFA species
ax = mm_axes(fig, 120, 10, 48, 46)
style_axes(ax)
piv = sp.pivot(index="feature", columns="contrast", values="smd")
piv.index = [s.replace(" Arachidonic acid", "") for s in piv.index]
piv = piv.sort_values("CathNoPAH_vs_LowRisk")
yy = np.arange(len(piv))
ax.axvline(0, color=PAL["mid"], lw=0.6, ls="--", zorder=1)
for y_, a, b in zip(yy, piv["CathNoPAH_vs_LowRisk"], piv["PAH_vs_CathNoPAH"]):
    ax.plot([a, b], [y_, y_], color=PAL["light"], lw=0.8, zorder=1)
ax.scatter(piv["CathNoPAH_vs_LowRisk"], yy, s=12, color=CROSS, lw=0, zorder=3,
           label="Catheterized without PAH\nvs low-risk SSc")
ax.scatter(piv["PAH_vs_CathNoPAH"], yy, s=12, color=WITHIN, lw=0, zorder=3,
           label="PAH vs catheterized\nwithout PAH")
ax.set_yticks(yy)
ax.set_yticklabels(piv.index, fontsize=5.5)
ax.set_ylim(-0.7, len(piv) - 0.3)
ax.set_xlim(-0.9, 1.6)
ax.set_xlabel("Standardized difference (SD)")
ax.legend(loc="lower right", bbox_to_anchor=(1.04, -0.02), fontsize=5.5, handletextpad=0.1)
panel_letter(fig, ax, "D", dx_mm=-15)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
