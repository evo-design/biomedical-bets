"""Figure 2: the rise is absent where cases and comparators were sampled alike, and the deposit's differences sit
between arms. Reads results/ only."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "catheter-arm-fatty-acids"
CROSS, WITHIN, UNSTATED = PAL["violet"], PAL["sage"], PAL["mid"]

sp = pd.read_csv(RES / "ffa_species.tsv", sep="\t")
cv = pd.read_csv(RES / "coursen_values.tsv", sep="\t")
scan = pd.read_csv(RES / "feature_scan.tsv", sep="\t")

fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: fold changes across cohorts
ax = mm_axes(fig, 14, 64, 98, 42)
style_axes(ax)
species = [("FFA 20:1", "FFA(20:1)", "o", "20:1"), ("FFA 18:1", "FFA(18:1)", "s", "18:1"),
           ("FFA 16:0", "FFA(16:0)", "^", "16:0"), ("FFA 18:2", "FFA(18:2)", "D", "18:2")]
cols = [("dep", "PAH_vs_LowRisk", CROSS, "Michigan\nPAH vs\nlow-risk SSc"),
        ("dep", "PAH_vs_CathNoPAH", WITHIN, "Michigan\nPAH vs cath.\nwithout PAH"),
        ("JHSC", "proximate", WITHIN, "JHSC\nvenipuncture\nfor all"),
        ("JHPHP", "PAH vs no PH", WITHIN, "JHPHP\ncatheterization\nfor all"),
        ("PVDOMICS", "PAH vs no PH", UNSTATED, "PVDOMICS\nroute\nnot stated")]
offsets = np.linspace(-0.24, 0.24, len(species))
for i, (src, comp, col, _) in enumerate(cols):
    for (key, dep_name, mk, _), dx in zip(species, offsets):
        if src == "dep":
            v = sp[(sp.feature == dep_name) & (sp.contrast == comp)].fc.iloc[0]
        else:
            v = cv[(cv.metabolite == key) & (cv.cohort == src) & (cv.comparison == comp)].fc.iloc[0]
        ax.scatter([i + dx], [v], marker=mk, s=16, color=col, lw=0, zorder=3)
    if src != "dep":
        v = cv[(cv.metabolite == "N2,N2-dimethylguanosine") & (cv.cohort == src) & (cv.comparison == comp)].fc.iloc[0]
        ax.scatter([i + 0.40], [v], marker="*", s=30, facecolor="white", edgecolor=PAL["ink2"], lw=0.7, zorder=3)
ax.axhline(1, color=PAL["mid"], lw=0.6, ls="--", zorder=1)
ax.axvline(1.5, ymax=0.86, color=PAL["light"], lw=0.6, zorder=0)
ax.set_yscale("log", base=2)
ax.set_yticks([0.5, 1, 2, 4])
ax.set_yticklabels(["0.5", "1", "2", "4"])
ax.set_ylim(0.45, 3.4)
ax.set_xticks(range(len(cols)))
ax.set_xticklabels([c[3] for c in cols])
ax.set_xlim(-0.5, len(cols) - 0.45)
ax.set_ylabel("Fold change, PAH over comparator")
for key, dep_name, mk, lab in species:
    ax.scatter([], [], marker=mk, s=16, color=PAL["ink2"], lw=0, label=lab)
ax.scatter([], [], marker="*", s=30, facecolor="white", edgecolor=PAL["ink2"], lw=0.7,
           label="N$_2$,N$_2$-dimethylguanosine")
ax.legend(loc="upper right", ncol=5, columnspacing=0.8, bbox_to_anchor=(1.0, 1.04), handletextpad=0.1)
panel_letter(fig, ax, "A", dx_mm=-12)

# ---------------------------------------------------------------- B: published contrast vs within-arm contrast
ax = mm_axes(fig, 128, 64, 40, 42)
style_axes(ax)
pl = scan[scan.contrast == "PAH_vs_LowRisk"].set_index("feature")
pc = scan[scan.contrast == "PAH_vs_CathNoPAH"].set_index("feature")
both = pl.index.intersection(pc.index).sort_values()
hit = pl.loc[both, "q"] < 0.05
ax.axhline(0, color=PAL["mid"], lw=0.6, ls="--", zorder=1)
ax.axvline(0, color=PAL["mid"], lw=0.6, ls="--", zorder=1)
ax.scatter(pl.loc[both[~hit], "smd"], pc.loc[both[~hit], "smd"], s=4, color=PAL["mid2"], lw=0, zorder=2)
ax.scatter(pl.loc[both[hit], "smd"], pc.loc[both[hit], "smd"], s=9, color=CROSS, lw=0, zorder=3)
ax.set_xlim(-1.6, 1.6)
ax.set_ylim(-1.6, 1.6)
ax.set_xticks([-1, 0, 1])
ax.set_yticks([-1, 0, 1])
ax.set_xlabel("PAH vs low-risk SSc (SD)")
ax.set_ylabel("PAH vs catheterized\nwithout PAH (SD)")
panel_letter(fig, ax, "B", dx_mm=-13)

# ---------------------------------------------------------------- C: discoveries per contrast
ax = mm_axes(fig, 52, 12, 40, 36)
style_axes(ax)
bars = [("PAH_vs_LowRisk", "PAH vs low-risk SSc", CROSS),
        ("CathNoPAH_vs_LowRisk", "Catheterized without PAH\nvs low-risk SSc", CROSS),
        ("PAH_vs_CathNoPAH", "PAH vs catheterized\nwithout PAH", WITHIN),
        ("LowRisk_vs_Healthy", "Low-risk SSc vs healthy", WITHIN)]
for i, (key, lab, col) in enumerate(bars):
    d = scan[scan.contrast == key]
    yy = len(bars) - 1 - i
    n = int((d.q < 0.05).sum())
    ax.barh([yy], [n], color=col, height=0.62, zorder=2)
    ax.text(n + 0.8, yy, str(n), ha="left", va="center", fontsize=6)
ax.set_yticks(range(len(bars)))
ax.set_yticklabels([b[1] for b in bars][::-1])
ax.set_xlabel("Features at FDR < 5%")
ax.set_xlim(0, 36)
ax.set_xticks([0, 10, 20, 30])
panel_letter(fig, ax, "C", dx_mm=-44)

# ---------------------------------------------------------------- D: triglyceride species
ax = mm_axes(fig, 118, 12, 50, 36)
style_axes(ax)
tg_rows = [("CathNoPAH_vs_LowRisk", "Catheterized\nwithout PAH\nvs low-risk", CROSS),
           ("PAH_vs_CathNoPAH", "PAH vs\ncatheterized\nwithout PAH", WITHIN),
           ("LowRisk_vs_Healthy", "Low-risk\nSSc vs\nhealthy", WITHIN)]
rng = np.random.default_rng(11)
for i, (key, lab, col) in enumerate(tg_rows):
    v = scan[(scan.contrast == key) & (scan["class"] == "TG")].sort_values("feature").smd.values
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=4, color=col, lw=0, alpha=0.8, zorder=2)
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=PAL["ink"], lw=1.0, zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.6, ls="--", zorder=1)
ax.set_xticks(range(len(tg_rows)))
ax.set_xticklabels([r[1] for r in tg_rows])
ax.set_xlim(-0.6, len(tg_rows) - 0.4)
ax.set_ylabel("Triglyceride species,\nstandardized difference (SD)")
panel_letter(fig, ax, "D", dx_mm=-15)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", SITE / "fig2.png")
print("fig2 written")
