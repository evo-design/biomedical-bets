#!/usr/bin/env python3
"""Figure 2: the rise of ARHGAP36 with age in human muscle, its size after composition adjustment, and two
independent biopsy cohorts. Reads results/ only."""
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, REPO, RES, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

HI, LO = PAL["magenta"], PAL["ink2"]
fig = new_figure(height_mm=60)
rng = np.random.default_rng(2)


def symlog_y(ax, top):
    ax.set_yscale("symlog", linthresh=0.1, linscale=0.5)
    ax.set_ylim(-0.02, top)
    ticks = [t for t in [0, 0.1, 1, 10, 100] if t <= top]
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{t:g}" for t in ticks])
    ax.minorticks_off()


# ---- A: GTEx TPM by age decade
d = pd.read_csv(RES / "gtex_arhgap36_by_sample.tsv", sep="\t")
dec = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]
ax = mm_axes(fig, 10, 13, 30, 42)
style_axes(ax)
for i, a in enumerate(dec):
    v = d.ARHGAP36[d.AGE == a].values
    ax.plot(i + rng.uniform(-0.28, 0.28, len(v)), v, "o", ms=1.0, color=PAL["violet_mid"], mec="none", alpha=0.7)
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    ax.plot([i - 0.32, i + 0.32], [med, med], color=HI, lw=1.2)
    ax.plot([i, i], [q1, q3], color=PAL["ink2"], lw=0.6)
symlog_y(ax, max(120, 1.3 * d.ARHGAP36[d.AGE.isin(dec)].max()))   # cover every donor (at least 120 TPM)
ax.set_xticks(range(len(dec)))
ax.set_xticklabels([a.split("-")[0] + "s" for a in dec])
ax.set_xlim(-0.6, len(dec) - 0.4)
ax.set_xlabel("Donor age")
ax.set_ylabel(f"GTEx muscle {gene('ARHGAP36')} (TPM)")
panel_letter(fig, ax, "A", dx_mm=-9)

# ---- B: forest of age fold changes under adjustment
gm = pd.read_csv(RES / "gtex_models.tsv", sep="\t")
gm = gm[gm.gene == "ARHGAP36"].set_index("model")
ROWS = [("base", "Base model"), ("plus_denerv", "+ denervation score"), ("plus_fap", "+ fibro-adipogenic score"),
        ("plus_endo", "+ endothelial score"), ("plus_immune", "+ immune score"), ("plus_parench", "+ myofiber score"),
        ("all_scores", "+ all five scores"), ("hardy_categorical_all_scores", "+ all five, full Hardy scale"),
        ("plus_MYH7_MYH2_all_scores", "+ all five, fiber type"), ("plus_MYH3_MYH8", "+ MYH3 and MYH8"),
        ("men", "Men only"), ("women", "Women only"), ("fast_deaths_only", "Fast deaths only")]
ax = mm_axes(fig, 75, 13, 26, 42)
style_axes(ax)
y = np.arange(len(ROWS))[::-1]
for yi, (k, lab) in zip(y, ROWS):
    r = gm.loc[k]
    c = HI if k in ("base", "all_scores") else LO
    ax.plot([r.fc_lo, r.fc_hi], [yi, yi], color=c, lw=0.8)
    ax.plot(r.fc_75v25, yi, "o", ms=2.8, color=c, mec="none")
ax.axvline(1, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_xscale("log")
ax.set_xticks([1, 2, 4])
ax.set_xticklabels(["1", "2", "4"])
ax.minorticks_off()
ax.set_xlim(0.85, 7)
ax.set_yticks(y)
ax.set_yticklabels([lab.replace("MYH3", gene("MYH3")).replace("MYH8", gene("MYH8")) for _, lab in ROWS])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(ROWS) - 0.4)
ax.set_xlabel("Fold change, age 75 vs 25")
panel_letter(fig, ax, "B", dx_mm=-36)

# ---- C: GSE167186 groups
s = pd.read_csv(RES / "gse167186_samples.tsv", sep="\t", index_col=0)
groups = [("Young Healthy", "Young"), ("Old Healthy", "Old"), ("Sarcopenia", "Sarcopenic")]
ax = mm_axes(fig, 114, 13, 24, 42)
style_axes(ax)
for i, (g, lab) in enumerate(groups):
    v = s.cpm[s.group == g].values
    ax.plot(i + rng.uniform(-0.22, 0.22, len(v)), v, "o", ms=1.8, color=PAL["violet_mid"], mec="none")
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=HI, lw=1.2)
symlog_y(ax, 30)
ax.set_xticks(range(3))
ax.set_xticklabels([lab for _, lab in groups], rotation=35, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Biopsy cohort 1 (CPM)")
panel_letter(fig, ax, "C", dx_mm=-9)

# ---- D: GESTALT CPM against age
g = pd.read_csv(RES / "gestalt_samples.tsv", sep="\t", index_col=0)
ax = mm_axes(fig, 150, 13, 21, 42)
style_axes(ax)
ax.plot(g.age, g.cpm, "o", ms=2.0, color=PAL["violet_mid"], mec="none")
ax.set_xlabel("Age (years)")
ax.set_ylabel("Healthy-aging cohort (CPM)")
ax.set_xticks([20, 50, 80])
ax.set_xlim(18, 87)
symlog_y(ax, 10)
panel_letter(fig, ax, "D", dx_mm=-9)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
