#!/usr/bin/env python3
"""Figure 1: ARHGAP36 is a fetal skeletal muscle gene that returns in aging human muscle but is absent from aging mouse
limb muscle. Reads results/ only."""
import shutil
import sys

import numpy as np
import pandas as pd

from common import FIG, REPO, RES, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

HI, LO, ALT = PAL["magenta"], PAL["mid"], PAL["blue"]
fig = new_figure(height_mm=64)

# ---- A: fetal atlas, top 10 cell types for ARHGAP36
fc = pd.read_csv(RES / "fetal_celltypes.tsv", sep="\t", index_col=0)
top = fc["ARHGAP36"].sort_values(ascending=False, kind="mergesort").head(8)


def label(ct):
    organ, cell = ct.split("-", 1)
    cell = cell.replace("_", "/").replace(" positive cells", "+ cells")
    return f"{cell[0].upper() + cell[1:]} ({organ.lower()})"


ax = mm_axes(fig, 37, 12, 21, 46)
style_axes(ax)
y = np.arange(len(top))[::-1]
ax.barh(y, top.values, color=[HI if c == "Muscle-Skeletal muscle cells" else LO for c in top.index], height=0.7, lw=0)
ax.set_yticks(y)
ax.set_yticklabels([label(c) for c in top.index])
ax.tick_params(axis="y", length=0)
ax.set_xlabel(f"Fetal {gene('ARHGAP36')} (CPM)")
ax.set_xlim(0, 400)
ax.set_xticks([0, 200, 400])
ax.set_ylim(-0.6, len(top) - 0.4)
panel_letter(fig, ax, "A", dx_mm=-36)

# ---- B: adult age fold change of ARHGAP36 and four fetal muscle genes (GTEx)
gm = pd.read_csv(RES / "gtex_models.tsv", sep="\t")
gm = gm[gm.model == "base"].set_index("gene").loc[["ARHGAP36", "MYH8", "MYH3", "CHRNG", "MYOG"]]
ax = mm_axes(fig, 75, 12, 22, 46)
style_axes(ax)
y = np.arange(len(gm))[::-1]
for yi, (g, r) in zip(y, gm.iterrows()):
    c = HI if g == "ARHGAP36" else PAL["ink2"]
    ax.plot([r.fc_lo, r.fc_hi], [yi, yi], color=c, lw=0.8)
    ax.plot(r.fc_75v25, yi, "o", ms=3.5, color=c, mec="none")
ax.axvline(1, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_xscale("log")
ax.set_xticks([1, 2, 4])
ax.set_xticklabels(["1", "2", "4"])
ax.minorticks_off()
ax.set_xlim(0.8, 5.5)
ax.set_yticks(y)
ax.set_yticklabels([gene(g) for g in gm.index])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(gm) - 0.4)
ax.set_xlabel("Adult muscle, age 75 vs 25\n(fold change)")
panel_letter(fig, ax, "B", dx_mm=-12)

# ---- C: mouse limb muscle, Arhgap36 and Myh3 by age
s = pd.read_csv(RES / "tms_limb_muscle_samples.tsv", sep="\t", index_col=0)
ax = mm_axes(fig, 110, 12, 24, 46)
style_axes(ax)
rng = np.random.default_rng(1)
for gname, col, dx in [("Myh3", ALT, 0.6), ("Arhgap36", HI, -0.6)]:
    jit = rng.uniform(-0.45, 0.45, len(s))
    ax.plot(s.age_months + dx + jit, s[gname], "o", ms=1.8, color=col, mec="none", alpha=0.85,
            label=gene(gname))
    med = s.groupby("age_months")[gname].median()
    for a, m in med.items():
        ax.plot([a + dx - 0.9, a + dx + 0.9], [m, m], "-", color=col, lw=1.0)
ax.set_yscale("symlog", linthresh=0.1, linscale=0.5)
top_c = max(30, 1.4 * s[["Myh3", "Arhgap36"]].values.max())   # cover every sample (at least 30 CPM)
ax.set_ylim(-0.02, top_c)
ticks_c = [t for t in [0, 0.1, 1, 10, 100, 1000] if t <= top_c]
ax.set_yticks(ticks_c)
ax.set_yticklabels([f"{t:g}" for t in ticks_c])
ax.minorticks_off()
ax.set_xticks([1, 9, 18, 27])
ax.set_xlim(-1, 29)
ax.set_xlabel("Mouse age (months)")
ax.set_ylabel("Limb muscle (CPM)")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.04), ncol=2, columnspacing=0.8, handletextpad=0.1)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---- D: Arhgap36 across mouse organs
o = pd.read_csv(RES / "tms_organs.tsv", sep="\t")
o = o.sort_values("median_cpm", ascending=False, kind="mergesort")
NAMES = {"Brain": "Brain", "Bone": "Bone", "SCAT": "Subcutaneous fat", "Skin": "Skin", "MAT": "Mesenteric fat",
         "Lung": "Lung", "Marrow": "Bone marrow", "Heart": "Heart", "Kidney": "Kidney", "GAT": "Gonadal fat",
         "Liver": "Liver", "Spleen": "Spleen", "BAT": "Brown fat", "Limb_Muscle": "Limb muscle", "Pancreas": "Pancreas",
         "Small_Intestine": "Small intestine", "WBC": "White blood cells"}
ax = mm_axes(fig, 156, 12, 14, 46)
style_axes(ax)
y = np.arange(len(o))[::-1]
for yi, (x, m) in zip(y, zip(o.organ, o.median_cpm)):
    c = HI if x == "Limb_Muscle" else PAL["ink2"]
    ax.plot([0, m], [yi, yi], "-", color=PAL["light"], lw=0.8, zorder=1)
    ax.plot(m, yi, "o", ms=3 if x == "Limb_Muscle" else 2.2, color=c, mec="none", zorder=2, clip_on=False)
ax.set_xscale("symlog", linthresh=0.1, linscale=0.5)
ax.set_xlim(-0.03, 12)
ax.set_xticks([0, 1, 10])
ax.set_xticklabels(["0", "1", "10"])
ax.minorticks_off()
ax.set_yticks(y)
ax.set_yticklabels([NAMES[x] for x in o.organ])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(o) - 0.4)
ax.set_xlabel(f"{gene('Arhgap36')}\n(CPM)")
panel_letter(fig, ax, "D", dx_mm=-22)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
