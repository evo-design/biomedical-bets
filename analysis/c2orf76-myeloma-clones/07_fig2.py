"""Figure 2: maturation, residual normal cells, marker value and protein.

    python 07_fig2.py

Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and site/assets/figures/<slug>/fig2.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
SLUG = HERE.name
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / SLUG / "fig2.png"
N = json.load(open(HERE / "numbers.json"))
COH = ["GSE193531", "GSE232988", "GSE293872"]
marks = {"GSE193531": "o", "GSE232988": "s", "GSE293872": "D"}
C_CLONE = PAL["magenta"]
rng = np.random.default_rng(2)

fig = new_figure(height_mm=110)

# ------------------------------------------------------------------ A: sorted bulk, normal maturation vs clones
axA = mm_axes(fig, 14, 64, 80, 40)
style_axes(axA)
s = pd.read_csv(RES / "gse175384_samples.tsv", sep="\t")
groups = [("HA_CD39posCD19posCD81posCD56neg_PCs", "1", PAL["mid2"]), ("HA_CD39negCD19posCD81posCD56neg_PCs", "2", PAL["mid2"]),
          ("HA_CD39negCD19negCD81posCD56neg_PCs", "3", PAL["mid"]), ("HA_CD39negCD19negCD81negCD56neg_PCs", "4", PAL["ink2"]),
          ("HA_CD39negCD19negCD81negCD56pos_PCs", "5", PAL["ink2"]), ("PB", "PB", PAL["mid2"]),
          ("MGUS_CPP", "MGUS", C_CLONE), ("MM_CPP", "MM", C_CLONE), ("AL_CPP", "AL", PAL["sage"])]
for i, (gname, lab, col) in enumerate(groups):
    v = s[s.group.str.startswith("HA_Plasmablasts")] if gname == "PB" else s[s.group == gname]
    y = 1000 * v.c2orf76_hk.to_numpy()
    x = i + rng.uniform(-0.18, 0.18, len(y))
    axA.scatter(x, y, s=5, color=col, lw=0, zorder=3)
    axA.plot([i - 0.3, i + 0.3], [np.median(y)] * 2, color=INK, lw=0.8, zorder=4)
axA.set_xticks(range(len(groups)))
axA.set_xticklabels([g[1] for g in groups])
axA.set_xlim(-0.6, len(groups) - 0.4)
axA.set_ylim(0, 29)
axA.set_ylabel(f"{gene('C2orf76')} per 1,000\nhousekeeping counts")
axA.text(2.0, -0.22, "normal marrow plasma cells by maturation stage", transform=axA.get_xaxis_transform(), ha="center", va="top")
axA.text(7.0, -0.22, "clonal plasma cells", transform=axA.get_xaxis_transform(), ha="center", va="top")
axA.plot([-0.3, 4.3], [-0.19, -0.19], color=INK, lw=0.5, transform=axA.get_xaxis_transform(), clip_on=False)
axA.plot([5.7, 8.3], [-0.19, -0.19], color=INK, lw=0.5, transform=axA.get_xaxis_transform(), clip_on=False)
panel_letter(fig, axA, "A", dx_mm=-12)

# ------------------------------------------------------------------ B: maturation-adjusted and stratified rate ratios
axB = mm_axes(fig, 128, 64, 40, 40)
style_axes(axB)
rows = []
for c in COH:
    for m in ["unadjusted", "adjusted"]:
        d = N["glm"][f"{c}_{m}"]
        rows.append((f"{c}, {m}", d["rr"], d["lo"], d["hi"], C_CLONE if m == "adjusted" else PAL["magenta_light"], marks[c]))
sp = N["strata_pooled"]
rows.append(("marker-negative cells", sp["marker_negative"]["rr"], sp["marker_negative"]["lo"], sp["marker_negative"]["hi"], PAL["violet"], "o"))
rows.append(("marker-positive cells", sp["marker_positive"]["rr"], sp["marker_positive"]["lo"], sp["marker_positive"]["hi"], PAL["violet"], "o"))
rows.append(("normal cells only,\nnegative / positive", sp["normal_only_negative_vs_positive"]["rr"],
             sp["normal_only_negative_vs_positive"]["lo"], sp["normal_only_negative_vs_positive"]["hi"], PAL["mid"], "o"))
for i, (lab, rr, lo, hi, col, mk) in enumerate(rows):
    axB.plot([lo, hi], [i, i], color=col, lw=0.8)
    axB.plot(rr, i, marker=mk, color=col, ms=2.8, mec="none")
axB.axvline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
axB.set_xscale("log")
axB.set_xlim(0.5, 6)
axB.set_xticks([0.5, 1, 2, 4])
axB.set_xticklabels(["0.5", "1", "2", "4"])
axB.set_xticks([], minor=True)
axB.set_yticks(range(len(rows)))
axB.set_yticklabels([r[0] for r in rows], fontsize=6)
axB.set_ylim(len(rows) - 0.5, -0.5)
axB.set_xlabel("Rate ratio")
panel_letter(fig, axB, "B", dx_mm=-36)

# ------------------------------------------------------------------ C: patients' normal plasma cells vs healthy marrows
axC = mm_axes(fig, 14, 10, 30, 32)
style_axes(axC)
nv = pd.read_csv(RES / "normal_vs_healthy.tsv", sep="\t")
xpos = {("GSE193531", "healthy"): 0, ("GSE193531", "patient"): 0.9, ("GSE232988", "healthy"): 2.1,
        ("GSE232988", "patient"): 3.0, ("GSE293872", "healthy"): 4.2, ("GSE293872", "patient"): 5.1}
ymaxC = 2 * np.ceil(1000 * nv.ratio.max() / 2 + 0.5)   # headroom above the largest value
for (c, grp), x0 in xpos.items():
    v = 1000 * nv[(nv.cohort == c) & (nv.group == grp)].ratio.to_numpy()
    col = PAL["mid"] if grp == "healthy" else PAL["blue"]
    axC.scatter(x0 + rng.uniform(-0.15, 0.15, len(v)), v, s=4, color=col, lw=0, zorder=3)
    axC.plot([x0 - 0.27, x0 + 0.27], [np.median(v)] * 2, color=INK, lw=0.8, zorder=4)
axC.set_xticks(list(xpos.values()))
axC.set_xticklabels(["healthy", "patient"] * 3, rotation=45, ha="right", rotation_mode="anchor", fontsize=5.5)
axC.set_xlim(-0.45, 5.55)
axC.set_ylim(0, ymaxC)
axC.set_ylabel(f"{gene('C2orf76')} per 1,000\nhousekeeping UMIs")
for x0, c in [(0.45, "GSE193531"), (2.55, "GSE232988"), (4.65, "GSE293872")]:
    axC.text(x0, ymaxC * 1.02, c, ha="center", va="bottom", fontsize=5)
panel_letter(fig, axC, "C", dx_mm=-12)

# ------------------------------------------------------------------ D: marker value, single cells and pools of 20
axD = mm_axes(fig, 72, 10, 44, 32)
style_axes(axD)
au = pd.concat([pd.read_csv(RES / f"{c}_auc.tsv", sep="\t") for c in COH])
items = [("C2orf76", "auc", "single cells"), ("C2orf76", "pool20", "pools of 20"), ("CD27", "auc", "single cells"),
         ("CD27", "pool20", "pools of 20"), ("CD19", "auc", "single cells"), ("CD19", "pool20", "pools of 20")]
for i, (gname, kind, lab) in enumerate(items):
    col = C_CLONE if gname == "C2orf76" else PAL["blue"]
    for c in COH:
        d = au[au.cohort == c]
        if len(d) == 0:
            continue
        axD.plot(d[f"{kind}_{gname}"].median(), i, marker=marks[c], color=col, ms=2.8, mec="none",
                 alpha=1.0 if kind == "pool20" else 0.6)
axD.axvline(0.5, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
axD.set_xlim(-0.03, 1.03)
axD.set_xticks([0, 0.25, 0.5, 0.75, 1])
axD.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
axD.set_yticks(range(len(items)))
axD.set_yticklabels([f"{gene(g)}, {lab}" for g, _, lab in items], fontsize=6)
axD.set_ylim(len(items) - 0.5, -0.5)
axD.set_xlabel("AUC, clonal above normal")
panel_letter(fig, axD, "D", dx_mm=-27)

# ------------------------------------------------------------------ E: protein detection by stage
axE = mm_axes(fig, 134, 10, 26, 32)
style_axes(axE)
st = ["MGUS", "SMM", "NDMM"]
ends = []
for gname, col in [("C2orf76", C_CLONE), ("CD27", PAL["blue"]), ("CD19", PAL["dusty"]), ("KIT", PAL["violet"])]:
    p = N["protein"][gname]
    y = [p["det_mgus_pct"], p["det_smm_pct"], p["det_ndmm_pct"]]
    axE.plot(range(3), y, color=col, lw=0.8, marker="o", ms=2.2, mec="none")
    ends.append((y[-1], gname, col))
# spread the end labels so that they do not overlap (at least 7 points apart)
ends.sort()
ly = [ends[0][0]]
for v, _, _ in ends[1:]:
    ly.append(max(v, ly[-1] + 7))
for (v, gname, col), yl in zip(ends, ly):
    axE.text(2.2, yl, gname, va="center", ha="left", fontsize=6)  # proteins, set in roman
    # a leader line in the series color joins each label to its end point, since spreading can move labels
    axE.plot([2.04, 2.18], [v, yl], color=col, lw=0.5, clip_on=False)
axE.set_xticks(range(3))
axE.set_xticklabels(["MGUS", "SMM", "MM"])
axE.set_xlim(-0.3, 2.2)
axE.set_ylim(-3, 105)
axE.set_ylabel("Samples with protein detected (%)")
panel_letter(fig, axE, "E", dx_mm=-12)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
