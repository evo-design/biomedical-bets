"""Figure 2: what else moves with the splice allele. Sugar acids fall, their sugars and the sugar alcohols do not,
and gluconate is the only metabolite among the Open Targets credible sets that contain the allele.

Reads results/ only. Writes figures/fig2.{pdf,png} and site/assets/figures/adh1a-gluconate/fig2.png.
"""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, RES, SITE  # noqa: E402
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

meta = pd.read_csv(RES / "profile_meta.tsv", sep="\t").set_index("key")
prof = json.load(open(RES / "profile_summary.json"))
ot = json.load(open(RES / "ot_summary.json"))

fig = new_figure(height_mm=62)

# ------------------------------------------------------------------ A: combined blood and urine z, by class
groups = [("Sugar acids", ["gulonate", "mannonate", "arabonate/xylonate", "ribonate", "lyxonate", "erythronate",
                           "threonate", "galactonate"], PAL["magenta"]),
          ("Sugars", ["glucose", "mannose", "xylose", "arabinose"], PAL["blue"]),
          ("Sugar alcohols", ["mannitol/sorbitol", "arabitol/xylitol", "ribitol", "erythritol", "threitol"], PAL["sage"])]
axA = mm_axes(fig, 30, 9, 44, 46)
style_axes(axA)
y, ticks, labs = 0, [], []
XMIN = -8
axA.scatter([XMIN + 0.15], [y], s=22, marker="<", color=PAL["violet"], lw=0, clip_on=False, zorder=4)
axA.text(XMIN + 0.7, y, f"z = {meta.loc['gluconate', 'blood_urine_z']:.1f}".replace("-", "\u2212"), ha="left",
         va="center", fontsize=5.5)
ticks.append(y)
labs.append("Gluconate")
y += 1.6
for name, keys, col in groups:
    for k in keys:
        z = meta.loc[k, "blood_urine_z"]
        axA.plot([0, z], [y, y], color=col, lw=1.0)
        axA.scatter([z], [y], s=12, color=col, lw=0, zorder=3)
        ticks.append(y)
        labs.append(k[0].upper() + k[1:])
        y += 1
    y += 0.6
for v in (-3, 3):
    axA.axvline(v, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0)
axA.axvline(0, color=INK, lw=0.5)
axA.set_xlim(XMIN, 4)
axA.set_ylim(y - 0.4, -0.8)
axA.set_yticks(ticks)
axA.set_yticklabels(labs, fontsize=6)
axA.tick_params(axis="y", length=0)
axA.set_xlabel("Combined z, blood and urine")
panel_letter(fig, axA, "A", dx_mm=-27)

# ------------------------------------------------------------------ B: CLSA effects with 95% intervals
keys = ["gluconate", "mannitol/sorbitol", "arabitol/xylitol", "ribitol", "erythritol"]
axB = mm_axes(fig, 116, 30, 50, 25)
style_axes(axB)
for i, k in enumerate(keys):
    b, lo, hi = prof["clsa_ci"][k]
    col = PAL["violet"] if k == "gluconate" else PAL["sage"]
    axB.plot([lo, hi], [i, i], color=col, lw=1.0)
    axB.scatter([b], [i], s=12, color=col, lw=0, zorder=3)
axB.axvline(0, color=INK, lw=0.5)
axB.axvline(0.2, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
axB.set_yticks(range(len(keys)))
axB.set_yticklabels([k[0].upper() + k[1:] for k in keys], fontsize=6)
axB.set_ylim(len(keys) - 0.5, -0.5)
axB.set_xlim(-1.25, 0.35)
axB.set_xticks([-1, -0.5, 0])
axB.tick_params(axis="y", length=0)
axB.set_xlabel("CLSA effect (SD per allele)")
panel_letter(fig, axB, "B", dx_mm=-27)

# ------------------------------------------------------------------ C: Open Targets credible sets with the allele
cls = ot["splice_by_class"]
order = ["Gluconate", "Other metabolites", "ADH1A protein", "ADH1A splicing (liver)", "Vitamin D"]
vals = [cls.get("gluconate", 0), cls.get("other", 0), cls.get("ADH1A protein", 0),
        cls.get("ADH1A splicing (liver)", 0), cls.get("vitamin D", 0)]
cols = [PAL["violet"], PAL["mid"], PAL["blue"], PAL["blue"], PAL["wheat"]]
axC = mm_axes(fig, 102, 9, 64, 11)
style_axes(axC)
left = 0
for lab, v, c in zip(order, vals, cols):
    if v == 0:
        continue
    axC.barh([0], [v], left=left, color=c, edgecolor="white", lw=0.6, height=0.7)
    axC.text(left + v / 2, 0, str(v), ha="center", va="center", fontsize=6)
    left += v
axC.set_xlim(0, left)
axC.set_ylim(-0.6, 1.9)
axC.set_yticks([])
axC.spines["left"].set_visible(False)
axC.set_xlabel("Credible sets containing rs28364331 (Open Targets)")
x = 0
for lab, v in zip(order, vals):
    if v == 0:
        continue
    if lab == "ADH1A protein":
        axC.text(x, 0.5, "ADH1A protein and splicing", ha="left", va="bottom", fontsize=5.5)
    elif lab == "Vitamin D":
        axC.text(x + v - 0.2, 0.5, lab, ha="right", va="bottom", fontsize=5.5)
    elif lab != "ADH1A splicing (liver)":
        axC.text(x + v / 2 if lab != "Gluconate" else x + 0.2, 0.5, lab, ha="center" if lab != "Gluconate" else "left", va="bottom", fontsize=5.5)
    x += v
panel_letter(fig, axC, "C", dx_mm=-13, dy_mm=3)

audit_text(fig)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote fig2")
