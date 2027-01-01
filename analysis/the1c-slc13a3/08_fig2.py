#!/usr/bin/env python3
"""Figure 2 for the1c-slc13a3. Reads results/ tables and numbers.json; writes figures/fig2.{pdf,png} and the site PNG.

A  GTEx skin: junction reads expected if skin melanocytes used the THE1C exon at the melanoma rate per MLANA
   (primary test) or PMEL reference-junction read, and reads observed (log scale).
B  Cultured normal melanocytes and melanoma runs in SRA with the same melanocyte-gene depth (>= 20 reads on the
   reference MLANA or PMEL junction): share detected (>= 2 reads) and positive (>= 5 reads, share >= 0.05), 95%
   intervals from resampling whole studies (runs cluster within studies).
C  The same runs: junction reads against MLANA reference-junction reads.
D  Junction reads per run (per lesion for SRP106011) in named sets of normal cells and tissues, binned (0, 1, 2-4,
   >= 5 reads)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import *  # noqa: E402,F401,F403

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = str(HERE / "figures" / "fig2")
SITE = REPO / "site" / "assets" / "figures" / "the1c-slc13a3" / "fig2.png"
NUM = json.load(open(HERE / "numbers.json"))
K, S = NUM["skin_test"], NUM["sra"]

C_MEL, C_MC, C_SKIN, C_OBS = PAL["blue"], PAL["violet"], PAL["peach"], PAL["ink2"]

fig = new_figure(height_mm=58)

# ------------------------------------------------------------------ A: skin test
axA = mm_axes(fig, 12, 11, 24, 40)
style_axes(axA)
vals = [K["MLANA"]["expected"], K["PMEL"]["expected"], K["MLANA"]["observed"]]
cols = [C_SKIN, C_SKIN, C_OBS]
axA.bar([0, 1, 2], vals, width=0.65, color=cols, lw=0)
for x, v in zip([0, 1, 2], vals):
    axA.text(x, v * 1.25, f"{v:,.0f}", ha="center", va="bottom", fontsize=6)
axA.set_yscale("log")
axA.set_ylim(0.5, 3000)
axA.set_xticks([0, 1, 2])
axA.set_xticklabels([f"{gene('MLANA')}\nscaled", f"{gene('PMEL')}\nscaled", "Observed"], fontsize=6)
axA.set_ylabel("Junction reads, GTEx skin")
panel_letter(fig, axA, "A", dx_mm=-10, dy_mm=1)

# ------------------------------------------------------------------ B: matched lineage comparison
axB = mm_axes(fig, 50, 11, 24, 40)
style_axes(axB)
groups = [("Cultured\nmelanocytes", S["melanocyte_informative"], C_MC), ("Melanoma", S["melanoma_informative"], C_MEL)]
w = 0.36
for i, (lab, d, col) in enumerate(groups):
    for j, (key, ci, alpha) in enumerate([("pct_detected", "det_ci_study", 0.4), ("pct_positive", "pos_ci_study", 1.0)]):
        x = i + (j - 0.5) * w
        v = d[key]
        axB.bar(x, v, width=w * 0.92, color=col, alpha=alpha, lw=0)
        axB.errorbar(x, v, yerr=[[v - d[ci][0]], [d[ci][1] - v]], fmt="none", ecolor=INK, elinewidth=0.5,
                     capsize=1.2, capthick=0.5)
    axB.text(i, max(d["det_ci_study"][1], d["pos_ci_study"][1]) + 1.0, f"n = {d['n']:,}", ha="center", va="bottom",
             fontsize=6)
axB.set_xticks([0, 1])
axB.set_xticklabels([g[0] for g in groups], fontsize=6)
axB.set_ylabel("Runs (%)")
axB.set_ylim(0, 25)
axB.set_yticks([0, 5, 10, 15, 20, 25])
axB.legend(handles=[Patch(color=PAL["mid"], alpha=0.4, lw=0, label="≥2 reads"),
                    Patch(color=PAL["ink2"], lw=0, label="Positive")],
           loc="upper left", fontsize=5.5, handletextpad=0.3, borderaxespad=0)
panel_letter(fig, axB, "B", dx_mm=-10, dy_mm=1)

# ------------------------------------------------------------------ C: junction vs MLANA reads
axC = mm_axes(fig, 88, 11, 27, 40)
style_axes(axC)
lr = pd.read_csv(RES / "sra_lineage_runs.tsv", sep="\t")
lr = lr[lr.informative]
rng = np.random.default_rng(11)
for sub, col, lab, ms in [(lr[lr.is_melanoma], PAL["blue_light"], "Melanoma", 3),
                          (lr[lr.is_melanocyte], C_MC, "Cultured melanocytes", 6)]:
    jx = np.exp(rng.uniform(-0.12, 0.12, len(sub)))
    jy = np.exp(rng.uniform(-0.12, 0.12, len(sub)))
    axC.scatter((sub.MLANA_reads + 1) * jx, (sub.reads + 1) * jy, s=ms, color=col, lw=0, alpha=0.8, label=lab,
                rasterized=True)
axC.set_xscale("log")
axC.set_yscale("log")
axC.set_xlim(0.7, 3e5)
axC.set_ylim(0.7, 2e4)
axC.set_xlabel(f"{gene('MLANA')} reads + 1")
axC.set_ylabel("Junction reads + 1")
axC.legend(loc="upper left", fontsize=5.5, handletextpad=0.1, borderaxespad=0, markerscale=1.5)
panel_letter(fig, axC, "C", dx_mm=-10, dy_mm=1)

# ------------------------------------------------------------------ D: named sets, binned reads
axD = mm_axes(fig, 143, 11, 17, 40)
style_axes(axD)
nm = pd.read_csv(RES / "sra_named.tsv", sep="\t").set_index("set")
# The retina study's SRA treatment labels disagree with the paper's design (two treated and two control cultures), so
# its four runs are shown as one group, without a treatment split.
nm.loc["retina_all"] = nm.loc[["retina_PRPF31_knockdown", "retina_control"],
                              ["n", "bin0", "bin1", "bin2_4", "bin5"]].sum()
sets = [("Adult melanocytes", "ENCODE_adult_melanocytes"),
        ("Child melanocytes", "ENCODE_child_melanocytes"),
        ("Newborn melanocytes", "NCI_melanocyte_cultures"),
        ("Common nevi", "SRP106011_nevus_lesions"),            # lesions: reads summed over each lesion's runs
        ("Melanomas, same study", "SRP106011_primary_melanoma_lesions"),
        ("Myeloid-labeled", "myeloid_labelled"),
        ("Retina cultures", "retina_all")]
bins = [("bin0", PAL["light"], "0"), ("bin1", PAL["lavender"], "1"), ("bin2_4", PAL["violet_mid"], "2–4"),
        ("bin5", PAL["violet"], "≥5")]
for i, (lab, key) in enumerate(sets):
    r = nm.loc[key]
    y = len(sets) - 1 - i
    left = 0.0
    for b, col, _ in bins:
        f = 100 * r[b] / r["n"]
        axD.barh(y, f, left=left, height=0.7, color=col, lw=0)
        left += f
    axD.text(101.5, y, f"{int(r['n']):,}", va="center", ha="left", fontsize=6)
axD.set_yticks(range(len(sets)))
axD.set_yticklabels([s[0] for s in sets][::-1], fontsize=6)
axD.tick_params(axis="y", length=0)
axD.set_xlim(0, 100)
axD.set_xticks([0, 50, 100])
axD.set_xlabel("Runs or lesions (%)")
axD.legend(handles=[Patch(color=col, lw=0, label=lab) for b, col, lab in bins], loc="lower center",
           bbox_to_anchor=(0.45, 1.0), ncol=4, fontsize=5.5, handletextpad=0.2, columnspacing=0.6,
           borderaxespad=0.2, title="Junction reads", title_fontsize=5.5, handlelength=0.8)
panel_letter(fig, axD, "D", dx_mm=-25, dy_mm=1)

audit_text(fig)
save(fig, OUT)
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(OUT + ".png", SITE)
print("wrote", OUT)
