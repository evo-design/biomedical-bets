#!/usr/bin/env python3
"""Figure 2: under the paper's per-sample rule almost no tumour is positive, although the same rule finds EGFRvIII in
glioblastoma; paired samples show no tumour excess; three junctions encode the peptide.
Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import polars as pl
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

from gnas import HERE, REPO, RES, SLUG  # noqa: E402

NB = json.load(open(HERE / "numbers.json"))
rd = lambda n: pl.read_csv(RES / n, separator="\t")
NORM, TUM, CTRL, GREY = PAL["blue"], PAL["magenta"], PAL["violet"], PAL["mid"]

fig = new_figure(height_mm=66)

# ---------------- A: the paper's 12 TCGA cohorts and its purity-filtered gliomas ----------------
ax = mm_axes(fig, 22, 11, 26, 50)
style_axes(ax)
k = rd("kwok12_per_cohort.tsv")
order = [s for s in sorted(k["study"].to_list()) if s != "Glioma_purity60"] + ["Glioma_purity60"]
lab = {"Glioma_purity60": "Glioma, purity \u2265 0.6"}
y = np.arange(len(order))[::-1]
for yi, st in zip(y, order):
    r = k.filter(pl.col("study") == st).row(0, named=True)
    ax.barh(yi + 0.18, 100 * r["frac_nj_ge10"], height=0.34, color=GREY, lw=0)
    ax.barh(yi - 0.18, 100 * r["frac_kwok"], height=0.34, color=TUM, lw=0)
ax.axvline(10, color=INK, lw=0.5, ls=(0, (3, 2)))
ax.set_yticks(y)
ax.set_yticklabels([lab.get(s, s) for s in order])
ax.set_ylim(-0.7, len(order) - 0.3)
ax.set_xlim(0, 12)
ax.set_xticks([0, 5, 10])
ax.set_xlabel("Tumor libraries (%)")
ax.tick_params(axis="y", length=0)
ax.legend(handles=[Patch(color=GREY, lw=0, label="\u2265 10 NJ reads"), Patch(color=TUM, lw=0, label="Rule-positive")],
          loc="lower left", bbox_to_anchor=(0.14, 0.25), fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-20)

# ---------------- B: EGFRvIII positive control against the GNAS NJ, same rule ----------------
ax = mm_axes(fig, 62, 11, 28, 50)
style_axes(ax)
ec = rd("egfrviii_control.tsv")
groups = [("TCGA_GBM_primary", "GBM"), ("TCGA_LGG_primary", "LGG"), ("TCGA_primary_not_glioma", "Other\ntumors"),
          ("GTEx_gtex_rule", "GTEx")]
for j, (jn, col, dx) in enumerate((("EGFRvIII", CTRL, -0.15), ("GNAS_NJ", TUM, 0.15))):
    for i, (st, _) in enumerate(groups):
        r = ec.filter((pl.col("junction") == jn) & (pl.col("set") == st)).row(0, named=True)
        v, lo, hi = 100 * r["frac"], 100 * r["lo95"], 100 * r["hi95"]
        ax.plot([i + dx] * 2, [lo, hi], color=col, lw=0.8, zorder=2)
        ax.plot(i + dx, v, "o", ms=3.2, color=col, mec="none", zorder=3,
                label=("EGFRvIII" if jn == "EGFRvIII" else "GNAS NJ") if i == 0 else None)
ax.axhline(10, color=INK, lw=0.5, ls=(0, (3, 2)))
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[1] for g in groups])
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(-0.8, 25)
ax.set_ylabel("Rule-positive libraries (%)")
h, l = ax.get_legend_handles_labels()
ax.legend(h, ["EGFRvIII", gene("GNAS") + " NJ"], loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------- C: paired tumour / adjacent normal tests ----------------
ax = mm_axes(fig, 103, 11, 26, 50)
style_axes(ax)
ob = rd("paired_observed.tsv").sort("study", descending=True)
sp = rd("paired_spike2x.tsv")
yy = np.arange(ob.height)
for i, st in enumerate(ob["study"].to_list()):
    qo = ob.filter(pl.col("study") == st)["q"][0]
    qs = sp.filter(pl.col("study") == st)["q"][0]
    ax.plot([-np.log10(qo), -np.log10(qs)], [i, i], color=PAL["light"], lw=0.8, zorder=1)
    ax.plot(-np.log10(qs), i, "o", ms=3, mfc="white", mec=TUM, mew=0.8, zorder=2)
    ax.plot(-np.log10(qo), i, "o", ms=3, color=TUM, mec="none", zorder=3)
ax.axvline(-np.log10(0.05), color=INK, lw=0.5, ls=(0, (3, 2)))
ax.set_yticks(yy)
ax.set_yticklabels(ob["study"].to_list())
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.7, ob.height + 1.4)
ax.set_xlim(0, 7)
ax.set_xlabel("\u2212log$_{10}$ q, tumor > normal")
ax.plot([], [], "o", ms=3, color=TUM, mec="none", label="Observed")
ax.plot([], [], "o", ms=3, mfc="white", mec=TUM, mew=0.8, label="NJ reads doubled")
ax.legend(loc="upper right", bbox_to_anchor=(1.04, 1.02), fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------------- D: read totals for the junctions that encode the peptide ----------------
ax = mm_axes(fig, 141, 11, 26, 50)
style_axes(ax)
rt = rd("read_totals.tsv")
rows = [("can", "Canonical"), ("nj", "NJ (2-nt\nacceptor)*"), ("nj8", "8-nt\nacceptor*"), ("don4", "4-nt\ndonor*")]
for j, (src, col, dy) in enumerate((("TCGA", TUM, 0.18), ("GTEx", NORM, -0.18))):
    for i, (jn, _) in enumerate(rows):
        v = rt.filter((pl.col("source") == src) & (pl.col("junction") == jn))["reads"][0]
        ax.barh(len(rows) - 1 - i + dy, v, height=0.34, color=col, lw=0, label=src if i == 0 else None)
ax.set_xscale("log")
ax.set_xlim(10, 3e8)
ax.set_xticks([1e1, 1e3, 1e5, 1e7])
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[1] for r in rows][::-1])
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Junction reads, all libraries")
ax.legend(loc="lower right", fontsize=5.5)
panel_letter(fig, ax, "D", dx_mm=-15)

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig2"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig2.png", site / "fig2.png")
print("wrote fig2")
