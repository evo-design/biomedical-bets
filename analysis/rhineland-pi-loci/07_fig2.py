"""Figure 2: what the 23 variants have in common, why PI species carry them, and where they now point."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, gene, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

R = HERE / "results"
num = json.load(open(HERE / "numbers.json"))
C_EX, C_DE, C_CTRL, C_R = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["violet"]
fig = new_figure(height_mm=62)


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


# ------------------------------------------------------------------ A: features of the variants
ax = mm_axes(fig, 33, 12, 26, 44)
style_axes(ax, grid=False)
sig = pd.read_csv(R / "signatures.tsv", sep="\t").set_index("key")
feats = [("coding", "Coding or\nsplice site"), ("ambig", "Strand-\nambiguous"), ("segdup", "Segmental\nduplication"),
         ("any_region", "Any problem\nregion")]
y = np.arange(len(feats))[::-1]
for (k, lab), yy in zip(feats, y):
    for off, col, cnt, n, c in ((0.18, "ronly", sig.loc[k, "ronly"], sig.loc[k, "n_ronly"], C_R),
                                (-0.18, "ctrl", sig.loc[k, "ctrl"], sig.loc[k, "n_ctrl"], C_CTRL)):
        lo, hi = wilson(cnt, n)
        ax.barh(yy + off, 100 * cnt / n, 0.34, color=c, zorder=2)
        ax.plot([100 * lo, 100 * hi], [yy + off] * 2, color=PAL["ink2"], lw=0.5, zorder=3)
ax.set_yticks(y)
ax.set_yticklabels([f[1] for f in feats])
ax.set_xlim(0, 60)
ax.set_xlabel("Variants (%)")
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "A", dx_mm=-22)

# ------------------------------------------------------------------ B: species with many missing values
ax = mm_axes(fig, 72, 12, 30, 44)
style_axes(ax, grid=True)
sp = pd.read_csv(R / "species_n_hits.tsv", sep="\t")
bins = [0, 4500, 6000, 7000, 9000]
labs = ["<4,500", "4,500–\n5,999", "6,000–\n6,999", "≥7,000"]
sp["bin"] = pd.cut(sp.n, bins, right=False, labels=False)
for i in range(len(labs)):
    d = sp[sp.bin == i]
    k, n = int(d.hit.sum()), len(d)
    lo, hi = wilson(k, n)
    ax.bar(i, 100 * k / n, 0.7, color=C_R if i < 2 else C_CTRL, zorder=2)
    ax.plot([i, i], [100 * lo, 100 * hi], color=PAL["ink2"], lw=0.5, zorder=3)
ax.set_xticks(range(len(labs)))
ax.set_xticklabels(labs, fontsize=5.5)
ax.set_xlabel("Participants measured for the species")
ax.set_ylabel("Species with a credible set\nled by one of the 23 (%)")
ax.set_ylim(0, 60)  # room for the upper Wilson limit of the 4,500-5,999 bin (52%)
panel_letter(fig, ax, "B", dx_mm=-13)

# ------------------------------------------------------------------ C: frequency shift by species
ax = mm_axes(fig, 116, 12, 22, 44)
style_axes(ax)
pts = pd.read_csv(R / "subset_shift_points.tsv", sep="\t")
rows = []
for acc, sp_lab in (("GCST90830330", "PI 18:0/18:3"), ("GCST90830334", "PI 18:0/22:4")):
    d = pts[pts.accession == acc]
    rows.append((sp_lab, d[d.group == "RONLY23"].log_ratio.abs().median(), d[d.group == "CTRL"].log_ratio.abs().median()))
nonpi = pd.read_csv(R / "subset_shift_nonpi.tsv", sep="\t")
short = {"Phosphatidylethanolamines (18:1/18:3) (Model 1)": "PE 18:1/18:3",
         "Phosphatidylethanolamine ether (16:0/20:5) (Model 1)": "PE-O 16:0/20:5",
         "Phosphatidylethanolamines (18:0/16:0) (Model 1)": "PE 18:0/16:0"}
for r in nonpi.itertuples():
    rows.append((short[r.species], r.ronly_median_abs, r.ctrl_median_abs))
yy = np.arange(len(rows))[::-1]
for (lab, a, c), y0 in zip(rows, yy):
    ax.plot([np.exp(c), np.exp(a)], [y0, y0], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter(np.exp(c), y0, s=14, color=C_CTRL, lw=0, zorder=2)
    ax.scatter(np.exp(a), y0, s=14, color=C_R, lw=0, zorder=3)
ax.set_yticks(yy)
ax.set_yticklabels([r[0] for r in rows])
ax.set_xlim(1.0, 1.6)
ax.set_xticks([1.0, 1.2, 1.4])
ax.set_xlabel("Median absolute\nshift (fold)")
panel_letter(fig, ax, "C", dx_mm=-19)

# ------------------------------------------------------------------ D: locus-to-gene scores of the 23 leads
ax = mm_axes(fig, 152, 12, 17, 44)
style_axes(ax)
lg = pd.read_csv(R / "l2g_by_lead.tsv", sep="\t").sort_values("max_score")
y = np.arange(len(lg))
ax.barh(y, lg.max_score, 0.7, color=[C_EX if s == "EXCESS" else C_DE for s in lg["sub"]], zorder=2)
ax.axvline(0.5, color=PAL["ink2"], lw=0.5, ls="--", zorder=3)
ax.set_yticks(y)
ax.set_yticklabels([gene(g) for g in lg.top_gene], fontsize=5)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "0.5", "1"])
ax.set_xlabel("Top L2G score")
ax.tick_params(axis="y", length=0, pad=1)
ax.legend(handles=[Patch(color=C_EX, label="Too common"), Patch(color=C_DE, label="Too rare")], loc="lower right",
          fontsize=5, bbox_to_anchor=(1.2, -0.01), handlelength=0.8)
panel_letter(fig, ax, "D", dx_mm=-13)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "rhineland-pi-loci"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig2.png", site / "fig2.png")
