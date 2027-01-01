"""Figure 2: the copies are in the public coverage files and alignments, and tools that ship the v10 values carry
them (reads results/ only)."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import HERE, RES, SLUG, age_days

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
bw = pd.read_csv(RES / "bigwig_pairs.tsv", sep="\t")
mj = pd.read_csv(RES / "mrf_jaccard.tsv", sep="\t")
ds = pd.read_csv(RES / "impact_deg_sizes.tsv", sep="\t")
ac = pd.read_csv(RES / "impact_abadata_changes.tsv", sep="\t")
CP, GR, GN, LT = PAL["magenta"], PAL["mid"], PAL["blue"], PAL["light"]
rng = np.random.default_rng(1)
fig = new_figure(height_mm=50)


def strip(ax, x, ys, color, s=5):
    # a few points are spread evenly so that none hides another; larger groups are jittered at random
    dx = np.linspace(-0.22, 0.22, len(ys)) if 1 < len(ys) <= 5 else rng.uniform(-0.22, 0.22, len(ys))
    ax.scatter(x + dx, ys, s=s, color=color, lw=0, zorder=3)


# ---------------- A: coverage files ----------------
ax = mm_axes(fig, 13, 11, 27, 34)
style_axes(ax)
four = bw[bw.flagged & ~bw.pair.str.contains("CBC")].r_log2
fifth = bw[bw.flagged & bw.pair.str.contains("CBC")].r_log2
other = bw[~bw.flagged].r_log2
strip(ax, 0, four, CP, 9)
strip(ax, 1, fifth, CP, 9)
strip(ax, 2, other, GR, 3)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(["matrix\npairs", "26 pcw\nCBC", "other\npairs"])
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(0.3, 1.03)
ax.set_ylabel("r between coverage files")
panel_letter(fig, ax, "A", dx_mm=-10)

# ---------------- B: read alignments ----------------
ax = mm_axes(fig, 53, 11, 27, 34)
style_axes(ax)
spec = lambda s: s.split("/")[1].replace("_RNASeq.mrf", "")
mj["sa"], mj["sb"] = mj.a.map(spec), mj.b.map(spec)
mj["da"], mj["db"] = mj.a.str.split("/").str[0], mj.b.str.split("/").str[0]
FL = {("HSB_169_A1C_L", "HSB_172_ITC_L"), ("HSB_168_V1C_L", "HSB_172_V1C_L"), ("HSB_168_DFC_L", "HSB_172_AMY_L")}
v10 = mj[(mj.da == "mrf_v10") & (mj.db == "mrf_v10")]
isf = np.array([(a, b) in FL or (b, a) in FL for a, b in zip(v10.sa, v10.sb)])
diff = v10[~isf & (v10.sa.str[:7] != v10.sb.str[:7])].jaccard_chr22
strip(ax, 0, v10[isf].jaccard_chr22, CP, 9)
strip(ax, 1, diff, GR, 3)
ax.set_xticks([0, 1])
ax.set_xticklabels(["matrix\npairs", "different\ndonors"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 1.05)
ax.set_ylabel("Shared read positions (Jaccard)")
panel_letter(fig, ax, "B", dx_mm=-10)

# ---------------- C: FUMA 26 pcw DEG sets ----------------
ax = mm_axes(fig, 93, 11, 22, 34)
style_axes(ax)
q = lambda v: ds[(ds.version == v) & (ds.labelset == "age") & (ds.label == "26 pcw")].iloc[0]
k, r = q("KEPT"), q("REPLACED")
w = 0.36
ax.bar([0 - w / 2, 1 - w / 2], [k.up, r.up], width=w, color=[CP, GN], lw=0)
ax.bar([0 + w / 2, 1 + w / 2], [k.down, r.down], width=w, color=[PAL["magenta_light"], PAL["blue_light"]], lw=0)
for x, v in [(0 - w / 2, k.up), (0 + w / 2, k.down), (1 - w / 2, r.up), (1 + w / 2, r.down)]:
    ax.text(x, v + 12, f"{v}", ha="center", va="bottom", fontsize=5.5)
ax.set_xticks([0, 1])
ax.set_xticklabels(["as\nreleased", "v3c\nvalues"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 720)
ax.set_ylabel("26 pcw genes up | down")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------- D: change in FUMA heat-map values at 26 pcw, autism genes ----------------
ax = mm_axes(fig, 126, 11, 19, 34)
style_axes(ax)
hg = pd.read_csv(RES / "impact_heat_genes.tsv", sep="\t")
d = hg[hg.set == "ASD102"]
d = d.heat_26pcw_kept - d.heat_26pcw_replaced
ax.hist(d.clip(-3, 3), bins=np.arange(-3, 3.001, 0.25), color=GR, lw=0)
ax.hist(d[d.abs() > 1].clip(-3, 3), bins=np.arange(-3, 3.001, 0.25), color=CP, lw=0)
ax.set_xlim(-3, 3)
ax.set_xticks([-2, 0, 2])
ax.set_yticks([0, 5, 10, 15])
ax.set_xlabel("Change at 26 pcw\n(log2 units)")
ax.set_ylabel("Autism genes")
panel_letter(fig, ax, "D", dx_mm=-9)

# ---------------- E: ABAData prenatal MBP ----------------
ax = mm_axes(fig, 157, 11, 14, 34)
style_axes(ax)
regs = ["A1C", "V1C", "DFC"]
for i, rg in enumerate(regs):
    a = ac[(ac.region == rg) & (ac["compare"] == "REMOVED")].iloc[0]
    b = ac[(ac.region == rg) & (ac["compare"] == "REPLACED")].iloc[0]
    ax.scatter([i], [a.MBP_kept], s=12, color=CP, lw=0, zorder=3)
    ax.scatter([i], [b.MBP_other], s=12, facecolor="none", edgecolor=GN, lw=0.7, zorder=3)
    ax.plot([i, i], [b.MBP_other, a.MBP_kept], color=LT, lw=0.8, zorder=1)
ax.set_yscale("log")
ax.set_ylim(0.3, 100)
ax.set_xticks(range(len(regs)))
ax.set_xticklabels(regs, rotation=90)
ax.set_xlim(-0.6, len(regs) - 0.4)
ax.set_ylabel(f"Prenatal {gene('MBP')} (RPKM)")
panel_letter(fig, ax, "E", dx_mm=-10)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig2"))
dst = HERE.parents[1] / "site" / "assets" / "figures" / SLUG
dst.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig2.png", dst / "fig2.png")
print("fig2 written")
