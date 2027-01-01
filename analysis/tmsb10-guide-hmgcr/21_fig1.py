"""Figure 1: the TMSB10 guide pair, its seed match at the HMGCR promoter, and HMGCR under seed and seed-free reagents."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

R = A / "results"
N = json.loads((A / "numbers.json").read_text())
SEED, FREE, SELF = PAL["magenta"], PAL["blue"], PAL["ink2"]
fig = new_figure(height_mm=118)

# ---------------------------------------------------------------- A: alignment at the +107 site
ax = mm_axes(fig, 8, 66, 96, 46)
ax.set_xlim(-6, 30)
ax.set_ylim(-0.6, 5.6)
ax.axis("off")
site = pd.read_csv(R / "seed_hmgcr_site.tsv", sep="\t").set_index("label")
genomic = site.loc["HMGCR site", "sequence"]  # 20 nt + PAM
rows = [("HMGCR promoter", genomic), ("TMSB10 guide A", site.loc["TMSB10 guide A", "sequence"]),
        ("TLK1 guide A", site.loc["TLK1 guide A", "sequence"]), ("AAR2 guide B", site.loc["AAR2 guide B", "sequence"])]
x0, dx = 4.0, 1.12
ys = [4.2, 2.9, 2.0, 1.1]
# promoter line drawn to scale (-40 to +160 bp), TSS arrow, the site box, and zoom lines down to the sequence
bp0, bp1, X0, X1 = -40, 160, -5.5, 29.5


def bx(bp):
    return X0 + (bp - bp0) / (bp1 - bp0) * (X1 - X0)


rel = N["seed"]["guideA_rel"]
ax.plot([X0, X1], [5.25, 5.25], color=INK, lw=0.8)
ax.add_patch(FancyArrowPatch((bx(0), 5.25), (bx(0) + 1.6, 5.62), arrowstyle="-|>", mutation_scale=5, color=INK, lw=0.6,
                             connectionstyle="angle,angleA=0,angleB=90,rad=0"))
ax.text(bx(0), 5.05, "TSS", ha="center", va="top", fontsize=6)
s0, s1 = bx(rel - 20), bx(rel + 3)   # protospacer and PAM
ax.add_patch(Rectangle((s0, 5.12), s1 - s0, 0.26, color=PAL["mid"], lw=0))
ax.text((s0 + s1) / 2, 5.45, f"+{rel}", ha="center", va="bottom", fontsize=6)
ax.text(X1, 5.45, gene("HMGCR"), ha="right", va="bottom", fontsize=6)
for xs, xe in [(s0, x0 - 0.5 * dx), (s1, x0 + 22.5 * dx)]:
    ax.plot([xs, xe], [5.1, 4.62], color=PAL["mid"], lw=0.5)
for (lab, seq), y in zip(rows, ys):
    ax.text(x0 - 1.4, y, gene(lab.split()[0]) + (" " + " ".join(lab.split()[1:]) if " " in lab else ""),
            ha="right", va="center", fontsize=6.5)
    for i, ch in enumerate(seq):
        x = x0 + i * dx
        if lab != "HMGCR promoter" and i < 20:
            match = ch == genomic[i]
            if not match:
                ax.add_patch(Rectangle((x - 0.5 * dx, y - 0.33), dx, 0.66, color=PAL["light"], lw=0))
        ax.text(x, y, ch, ha="center", va="center", fontsize=6.5)
    if lab != "HMGCR promoter":
        k = int(site.loc[lab, "seed_len"])
        ax.add_patch(Rectangle((x0 + (20 - k - 0.5) * dx, y - 0.36), k * dx, 0.72, fill=False, ec=SEED, lw=0.9))
ax.add_patch(Rectangle((x0 + 19.5 * dx, ys[0] - 0.36), 3 * dx, 0.72, fill=False, ec=INK, lw=0.6, ls=(0, (2, 1.5))))
ax.text(x0 + 23.2 * dx, ys[0], "PAM", ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((x0 + 1.0 * dx, -0.12), 1.6 * dx, 0.34, fill=False, ec=SEED, lw=0.9))
ax.text(x0 + 3.2 * dx, 0.05, "seed (PAM-proximal exact match)", ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((x0 + 16.0 * dx, -0.12), 1.6 * dx, 0.34, color=PAL["light"], lw=0))
ax.text(x0 + 18.2 * dx, 0.05, "mismatch", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-6, dy_mm=-2)

# ---------------------------------------------------------------- B: HMGCR under the seed pair, by dataset
ax = mm_axes(fig, 132, 66, 36, 42)
style_axes(ax)
pie = N["pie"]
ds = [("H1", pie["H1"]["hmgcr_tmsb10_4dp"], pie["H1"]["hmgcr_self"]),
      ("K562 essential", pie["K562 essential"]["hmgcr_tmsb10_4dp"], None),
      ("RPE1", pie["RPE1"]["hmgcr_tmsb10_4dp"], None),
      ("HepG2", pie["HepG2"]["hmgcr_tmsb10_4dp"], None),
      ("K562 genome-wide", N["gwps"]["TMSB10"]["hmgcr"], N["gwps"]["hmgcr_self"]),
      ("Jurkat", N["jurkat"]["hmgcr"], N["jurkat"]["self"]),
      ("HCT116", N["hct116"]["hmgcr"], N["hct116"]["self"])]
ypos = np.arange(len(ds))[::-1]
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
for y, (lab, v, s) in zip(ypos, ds):
    ax.plot([0, v], [y, y], color=SEED, lw=0.8, zorder=1)
    ax.scatter([v], [y], s=14, color=SEED, zorder=3, lw=0)
    if s is not None:
        ax.scatter([s], [y], s=14, marker="D", facecolor="white", edgecolor=SELF, lw=0.7, zorder=2)
ax.set_yticks(ypos)
ax.set_yticklabels([d[0] for d in ds])
ax.set_xlim(-5.2, 0.6)
ax.set_ylim(-1.7, len(ds) - 0.4)
ax.set_xlabel(f"{gene('HMGCR')} change (log2)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SEED, ms=3.5, label=gene("TMSB10") + " guide pair"),
                   Line2D([], [], marker="D", ls="", mfc="white", mec=SELF, ms=3, label=gene("HMGCR") + " guides")],
          loc="lower left", fontsize=6, handletextpad=0.2, borderaxespad=0.2)
panel_letter(fig, ax, "B", dx_mm=-27, dy_mm=2)

# ---------------------------------------------------------------- C: on-target knockdown against HMGCR change
ax = mm_axes(fig, 20, 11, 76, 42)
style_axes(ax)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
pf = pd.read_csv(R / "pie_focus.tsv", sep="\t").set_index(["dataset", "target", "feature"])
pts_seed = []
for d in ["H1", "K562 essential", "RPE1", "HepG2"]:
    pts_seed.append((pf.loc[(d, "TMSB10", "TMSB10"), "log2fc"], pf.loc[(d, "TMSB10", "HMGCR"), "log2fc"]))
pts_seed.append((N["gwps"]["TMSB10"]["self"], N["gwps"]["TMSB10"]["hmgcr"]))
pts_seed.append((N["jurkat"]["tmsb10"], N["jurkat"]["hmgcr"]))
xa = pd.read_csv(R / "xaira_focus.tsv", sep="\t")
xt = xa[xa.gene_target == "TMSB10"].set_index("feature").log2_obs_exp
pts_seed.append((xt["TMSB10"], xt["HMGCR"]))
fe = pd.read_csv(R / "feng_focus.tsv", sep="\t")
cd = pd.read_csv(R / "cd4_focus.tsv", sep="\t")
br = pd.read_csv(R / "bradu_focus.tsv", sep="\t").set_index("unit")
free = {"hiPSC": [(a, b) for a, b in zip(fe[fe.Target == "TMSB10"].TMSB10, fe[fe.Target == "TMSB10"].HMGCR)],
        "CD4 T cells": [(a, b) for a, b in zip(cd[cd.target == "TMSB10"].TMSB10, cd[cd.target == "TMSB10"].HMGCR)],
        "K562 (second screen)": [(br.loc[g, "TMSB10"], br.loc[g, "HMGCR"]) for g in ["TMSB10g0", "TMSB10g1"]]}
mk = {"hiPSC": "o", "CD4 T cells": "s", "K562 (second screen)": "^"}
for k, v in free.items():
    v = np.array(v)
    ax.scatter(v[:, 0], v[:, 1], s=13, marker=mk[k], color=FREE, lw=0, zorder=3, label=f"seed-free {gene('TMSB10')} guides, {k}")
v = np.array(pts_seed)
ax.scatter(v[:, 0], v[:, 1], s=14, color=SEED, lw=0, zorder=4, label=gene("TMSB10") + " guide pair")
# dataset labels for the guide-pair points (same order as pts_seed); offsets in data units
seed_names = [("H1", 0.13, 0, "left"), ("K562 essential", 0.13, 0, "left"), ("RPE1", 0.13, 0, "left"), ("HepG2", 0.13, 0, "left"),
              ("K562 genome-wide", 0.13, 0, "left"), ("Jurkat", -0.13, 0, "right"), ("HCT116", 0.12, -0.2, "left")]
for (x, y), (name, ox, oy, ha) in zip(pts_seed, seed_names):
    ax.text(x + ox, y + oy, name, ha=ha, va="center", fontsize=5.5)
ax.set_xlabel(f"{gene('TMSB10')} change (log2)")
ax.set_ylabel(f"{gene('HMGCR')} change (log2)")
ax.set_xlim(-5.6, 0.3)
ax.set_ylim(-4.2, 0.7)
ax.legend(loc="lower right", fontsize=6, handletextpad=0.2, borderaxespad=0.2)
panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=2)

# ---------------------------------------------------------------- D: sterol feedback program
ax = mm_axes(fig, 132, 11, 36, 42)
style_axes(ax)
sm = pd.read_csv(R / "pie_sterol_median.tsv", sep="\t").set_index(["dataset", "target"]).sterol_median
rows = [("H1", sm[("H1", "TMSB10")], sm[("H1", "HMGCR")], SEED),
        ("K562 essential", sm[("K562 essential", "TMSB10")], sm[("K562 essential", "HMGCR")], SEED),
        ("RPE1", sm[("RPE1", "TMSB10")], sm[("RPE1", "HMGCR")], SEED),
        ("HepG2", sm[("HepG2", "TMSB10")], None, SEED),
        ("K562, seed-free", br.loc["TMSB10 (all guides)", "sterol_median"], None, FREE),
        ("K562, SREBF2 guides", br.loc["SREBF2 (all guides)", "sterol_median"], None, PAL["mid"])]
yy = np.arange(len(rows))[::-1]
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
for y, (lab, v, s, c) in zip(yy, rows):
    ax.plot([0, v], [y, y], color=c, lw=0.8, zorder=1)
    ax.scatter([v], [y], s=14, color=c, lw=0, zorder=3)
    if s is not None:
        ax.scatter([s], [y], s=14, marker="D", facecolor="white", edgecolor=SELF, lw=0.7, zorder=2)
ax.set_yticks(yy)
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.75, 1.15)
ax.set_xlabel("Sterol genes, median change (log2)")
panel_letter(fig, ax, "D", dx_mm=-27, dy_mm=2)

audit_text(fig)
save(fig, str(A / "figures" / "fig1"))
site_dir = A.parents[1] / "site" / "assets" / "figures" / "tmsb10-guide-hmgcr"
site_dir.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig1.png", site_dir / "fig1.png")
