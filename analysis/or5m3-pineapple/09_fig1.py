"""Figure 1: the pineapple-identification lead at 11q12.1 is the union of two OR5M3 missense alleles."""
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, SEQ_BLUE, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())


def tsv(name):
    with open(RES / name) as f:
        return list(csv.DictReader(f, delimiter="\t"))


fig = new_figure(height_mm=104)

# ---------------- A: schematic of the OR5M cluster and the three European lead sub-haplotypes
ax = mm_axes(fig, 8, 58, 92, 40)
ax.set_xlim(56.222, 56.392); ax.set_ylim(-0.4, 4.6)
ax.axis("off")
genes = tsv("genes_or5m_cluster.tsv")
yg = 4.0
ax.plot([56.222, 56.392], [yg, yg], color=PAL["ink2"], lw=0.6)
for g in genes:
    s, e = int(g["start37"]) / 1e6, int(g["end37"]) / 1e6
    fc = PAL["blue"] if g["gene"] == "OR5M3" else PAL["mid2"]
    ax.add_patch(Rectangle((s - 0.0025, yg - 0.22), (e - s) + 0.005, 0.44, fc=fc, ec="none", zorder=3))
    if g["gene"] == "OR5M9":
        ax.text((s + e) / 2, yg - 0.38, gene(g["gene"]), ha="center", va="top", fontsize=6)
    else:
        ax.text((s + e) / 2, yg + 0.38, gene(g["gene"]), ha="center", va="bottom", fontsize=6)
lead = 56.260651
ax.plot([lead, lead], [yg - 0.32, yg - 0.62], color=INK, lw=0.6)
ax.text(lead, yg - 0.7, "lead SNP", ha="center", va="top", fontsize=5.5)
H = N["eur_lead_haplotypes"]
rows = [("A", H["A_84F_I313T_fs143"], [(56.237722, "84F", "o", PAL["blue"]), (56.344260, "I313T", "s", PAL["mid"]),
                                       (56.380546, "fs", "D", PAL["mid"])]),
        ("A′", H["Aprime_84F_only"], [(56.237722, "84F", "o", PAL["blue"])]),
        ("B", H["B_3S_OR5M9_Y126X_fs116"], [(56.230411, "4 missense", "^", PAL["mid"]), (56.237966, "3S", "o", PAL["magenta"]),
                                            (56.310356, "Y126*", "D", PAL["mid"]), (56.344843, "fs", "D", PAL["mid"])])]
for j, (name, n, marks) in enumerate(rows):
    y = 2.55 - j * 1.05
    ax.plot([56.222, 56.392], [y, y], color=PAL["light"], lw=2.2, solid_capstyle="butt", zorder=1)
    ax.text(56.2205, y, f"n = {n}", ha="right", va="center", fontsize=6)
    for x, lab, m, c in marks:
        ax.plot(x, y, marker=m, ms=3.6, mfc=c, mec=INK, mew=0.3, zorder=4, ls="none")
        dx = -0.0035 if lab in ("84F",) else (0.0035 if lab == "3S" else 0)
        ha = "right" if dx < 0 else ("left" if dx > 0 else "center")
        ax.text(x + dx, y + (0 if dx else 0.3), lab, ha=ha, va="center" if dx else "bottom", fontsize=5.5)
ax.plot([56.222 + 0.0, 56.222 + 0.05], [-0.25, -0.25], color=INK, lw=0.6)
ax.text(56.247, -0.32, "50 kb", ha="center", va="top", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-6)

# ---------------- B: regional association, marginal and conditional on 84F + 3S
reg = tsv("pineapple_region.tsv")
pos = np.array([int(r["pos38"]) for r in reg]) / 1e6
z = np.array([float(r["z"]) for r in reg])
zc = np.array([float(r["z_given_84F_3S"]) if r["z_given_84F_3S"] != "nan" else np.nan for r in reg])
r2 = np.array([float(r["r2_lead"]) for r in reg])
from scipy.stats import norm  # noqa: E402
lp = -np.log10(2 * norm.sf(np.abs(z)))
lpc = -np.log10(2 * norm.sf(np.abs(zc)))
ax = mm_axes(fig, 117, 58, 52, 38)
style_axes(ax)
bins = [0.2, 0.4, 0.6, 0.8]
shade = [SEQ_BLUE[1], SEQ_BLUE[2], SEQ_BLUE[3], SEQ_BLUE[4], SEQ_BLUE[6]]
cols = np.array([shade[int(np.searchsorted(bins, v, side="right"))] for v in r2])
o = np.argsort(r2)
ax.scatter(pos[o], lp[o], s=2.2, c=cols[o], lw=0, zorder=2)
qc = np.array([r["qc"] == "1" for r in reg])
af = np.array([float(r["af_eur"]) for r in reg])
# well-imputed, as in 02_forster.py: QC pass and European frequency 1% to 99%
ok = ~np.isnan(lpc) & qc & (af > 0.01) & (af < 0.99)
assert (qc & (af > 0.01) & (af < 0.99)).sum() == N["pineapple"]["n_qc_variants"]
ax.scatter(pos[ok], lpc[ok], s=1.6, c=PAL["peach"], lw=0, zorder=3)
ax.set_xlim(55.55, 57.25); ax.set_ylim(0, 40); ax.set_yticks([0, 10, 20, 30])
ax.set_xlabel("Chromosome 11 position (Mb, GRCh38)")
ax.set_ylabel("Pineapple identification, −log$_{10}$ P")
ax.axhline(-np.log10(5e-8), color=PAL["mid"], lw=0.4, ls=(0, (2, 2)), zorder=1)
leg = [Line2D([], [], marker="o", ls="none", ms=2.5, mfc=shade[k], mec="none", label=lab)
       for k, lab in [(4, "r² with lead ≥ 0.8"), (3, "0.6 to 0.8"), (2, "0.4 to 0.6"), (1, "0.2 to 0.4"), (0, "< 0.2")]]
leg.append(Line2D([], [], marker="o", ls="none", ms=2.5, mfc=PAL["peach"], mec="none", label="given 84F and 3S"))
ax.legend(handles=leg, loc="upper left", ncol=2, fontsize=5.5, handletextpad=0.2, borderaxespad=0.1,
          columnspacing=0.6, labelspacing=0.25)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------- C: r2 of the lead with carrying 84F or 3S, per superpopulation
ax = mm_axes(fig, 13, 10, 42, 36)
style_axes(ax)
pops = ["EUR", "SAS", "EAS", "AMR", "AFR"]
x = np.arange(len(pops))
u = [N["hap"][p]["r2_lead_union"] for p in pops]
f84 = [N["hap"][p]["r2_lead_84F"] for p in pops]
ax.bar(x - 0.19, f84, 0.36, color=PAL["blue_light"], label="84F alone")
ax.bar(x + 0.19, u, 0.36, color=PAL["blue"], label="84F or 3S")
ax.set_xticks(x, pops)
ax.set_ylim(0, 1.22); ax.set_yticks([0, 0.5, 1])
ax.set_ylabel("r² with the lead allele")
ax.legend(loc="upper right", ncol=2, fontsize=5.5, bbox_to_anchor=(1.02, 1.08), columnspacing=0.8)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------- D: observed z against model predictions
ax = mm_axes(fig, 84, 10, 30, 36)
style_axes(ax)
pp = N["pineapple"]
rowsD = [("lead, observed", pp["lead_z"], "obs"), ("lead, 84F + 3S model", pp["z_pred_lead_from_pair"], "pred"),
         ("3S, observed", pp["z_3S"], "obs"), ("3S, 84F-only model", pp["z_pred_3S_84F_only"], "pred")]
for j, (lab, v, kind) in enumerate(rowsD):
    yy = len(rowsD) - 1 - j
    ax.plot([0, v], [yy, yy], color=PAL["light"], lw=1.0, zorder=1)
    if kind == "obs":
        ax.plot([v], [yy], marker="o", ms=4, mfc=PAL["blue"], mec=INK, mew=0.3, ls="none", zorder=3)
    else:
        ax.plot([v], [yy], marker="D", ms=3.4, mfc="white", mec=INK, mew=0.5, ls="none", zorder=3)
ax.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
ax.set_yticks(range(len(rowsD))[::-1], [r[0] for r in rowsD], fontsize=5.5)
ax.set_ylim(-0.6, len(rowsD) - 0.4); ax.set_xlim(-13, 3)
ax.set_xlabel("Pineapple identification z")
panel_letter(fig, ax, "D", dx_mm=-27)

# ---------------- E: joint chi-square of competing coding-allele models (pineapple)
ax = mm_axes(fig, 141, 10, 28, 36)
style_axes(ax)
M = N["models"]
mods = [("OR5M3 84F + 3S", "OR5M3 84F + 3S", PAL["blue"]),
        ("84F + OR5M9 K270R", "OR5M3 84F + OR5M9 K270R", PAL["blue_light"]),
        ("84F + OR5M11 Y126*", "OR5M3 84F + OR5M11 Y126X", PAL["blue_light"]),
        ("lead SNP alone", "lead alone", PAL["mid2"]),
        ("OR5M10 I313T + fs", "OR5M10 I313T + fs116", PAL["mid"]),
        ("OR5M1 fs + OR5M10 fs", "OR5M1 fs143 + OR5M10 fs116", PAL["mid"])]
for j, (lab, key, c) in enumerate(mods):
    v = M[f"pineapple: {key}"]["chi2_2dp"]
    yy = len(mods) - 1 - j
    ax.plot([100, v], [yy, yy], color=PAL["light"], lw=1.0, zorder=1)
    ax.plot([v], [yy], marker="o", ms=4, mfc=c, mec=INK, mew=0.3, ls="none", zorder=3)
ax.set_yticks(range(len(mods))[::-1], [m[0] for m in mods], fontsize=5.5)
ax.set_ylim(-0.6, len(mods) - 0.4); ax.set_xlim(100, 142); ax.set_xticks([100, 120, 140])
ax.set_xlabel("Joint χ² (pineapple)")
panel_letter(fig, ax, "E", dx_mm=-30)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "or5m3-pineapple"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
