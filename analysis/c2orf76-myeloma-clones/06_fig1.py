"""Figure 1: C2orf76 RNA is higher in clonal than in normal plasma cells of the same marrow, in three cohorts.

    python 06_fig1.py

Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and site/assets/figures/<slug>/fig1.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
SLUG = HERE.name
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / SLUG / "fig1.png"
N = json.load(open(HERE / "numbers.json"))
COH = ["GSE193531", "GSE232988", "GSE293872"]
COH_LAB = {"GSE193531": "GSE193531", "GSE232988": "GSE232988", "GSE293872": "GSE293872"}
STAGE_COL = {"MGUS": PAL["blue"], "SMM": PAL["blue"], "MM": PAL["violet"], "AL": PAL["sage"]}
C_CLONE, C_NORM = PAL["magenta"], PAL["mid"]

fig = new_figure(height_mm=114)

# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 2, 60, 42, 44)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
axA.add_patch(FancyBboxPatch((0.3, 2.4), 9.4, 7.2, boxstyle="round,pad=0,rounding_size=0.8", facecolor=PAL["faint"],
                             edgecolor=PAL["mid2"], lw=0.5))
axA.text(5.0, 9.0, "one marrow", ha="center", va="center")
rng = np.random.default_rng(4)
for k in range(7):  # clonal plasma cells: one clone, one light chain
    x, y = 1.7 + (k % 3) * 1.0 + rng.uniform(-0.12, 0.12), 7.3 - (k // 3) * 1.1 + rng.uniform(-0.1, 0.1)
    axA.add_patch(Ellipse((x, y), 0.9, 0.75, facecolor=PAL["magenta_light"], edgecolor=C_CLONE, lw=0.5))
for k in range(4):  # residual normal plasma cells, mixed light chains
    x, y = 6.8 + (k % 2) * 1.15 + rng.uniform(-0.12, 0.12), 7.0 - (k // 2) * 1.15 + rng.uniform(-0.1, 0.1)
    axA.add_patch(Ellipse((x, y), 0.9, 0.75, facecolor="white", edgecolor=PAL["ink2"], lw=0.5))
axA.text(2.7, 3.6, "clonal", ha="center", va="center")
axA.text(7.4, 3.6, "normal", ha="center", va="center")
axA.text(5.0, 1.55, f"{gene('C2orf76')} per housekeeping UMI", ha="center", va="center")
axA.text(5.0, 0.45, "clonal about twice normal", ha="center", va="center")
panel_letter(fig, axA, "A", dx_mm=0)

# ------------------------------------------------------------------ B: per-marrow pairs in three cohorts
floor = 0.03   # marrows whose normal compartment had no C2orf76 UMI are drawn on the "0" row
x0 = 60
for k, c in enumerate(COH):
    p = pd.read_csv(RES / f"{c}_pairs.tsv", sep="\t")
    ax = mm_axes(fig, x0 + k * 30, 62, 24, 38)
    style_axes(ax)
    yn = np.where(p.normal_target > 0, 1000 * p.normal_target / p.normal_hk, floor)
    yc = np.where(p.clone_target > 0, 1000 * p.clone_target / p.clone_hk, floor)
    for a, b_, st in zip(yn, yc, p.stage):
        ax.plot([0, 1], [a, b_], color=STAGE_COL[st], lw=0.55, alpha=0.9, marker="o", ms=1.8, mec="none")
    ax.set_yscale("log")
    ax.set_ylim(0.02, 80)
    ax.set_yticks([floor, 0.1, 1, 10])
    ax.set_yticks([], minor=True)
    ax.set_yticklabels(["0", "0.1", "1", "10"] if k == 0 else [])
    ax.plot([-0.08, 0.08], [0.052, 0.062], color=INK, lw=0.5, transform=ax.get_yaxis_transform(), clip_on=False)
    ax.set_xlim(-0.35, 1.35)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["normal", "clonal"])
    h = N["within_marrow"][c]["hk"]
    ax.text(0.5, 1.02, f"{COH_LAB[c]}\n{h['higher']} of {h['n']} higher", transform=ax.transAxes, ha="center", va="bottom")
    if k == 0:
        ax.set_ylabel(f"{gene('C2orf76')} per 1,000 housekeeping UMIs")
        panel_letter(fig, ax, "B", dx_mm=-12, dy_mm=7)
# stage legend
axL = mm_axes(fig, x0 + 3 * 30 - 2, 74, 24, 24)
axL.axis("off")
for i, (lab, col) in enumerate([("MGUS or\nsmoldering", PAL["blue"]), ("myeloma", PAL["violet"]), ("AL amyloidosis", PAL["sage"])]):
    y = 0.85 - i * 0.33
    axL.plot([0.0, 0.14], [y, y], color=col, lw=0.8)
    axL.text(0.2, y, lab, va="center", ha="left", fontsize=6)
axL.set_xlim(0, 1)
axL.set_ylim(0, 1)

# ------------------------------------------------------------------ C: rate ratios, target and controls
axC = mm_axes(fig, 20, 10, 46, 38)
style_axes(axC)
genes = ["C2orf76", "CD27", "CD19", "CD81", "KIT", "CCND1"]
offs = {"GSE193531": -0.22, "GSE232988": 0.0, "GSE293872": 0.22}
marks = {"GSE193531": "o", "GSE232988": "s", "GSE293872": "D"}
for i, gname in enumerate(genes):
    for c in COH:
        d = N["within_marrow"][c]["hk"] if gname == "C2orf76" else N["within_marrow"][c]["controls"][gname]
        y = i + offs[c]
        col = C_CLONE if gname == "C2orf76" else (PAL["blue"] if d["rr"] < 1 else PAL["violet"])
        axC.plot([d["lo"], d["hi"]], [y, y], color=col, lw=0.7)
        axC.plot(d["rr"], y, marker=marks[c], color=col, ms=2.6, mec="none")
axC.axvline(1, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
axC.set_xscale("log")
axC.set_xlim(0.02, 300)
axC.set_xticks([0.03, 0.1, 0.3, 1, 3, 10, 30, 100])
axC.set_xticklabels(["0.03", "0.1", "0.3", "1", "3", "10", "30", "100"])
axC.set_yticks(range(len(genes)))
axC.set_yticklabels([gene(g) for g in genes])
axC.invert_yaxis()
axC.set_ylim(len(genes) - 0.5, -0.5)
axC.set_xlabel("Clonal / normal rate ratio")
for c, yy in zip(COH, [0.0, 0.75, 1.5]):
    axC.plot(14, yy, marker=marks[c], color=INK, ms=2.4, mec="none")
    axC.text(20, yy, COH_LAB[c], va="center", fontsize=6)
panel_letter(fig, axC, "C", dx_mm=-18)

# ------------------------------------------------------------------ D: C2orf76 among abundance-matched genes
axD = mm_axes(fig, 84, 10, 38, 38)
style_axes(axD)
bins = np.linspace(-4, 4, 41)
for k, c in enumerate(COH[::-1]):
    gb = pd.read_csv(RES / f"{c}_genome_band.tsv", sep="\t")
    v = np.log2(gb.hk_rate_ratio.clip(lower=2 ** -4, upper=2 ** 4))
    hcnt, _ = np.histogram(v, bins=bins)
    hcnt = hcnt / hcnt.max() * 0.8
    base = k
    axD.fill_between(bins[:-1], base, base + hcnt, step="post", color=PAL["light"], lw=0)
    axD.step(bins[:-1], base + hcnt, where="post", color=PAL["ink2"], lw=0.4)
    t = np.log2(N["within_marrow"][c]["hk"]["rr"])
    axD.plot([t, t], [base, base + 0.85], color=C_CLONE, lw=1.0)
    axD.text(t + 0.2, base + 0.62, f"top {N['genome'][c]['band_pct']}%", ha="left", va="center", fontsize=6)
axD.set_yticks([0.4, 1.4, 2.4])
axD.set_yticklabels([COH_LAB[c] for c in COH[::-1]])
axD.set_ylim(-0.1, 3.0)
axD.set_xlim(-4, 4)
axD.set_xticks([-4, -2, 0, 2, 4])
axD.set_xticklabels(["1/16", "1/4", "1", "4", "16"])
axD.set_xlabel("Rate ratio, abundance-matched genes")
axD.tick_params(axis="y", length=0)
axD.spines["left"].set_visible(False)
panel_letter(fig, axD, "D", dx_mm=-17)

# ------------------------------------------------------------------ E: not chromosome 2 gain
axE = mm_axes(fig, 136, 10, 33, 38)
style_axes(axE)
e_max = -np.inf
for c in COH:
    d = pd.read_csv(RES / f"{c}_cnv.tsv", sep="\t")
    # marrows whose normal cells have no C2orf76 UMI rest on the +1 pseudocount: open symbols
    pr = pd.read_csv(RES / f"{c}_pairs.tsv", sep="\t")[["donor", "normal_target"]]
    d = d.merge(pr, on="donor", how="left", validate="one_to_one")
    z0 = (d.normal_target == 0).values
    col = [STAGE_COL[s] for s in d.stage]
    axE.scatter(d.window_lr[~z0], d.target_lr[~z0], s=6, c=[x for x, k in zip(col, z0) if not k], marker=marks[c], lw=0)
    axE.scatter(d.window_lr[z0], d.target_lr[z0], s=6, facecolors="none",
                edgecolors=[x for x, k in zip(col, z0) if k], marker=marks[c], lw=0.5)
    e_max = max(e_max, d.target_lr.max())
lim = (-1.0, 8.0)
axE.plot(lim, lim, color=PAL["mid"], lw=0.5, ls="--", zorder=0)
axE.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
axE.set_xlim(-0.5, 0.5)
axE.set_xticks([-0.4, 0, 0.4])
axE.set_ylim(-1.5, max(4.0, np.ceil(2 * (e_max + 0.3)) / 2))   # every marrow drawn (highest log2 ratio about 7)
axE.set_xlabel("Chromosome 2 window, log2 ratio")
axE.set_ylabel(f"{gene('C2orf76')}, log2 ratio")
panel_letter(fig, axE, "E", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
