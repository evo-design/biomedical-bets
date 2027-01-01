"""Figure 1 for tmem174-urate, from results/ and numbers.json only.

    python3 -I analysis/tmem174-urate/04_figures.py

Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/tmem174-urate/.
"""
import json
import math
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.patches import Rectangle, FancyArrowPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from paths import REPO  # noqa: E402

SLUG = "tmem174-urate"
A = REPO / "analysis" / SLUG
R = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
FIG.mkdir(exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)
N = json.load(open(A / "numbers.json"))
L, P, D = N["lookups"], N["published"], N["derived"]
MAG, BLUE, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]
DASH = (0, (2, 2))

fig = new_figure(height_mm=108)

# ---- A: the locus and the protein
ax = mm_axes(fig, 6, 64, 50, 38)
ax.axis("off")
g171, g174 = P["genes"]["TMEM171"], P["genes"]["TMEM174"]
x0, x1 = 73_110_000, 73_185_000
ax.set_xlim(x0, x1)
ax.set_ylim(0, 10)
ax.plot([x0, x1], [7.6, 7.6], color=INK, lw=0.5)
for g, lab in ((g171, "TMEM171"), (g174, "TMEM174")):
    ax.add_patch(Rectangle((g["start"], 7.1), g["end"] - g["start"], 1.0, color=PAL["mid2"], ec=INK, lw=0.3))
    ax.text((g["start"] + g["end"]) / 2, 8.6, gene(lab), ha="center", va="bottom", fontsize=6)
rs = 73_135_655
ax.plot([rs, rs], [7.6, 6.3], color=INK, lw=0.4)
ax.scatter([rs], [6.3], s=10, color=GREY, ec=INK, lw=0.3, zorder=3)
ax.text(rs, 5.7, "rs17632159\n(common)", ha="center", va="top", fontsize=6)
# zoom lines from the TMEM174 gene to the protein bar below
px0, px1 = 73_130_000, 73_183_000
ax.plot([g174["start"], px0], [7.1, 3.0], color=PAL["mid"], lw=0.4)
ax.plot([g174["end"], px1], [7.1, 3.0], color=PAL["mid"], lw=0.4)
plen = g174["protein_length"]


def ppos(aa):
    return px0 + (px1 - px0) * aa / plen


ax.add_patch(Rectangle((px0, 2.2), px1 - px0, 0.8, color=PAL["light"], ec=INK, lw=0.3))
ax.text(px0, 1.6, "1", ha="center", va="top", fontsize=6)
ax.text(px1, 1.6, str(plen), ha="center", va="top", fontsize=6)
for name, col, dy, ha in (("T123I", MAG, -1, "right"), ("Y139N", BLUE, 1, "left")):
    aa = P["annotation"][name]["protein_start"]
    x = ppos(aa)
    ax.plot([x, x], [3.0, 4.3], color=INK, lw=0.4)
    ax.scatter([x], [4.3], s=12, color=col, ec=INK, lw=0.3, zorder=3)
    ax.text(x + dy * 600, 4.9, name, ha=ha, va="bottom", fontsize=6)
ax.text(px0 + (px1 - px0) / 2, 0.9, "TMEM174 protein", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-5, dy_mm=-3)  # aligned with the B and C letters (axes 2 mm taller)

# ---- B: where each variant is found (gnomAD exomes)
ax = mm_axes(fig, 86, 64, 26, 36)
style_axes(ax, grid=True)
G = pd.read_csv(R / "gnomad_af.tsv", sep="\t")
G = G[(G.data == "exome") & (G.group.isin(["fin", "nfe"]))]
rows = [("T123I", "fin", MAG), ("T123I", "nfe", MAG), ("Y139N", "fin", BLUE), ("Y139N", "nfe", BLUE)]
labs = []
for i, (v, g, c) in enumerate(rows):
    r = G[(G.variant == v) & (G.group == g)].iloc[0]
    y = -i - (0.5 if i >= 2 else 0)
    if r.ac > 0:
        ax.scatter([100 * r.af], [y], s=14, color=c, ec=INK, lw=0.3, zorder=3)
    else:
        ax.text(1.3e-5, y, f"0 of {int(r.an):,}", va="center", ha="left", fontsize=6,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    labs.append((y, f"{v}, {'Finnish' if g == 'fin' else 'other European'}"))
ax.set_xscale("log")
ax.set_xlim(1e-5, 1)
ax.set_xticks([1e-4, 1e-2, 1])
ax.set_xticklabels(["0.0001", "0.01", "1"])
ax.minorticks_off()
ax.set_yticks([y for y, _ in labs])
ax.set_yticklabels([s for _, s in labs])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(-4.0, 0.6)
ax.set_xlabel("Allele frequency, gnomAD exomes (%)")
panel_letter(fig, ax, "B", dx_mm=-27, dy_mm=-1)


def forest(ax, items, xlab, log=False):
    ys, labs = [], []
    y = 0
    for it in items:
        if it is None:
            y -= 0.5
            continue
        lab, r, col = it
        lo, hi, est = (r["OR_lo"], r["OR_hi"], r["OR"]) if log else (r["lo"], r["hi"], r["beta"])
        lc = PAL["ink2"] if col == GREY else col
        ax.plot([lo, hi], [y, y], color=lc, lw=0.9)
        ax.scatter([est], [y], s=12, color=col, ec=INK, lw=0.3, zorder=3)
        ys.append(y)
        labs.append(lab)
        y -= 1
    ax.axvline(1 if log else 0, color=INK, lw=0.5, ls=DASH)
    ax.set_yticks(ys)
    ax.set_yticklabels(labs)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(ys[-1] - 0.6, 0.6)
    ax.set_xlabel(xlab)


# ---- C: serum urate
ax = mm_axes(fig, 141, 64, 27, 36)
style_axes(ax)
ku, uu = L["kanta_urate"]["variants"], L["ukb_urate"]["variants"]
forest(ax, [("Y139N, UKB", uu["Y139N"], BLUE), ("T123I, FinnGen", ku["T123I"], MAG), None,
            ("Q141K, FinnGen", ku["ABCG2_Q141K"], GREY), ("rs17632159, FinnGen", ku["rs17632159"], GREY)],
       "Serum urate, SD per allele")
ax.set_xlim(-0.95, 0.35)
ax.set_xticks([-0.8, -0.4, 0, 0.3])
ax.set_xticklabels(["−0.8", "−0.4", "0", "0.3"])
panel_letter(fig, ax, "C", dx_mm=-25, dy_mm=-1)

# ---- D: gout in FinnGen
ax = mm_axes(fig, 30, 10, 28, 36)
style_axes(ax)
gs, gb = L["finngen_GOUT_STRICT"]["variants"], L["finngen_M13_GOUT"]["variants"]
forest(ax, [("T123I, strict gout", gs["T123I"], MAG), ("T123I, any gout", gb["T123I"], MAG), None,
            ("Q141K, strict gout", gs["ABCG2_Q141K"], GREY), ("Q141K, any gout", gb["ABCG2_Q141K"], GREY),
            ("rs17632159, strict gout", gs["rs17632159"], GREY), ("rs17632159, any gout", gb["rs17632159"], GREY)],
       "Odds ratio of gout (95% CI)", log=True)
ax.set_xscale("log")
ax.set_xlim(0.8, 3)
ax.set_xticks([1, 1.5, 2, 3])
ax.set_xticklabels(["1", "1.5", "2", "3"])
ax.minorticks_off()
panel_letter(fig, ax, "D", dx_mm=-27, dy_mm=-1)

# ---- E: serum phosphate
ax = mm_axes(fig, 88, 10, 26, 36)
style_axes(ax)
kp, up = L["kanta_phosphate"]["variants"], L["ukb_phosphate"]["variants"]
forest(ax, [("Y139N, UKB", up["Y139N"], BLUE), ("T123I, FinnGen", kp["T123I"], MAG), None,
            ("Q141K, FinnGen", kp["ABCG2_Q141K"], GREY), ("rs17632159, FinnGen", kp["rs17632159"], GREY)],
       "Serum phosphate, SD per allele")
ax.set_xlim(-0.3, 0.3)
ax.set_xticks([-0.2, 0, 0.2])
ax.set_xticklabels(["−0.2", "0", "0.2"])
panel_letter(fig, ax, "E", dx_mm=-25, dy_mm=-1)

# ---- F: gene-level burden in UK Biobank (Genebass)
ax = mm_axes(fig, 141, 10, 27, 36)
style_axes(ax)
GB = P["genebass"]
items = [("urate", "Urate"), ("phosphate", "Phosphate"), ("gout_icd", "Gout, records"), ("gout_selfreport", "Gout, self-report")]
ys, labs = [], []
for i, (k, lab) in enumerate(items):
    for j, (tag, col) in enumerate((("pLoF", PAL["mid2"]), ("missenseLC", PAL["violet_light"]))):
        y = -i - 0.36 * j
        ax.barh(y, -math.log10(GB[k][tag]["p_burden"]), height=0.32, color=col, ec=INK, lw=0.3)
    ys.append(-i - 0.18)
    labs.append(lab)
# P = 0.05 line, stopped below the legend so that it does not cross the legend text
ax.plot([-math.log10(0.05)] * 2, [-len(items) + 0.35, 0.12], color=INK, lw=0.5, ls=DASH)
ax.set_yticks(ys)
ax.set_yticklabels(labs)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 2)
ax.set_ylim(-len(items) + 0.35, 0.9)
ax.set_xlabel(r"$-\log_{10}$ P, gene burden")
ax.add_patch(Rectangle((0.92, 0.55), 0.1, 0.28, color=PAL["mid2"], ec=INK, lw=0.3))
ax.text(1.07, 0.69, "Truncating", va="center", ha="left", fontsize=6)
ax.add_patch(Rectangle((0.92, 0.17), 0.1, 0.28, color=PAL["violet_light"], ec=INK, lw=0.3))
ax.text(1.07, 0.31, "Missense", va="center", ha="left", fontsize=6)
panel_letter(fig, ax, "F", dx_mm=-25, dy_mm=-1)

audit_text(fig)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("figure written")
