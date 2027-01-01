"""Figure 1: pantothenate rises and coenzyme A falls with age in mouse muscle and pancreas (reads results/ only)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "aged-muscle-coa"
LABEL = {"Muscle (Quad)": "Muscle", "Pancreas": "Pancreas", "Thymus": "Thymus", "Tongue": "Tongue",
         "Kidney": "Kidney", "Spleen": "Spleen", "Brain": "Brain", "Liver": "Liver", "Bladder": "Bladder",
         "Heart": "Heart", "Lung": "Lung", "Plasma": "Plasma"}
C_P, C_C = PAL["blue"], PAL["magenta"]
AGES = [3, 18, 21, 24]

mv = pd.read_csv(RES / "mouse_values.tsv", sep="\t")
mv = mv[mv.age >= 3]
R = pd.read_csv(RES / "organ_models.tsv", sep="\t").set_index("organ")
E = pd.read_csv(RES / "energy.tsv", sep="\t")
num = json.load(open(HERE / "numbers.json"))

fig = new_figure(height_mm=104)

# ---------------- A: schematic ----------------
ax = mm_axes(fig, 4, 56, 62, 42)
ax.set_xlim(0, 62)
ax.set_ylim(0, 42)
ax.axis("off")
steps = [(38.5, "Pantothenate (vitamin B5)"), (27.0, "4\u2032-Phosphopantothenate"), (15.5, "4\u2032-Phosphopantetheine"),
         (4.0, "Coenzyme A (CoA)")]
bx, bw, bh = 4, 33, 5.2
for y, lab in steps:
    face = PAL["blue_light"] if y == 38.5 else (PAL["magenta_light"] if y == 4.0 else PAL["faint"])
    ax.add_patch(FancyBboxPatch((bx, y - bh / 2), bw, bh, boxstyle="round,pad=0.2,rounding_size=1.0",
                                fc=face, ec=PAL["mid"], lw=0.5))
    ax.text(bx + bw / 2, y, lab, ha="center", va="center", fontsize=6)
enz = ["PANK", "PPCS, PPCDC", "COASY"]
for (y0, _), (y1, _), e in zip(steps[:-1], steps[1:], enz):
    ax.add_patch(FancyArrowPatch((bx + bw / 2, y0 - bh / 2 - 0.4), (bx + bw / 2, y1 + bh / 2 + 0.4),
                                 arrowstyle="-|>", mutation_scale=6, lw=0.6, color=PAL["ink2"]))
    ax.text(bx + bw / 2 + 1.5, (y0 + y1) / 2, e, ha="left", va="center", fontsize=6)
# up / down marks for the aged muscle and pancreas
ax.annotate("", xy=(bx + bw + 4.2, 41.0), xytext=(bx + bw + 4.2, 36.0),
            arrowprops=dict(arrowstyle="-|>", color=C_P, lw=1.2, mutation_scale=7))
ax.text(bx + bw + 6.2, 38.5, "rises with age", ha="left", va="center", fontsize=6)
ax.annotate("", xy=(bx + bw + 4.2, 1.5), xytext=(bx + bw + 4.2, 6.5),
            arrowprops=dict(arrowstyle="-|>", color=C_C, lw=1.2, mutation_scale=7))
ax.text(bx + bw + 6.2, 4.0, "falls with age", ha="left", va="center", fontsize=6)
# bypass entry
ax.add_patch(FancyArrowPatch((bx + bw + 12.0, 21.0), (bx + bw + 0.8, 15.9), arrowstyle="-|>", mutation_scale=6,
                             lw=0.6, color=PAL["ink2"], linestyle=(0, (2, 1.5)), connectionstyle="arc3,rad=0.25"))
ax.text(bx + bw + 5.0, 24.6, "supplement that\nbypasses PANK", ha="left", va="center", fontsize=6, linespacing=1.1)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=-2)


def trajectory(ax, organ, letter, ylim):
    g = mv[mv.organ == organ]
    rng = np.random.default_rng(1)
    for col, c, dx in (("log2_panto", C_P, -0.45), ("log2_coa", C_C, 0.45)):
        base = g.loc[g.age == 3, col].mean()
        means, lo, hi = [], [], []
        for a in AGES:
            v = g.loc[g.age == a, col].dropna() - base
            ax.scatter(a + dx + rng.uniform(-0.25, 0.25, len(v)), v, s=3, color=c, alpha=0.45, lw=0, zorder=2)
            hw = v.std(ddof=1) / np.sqrt(len(v)) * stats.t.ppf(0.975, len(v) - 1)   # half-width of the 95% t interval
            means.append(v.mean())
            lo.append(v.mean() - hw)
            hi.append(v.mean() + hw)
        xs = np.array(AGES) + dx
        ax.plot(xs, means, color=c, lw=0.9, zorder=3)
        ax.errorbar(xs, means, yerr=[np.array(means) - lo, np.array(hi) - means], fmt="o", ms=2.6, color=c,
                    mec="white", mew=0.3, elinewidth=0.6, capsize=0, zorder=4)
    ax.axhline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.set_xticks(AGES)
    ax.set_xlim(0.5, 26.5)
    ax.set_ylim(*ylim)
    ax.set_xlabel("Age (months)")
    style_axes(ax)
    panel_letter(fig, ax, letter)


ax_b = mm_axes(fig, 78, 60, 39, 36)
trajectory(ax_b, "Muscle (Quad)", "B", (-4.3, 2.6))
ax_b.set_ylabel("log2 change from 3 months")
ax_b.text(1.5, 2.55, "Muscle", ha="left", va="top", fontsize=7)
ax_b.plot([], [], color=C_P, marker="o", ms=2.6, lw=0.9, label="Pantothenate")
ax_b.plot([], [], color=C_C, marker="o", ms=2.6, lw=0.9, label="CoA")
ax_b.legend(loc="lower left", fontsize=6, borderaxespad=0.1)

ax_c = mm_axes(fig, 128, 60, 39, 36)
trajectory(ax_c, "Pancreas", "C", (-4.3, 2.6))
ax_c.text(1.5, 2.55, "Pancreas", ha="left", va="top", fontsize=7)
ax_c.set_yticklabels([])

# ---------------- D: organ scatter ----------------
ax = mm_axes(fig, 12, 10, 46, 36)
solid = R.drop(index="Plasma")
both = set(num["summary"]["both_arms_organs"])
off = {"Muscle": (0.4, -0.3, "left"), "Pancreas": (-0.1, 0.85, "center"), "Thymus": (0.3, -0.75, "left"),
       "Tongue": (0.3, -0.5, "left"), "Kidney": (0.35, 0.0, "left"), "Spleen": (0.0, -0.85, "center"),
       "Brain": (-0.35, 0.45, "right"), "Liver": (0.35, 0.3, "left"), "Bladder": (0.0, -0.85, "center"),
       "Heart": (0.35, 0.3, "left"), "Lung": (0.35, 0.3, "left")}
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=1)
for v in (-2, 2):
    ax.axhline(v, color=PAL["light"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.axvline(v, color=PAL["light"], lw=0.5, ls=(0, (2, 2)), zorder=1)
for o, r in solid.iterrows():
    lab = LABEL[o]
    c = PAL["violet"] if lab in both else PAL["mid"]
    ax.scatter(r.panto_raw_t, r.coa_raw_t, s=14, color=c, ec="white", lw=0.3, zorder=3)
    dx, dy, ha = off[lab]
    ax.text(r.panto_raw_t + dx, r.coa_raw_t + dy, lab, ha=ha, va="center", fontsize=6)
ax.set_xlim(-4.2, 9.2)
ax.set_ylim(-13.5, 1.8)
ax.set_xlabel("Pantothenate age t")
ax.set_ylabel("CoA age t")
style_axes(ax)
panel_letter(fig, ax, "D")

# ---------------- E: plasma pantothenate ----------------
ax = mm_axes(fig, 72, 10, 30, 36)
pl = mv[mv.organ == "Plasma"]
rng = np.random.default_rng(2)
base = pl.loc[pl.age == 3, "log2_panto"].mean()
means = []
for a in AGES:
    v = pl.loc[pl.age == a, "log2_panto"] - base
    ax.scatter(a + rng.uniform(-0.6, 0.6, len(v)), v, s=3, color=C_P, alpha=0.45, lw=0, zorder=2)
    hw = v.std(ddof=1) / np.sqrt(len(v)) * stats.t.ppf(0.975, len(v) - 1)   # half-width of the 95% t interval
    ax.errorbar(a, v.mean(), yerr=hw, fmt="o", ms=2.6, color=C_P, mec="white", mew=0.3, elinewidth=0.6,
                capsize=0, zorder=4)
    means.append(v.mean())
ax.plot(AGES, means, color=C_P, lw=0.9, zorder=3)
ax.axhline(0, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_xticks(AGES)
ax.set_xlim(0.5, 26.5)
ax.set_ylim(-4.3, 2.6)
ax.set_xlabel("Age (months)")
ax.set_ylabel("log2 change from 3 months")
ax.text(1.5, 2.55, "Plasma pantothenate", ha="left", va="top", fontsize=7)
style_axes(ax)
panel_letter(fig, ax, "E")

# ---------------- F: energy metabolites ----------------
ax = mm_axes(fig, 128, 10, 40, 36)
mets = [("Coenzyme A", "CoA"), ("Pantothenic acid", "Pantothenate"), ("Phosphocreatine", "Phosphocreatine"),
        ("ATP", "ATP"), ("GTP", "GTP"), ("NADH", "NADH")]
y = np.arange(len(mets))[::-1]
handles = []
for k, (organ, c, dy) in enumerate((("Muscle (Quad)", PAL["ink2"], 0.19), ("Pancreas", PAL["mid"], -0.19))):
    sub = E[E.organ == organ].set_index("metabolite")
    vals = [sub.at[m, "age_t_med"] for m, _ in mets]
    for yi, v in zip(y, vals):
        if np.isfinite(v):
            ax.barh(yi + dy, v, height=0.36, color=c, lw=0, zorder=2)
    handles.append(Patch(color=c, label=LABEL[organ]))
ax.axvline(0, color=PAL["ink"], lw=0.5, zorder=3)
for v in (-2, 2):
    ax.axvline(v, color=PAL["light"], lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_yticks(y)
ax.set_yticklabels([lab for _, lab in mets])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-11, 7)
ax.set_xlabel("Age t (median-normalized)")
ax.legend(handles=handles, loc="upper right", fontsize=6, borderaxespad=0.1)
style_axes(ax)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "F", dx_mm=-17)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig1.png")
print("wrote", out)
