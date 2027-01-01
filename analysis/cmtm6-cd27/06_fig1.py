"""Figure 1: CMTM6 Thr91Ala raises CD27 staining on memory B cells in two cohorts, specifically, and like real trans
biology across two different CD27 stains."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "cmtm6-cd27"
num = json.load(open(HERE / "numbers.json"))
o = pd.read_csv(RES / "orru_effects.tsv", sep="\t")
bv = pd.read_csv(RES / "bv_rs35574803_all.tsv", sep="\t")
moved = pd.read_csv(RES / "bv_moved_per_lead.tsv", sep="\t")
cm = o[o.variant == "rs35574803"]
Z = 1.959964
C_ORRU, C_BV, C_T, C_OTHER = PAL["blue"], PAL["magenta"], PAL["violet"], PAL["mid"]

fig = new_figure(height_mm=112)

# ---------- A: schematic ----------
ax = mm_axes(fig, 2, 62, 50, 44)
ax.set_xlim(0, 50)
ax.set_ylim(0, 44)
ax.axis("off")
ax.add_patch(Rectangle((0, 20), 50, 4.5, color=PAL["wheat"], lw=0, zorder=0))


def receptor(x, n, col, label):
    for i in range(n):
        ax.add_patch(Ellipse((x, 26.6 + 2.9 * i), 4.2, 2.8, color=col, lw=0, zorder=2))
    ax.add_patch(Rectangle((x - 0.45, 18.5), 0.9, 8, color=col, lw=0, zorder=1))
    ax.text(x, 27.5 + 2.9 * n, label, fontsize=6, ha="center", va="bottom")


receptor(9, 2, PAL["sage"], "PD-L1")
receptor(41, 3, C_ORRU, "CD27")
for i, dx in enumerate((-2.2, -0.75, 0.75, 2.2)):
    ax.add_patch(FancyBboxPatch((25 + dx - 0.55, 19.2), 1.1, 6.1, boxstyle="round,pad=0,rounding_size=0.5",
                                color=PAL["violet_mid"], lw=0, zorder=2))
ax.text(25, 16.4, "CMTM6\nThr91Ala", fontsize=6, ha="center", va="top", linespacing=1.1)
ax.add_patch(Circle((24.25, 22.2), 0.8, color=PAL["red"], lw=0, zorder=3))
ax.add_patch(FancyArrowPatch((21.5, 28.0), (12.0, 28.5), arrowstyle="-|>", mutation_scale=6, lw=0.6,
                             color=PAL["ink2"], connectionstyle="arc3,rad=0.25"))
ax.add_patch(FancyArrowPatch((28.5, 28.0), (38.0, 28.5), arrowstyle="-|>", mutation_scale=6, lw=0.6,
                             color=PAL["ink2"], linestyle=(0, (2, 1.5)), connectionstyle="arc3,rad=-0.25"))
ax.text(16.5, 32.2, "known", fontsize=6, ha="center")
ax.text(33.5, 32.2, "proposed", fontsize=6, ha="center")
ax.add_patch(Circle((9, 7), 4.2, color=PAL["light"], lw=0, zorder=0))
ax.text(9, 7, "Lysosome", fontsize=6, ha="center", va="center")
ax.add_patch(FancyArrowPatch((9, 17.8), (9, 11.6), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=PAL["mid"]))
ax.add_patch(FancyArrowPatch((41, 17.8), (41, 11.6), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=PAL["mid"],
                             linestyle=(0, (2, 1.5))))
ax.add_patch(Circle((41, 7), 4.2, color=PAL["light"], lw=0, zorder=0))
ax.text(41, 7, "Lysosome", fontsize=6, ha="center", va="center")
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)

# ---------- B: forest plot of CD27 effects ----------
rows = [("Orru", "CD27 on CD24+ CD27+ B cell", "CD24+ CD27+ B"),
        ("Orru", "CD27 on memory B cell", "Memory B"),
        ("Orru", "CD27 on unswitched memory B cell", "Unswitched memory B"),
        ("Orru", "CD27 on IgD+ CD38- unswitched memory B cell", "IgD+ CD38− unswitched memory B"),
        ("Orru", "CD27 on switched memory B cell", "Switched memory B"),
        ("Orru", "CD27 on IgD- CD38dim B cell", "IgD− CD38dim B"),
        ("Orru", "CD27 on IgD- CD38- B cell", "IgD− CD38− B"),
        ("Orru", "CD27 on IgD+ CD24+ B cell", "IgD+ CD24+ B"),
        ("Orru", "CD27 on IgD- CD38+ B cell", "IgD− CD38+ B"),
        ("Orru", "CD27 on CD20- CD38- B cell", "CD20− CD38− B"),
        ("Orru", "CD27 on CD20- B cell", "CD20− B"),
        ("Orru", "CD27 on Plasma Blast-Plasma Cell", "Plasmablasts and plasma cells"),
        ("Orru", "CD27 on T cell", "T cells"),
        ("BV", "CD27 in pre-switch memory B", "Pre-switch memory B"),
        ("BV", "CD27 in switched memory B", "Switched memory B"),
        ("BV", "CD27 in plasmablasts", "Plasmablasts")]
ax = mm_axes(fig, 94, 62, 30, 44)
style_axes(ax)
ys, labels = [], []
y = 0
for i, (cohort, trait, lab) in enumerate(rows):
    if i == 13:
        y += 0.8
    if cohort == "Orru":
        r = cm[cm.trait == trait].iloc[0]
        b, se = r.beta, r.se
    else:
        r = bv[bv.trait == trait].iloc[0]
        from scipy.stats import norm
        b = r.beta
        se = abs(b) / norm.isf(r.p / 2)
    col = C_T if trait == "CD27 on T cell" else (C_ORRU if cohort == "Orru" else C_BV)
    ax.plot([b - Z * se, b + Z * se], [y, y], color=col, lw=0.8, solid_capstyle="butt")
    ax.scatter([b], [y], s=9, color=col, lw=0, zorder=3)
    ys.append(y)
    labels.append(lab)
    y += 1
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_yticks(ys)
ax.set_yticklabels(labels, fontsize=5.5)
ax.set_ylim(y - 0.4, -0.6)
ax.set_xlim(-0.25, 1.15)
ax.set_xticks([0, 0.5, 1])
ax.set_xlabel("CD27 effect of Ala91 (SD)")
ax.tick_params(axis="y", length=0, pad=2)
ax.text(1.17, 6.0, "Sardinia", fontsize=6, ha="left", va="center", rotation=270, clip_on=False)
ax.text(1.17, 14.8, "Sweden", fontsize=6, ha="left", va="center", rotation=270, clip_on=False)
panel_letter(fig, ax, "B", dx_mm=-39)

# ---------- C: all 1,005 BloodVariome traits at Ala91 ----------
ax = mm_axes(fig, 140, 62, 29, 44)
style_axes(ax)
lp = -np.log10(bv.p.clip(lower=1e-300))
is27 = bv.trait.str.startswith("CD27 in")
isexh = bv.trait.str.startswith("Exhausted B")
oth = ~(is27 | isexh)
ax.scatter(bv.beta[oth], lp[oth], s=3, color=C_OTHER, lw=0, zorder=1)
ax.scatter(bv.beta[isexh], lp[isexh], s=6, color=PAL["violet"], lw=0, zorder=2)
ax.scatter(bv.beta[is27], lp[is27], s=8, color=C_BV, lw=0, zorder=3)
ax.axhline(-np.log10(0.05 / num["bv_n_traits"]), color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))   # Bonferroni line
ax.set_xlim(-0.5, 1.0)
ax.set_ylim(0, 42)
ax.set_xlabel("Effect of Ala91 (SD)")
ax.set_ylabel("−log$_{10}$ P")
r = bv[bv.trait == "CD27 in pre-switch memory B"].iloc[0]
ax.annotate("CD27, pre-switch\nmemory B", (r.beta, -np.log10(r.p)), xytext=(-4, -1), textcoords="offset points",
            fontsize=5.5, ha="right", va="center")
r = bv[bv.trait == "CD27 in switched memory B"].iloc[0]
ax.annotate("CD27, switched\nmemory B", (r.beta, -np.log10(r.p)), xytext=(-4, -2), textcoords="offset points",
            fontsize=5.5, ha="right", va="center")
r = bv[bv.trait == "Exhausted B % of B"].iloc[0]
ax.annotate("IgD− CD27− B\n(% of B cells)", (r.beta, -np.log10(r.p)), xytext=(5, 3), textcoords="offset points",
            fontsize=5.5, ha="left", va="bottom")
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------- D: traits moved per BloodVariome lead variant ----------
ax = mm_axes(fig, 14, 10, 34, 36)
style_axes(ax)
nm = moved.n_moved.to_numpy()
bins = np.array([0.5, 1.5, 2.5, 3.5, 4.5, 6.5, 9.5, 13.5, 19.5, 28.5, 42.5, 63.5, 95.5, 142.5, 213.5, 320.5, 480.5])
ax.hist(nm, bins=bins, color=PAL["mid2"], lw=0)
ax.set_xscale("log")
ax.set_xlim(0.5, 480.5)
ax.set_ylim(0, 44)
ax.axvline(num["bv_cmtm6_moved"], color=C_BV, lw=1.0)
ax.axvline(num["bv_lead_median_moved"], color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.text(num["bv_cmtm6_moved"] * 1.1, 43, gene("CMTM6"), fontsize=6, ha="left", va="top")
ax.text(num["bv_lead_median_moved"] * 1.1, 38.5, "median", fontsize=6, ha="left", va="top")
ax.set_xticks([1, 10, 100])
ax.set_xticklabels(["1", "10", "100"])
ax.set_xlabel("Traits moved per lead variant")
ax.set_ylabel("Lead variants")
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------- E: other markers on the same cells ----------
ax = mm_axes(fig, 66, 10, 40, 36)
style_axes(ax)
groups = [("CD27, memory B gates", cm[cm.trait.isin([r[1] for r in rows[:8]])].beta, C_ORRU),
          ("Other B-cell markers", cm[cm.group == "bmarker"].beta, C_OTHER),
          ("IgD on B cells", cm[cm.group == "igd"].beta, C_OTHER),
          ("CD3 on T cells", cm[cm.group == "cd3"].beta, C_OTHER),
          ("CD27, memory B gates ", bv[bv.trait.isin(["CD27 in pre-switch memory B",
                                                      "CD27 in switched memory B"])].beta, C_BV),
          ("Other markers, same gates", bv[bv.trait.isin(
              ["CD19 in pre-switch memory B", "CD19 in switched memory B", "CD45 in pre-switch memory B",
               "CD45 in switched memory B", "HLADR in pre-switch memory B", "HLADR in switched memory B",
               "IgD in pre-switch memory B"])].beta, C_OTHER)]
rng = np.random.default_rng(1)
for i, (lab, vals, col) in enumerate(groups):
    yy = i + (0.6 if i >= 4 else 0)
    v = np.asarray(vals, float)
    jit = rng.uniform(-0.18, 0.18, len(v))
    ax.scatter(v, yy + jit, s=5, color=col, lw=0, zorder=2)
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_yticks([i + (0.6 if i >= 4 else 0) for i in range(len(groups))])
ax.set_yticklabels([g[0].strip() for g in groups], fontsize=5.5)
ax.set_ylim(len(groups) + 0.1, -0.6)
ax.set_xlim(-0.3, 1.05)
ax.set_xticks([0, 0.5, 1])
ax.set_xlabel("Effect of Ala91 (SD)")
ax.tick_params(axis="y", length=0, pad=2)
ax.text(1.08, 1.5, "Sardinia", fontsize=6, ha="left", va="center", rotation=270, clip_on=False)
ax.text(1.08, 5.1, "Sweden", fontsize=6, ha="left", va="center", rotation=270, clip_on=False)
panel_letter(fig, ax, "E", dx_mm=-33)

# ---------- F: the two cohorts' CD27 stains (switched memory B) at four variants ----------
ax = mm_axes(fig, 129, 10, 36, 36)
style_axes(ax)
pts = [("CMTM6 Ala91", num["orru_sw_beta"], num["bv_sw_beta"], C_ORRU, (-4, 5), "right"),
       ("CD40 variant", num["orru_cd40_sw_beta"], num["bv_cd40_sw_beta"], PAL["sage"], (-5, 1), "right"),
       ("CD27 missense", num["orru_cd27mis_sw_beta"], num["bv_cd27mis_sw_beta"], PAL["dusty"], (5, 0), "left"),
       ("FCGR2A His131", num["orru_fcgr2a_sw_beta"], num["bv_fcgr2a_sw_beta"], PAL["red"], (5, -5), "left")]
ax.plot([-1, 1], [-1, 1], color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
for lab, x, yv, col, off, ha in pts:
    ax.scatter([x], [yv], s=16, color=col, lw=0, zorder=3)
    g, rest = lab.split(" ", 1)
    ax.annotate(f"{gene(g)} {rest}", (x, yv), xytext=off, textcoords="offset points", fontsize=5.5, ha=ha,
                va="center")
ax.set_xlim(-1.0, 1.0)
ax.set_ylim(-1.0, 1.0)
ax.set_xticks([-1, -0.5, 0, 0.5, 1])
ax.set_yticks([-1, -0.5, 0, 0.5, 1])
ax.set_xlabel("Sardinia, CD27 effect (SD)")
ax.set_ylabel("Sweden, CD27 effect (SD)")
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
