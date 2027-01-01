"""Figure 1: the DRB1*13:02-DQB1*06:04 haplotype raises anti-IL-1 alpha IgG and lowers IL-1 alpha on Olink only.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/<slug>/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
C_OLINK, C_SOMA, C_BEAD, C_AB = PAL["blue"], PAL["magenta"], PAL["sage"], PAL["violet"]
GREY = PAL["mid"]

fig = new_figure(height_mm=122)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 4, 70, 50, 46)
ax.set_xlim(0, 100); ax.set_ylim(0, 92); ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-2.5, dy_mm=-1.0)


def igg(ax, x, y, s=1.0, color=C_AB, angle=0, lw=1.1):
    """A Y-shaped antibody with its stem at (x, y), pointing up (angle in degrees, 0 = up)."""
    t = np.deg2rad(angle)
    R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    pts = [((0, 0), (0, 5)), ((0, 5), (-3.2, 9)), ((0, 5), (3.2, 9))]
    for a, b in pts:
        a = R @ (np.array(a) * s); b = R @ (np.array(b) * s)
        ax.plot([x + a[0], x + b[0]], [y + a[1], y + b[1]], color=color, lw=lw, solid_capstyle="round")


# haplotype box and the antibody it raises
ax.add_patch(FancyBboxPatch((2, 76), 50, 10, boxstyle="round,pad=0.6,rounding_size=2", fc=PAL["violet_light"], ec="none"))
ax.text(27, 81, "DRB1*13:02–DQB1*06:04", ha="center", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((54, 81), (66, 81), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
igg(ax, 72, 75, s=1.0)
ax.text(87, 81, "anti-IL-1α\nIgG", ha="center", va="center", fontsize=6)
# two assay lanes
for y0, label, verdict, kind in [(46, "Olink: antibody pair", "lower", "olink"), (12, "SomaScan: aptamer", "unchanged", "soma")]:
    ax.text(2, y0 + 22, label, ha="left", va="center", fontsize=6)
    ax.add_patch(Circle((30, y0 + 6), 4.2, fc=PAL["wheat"], ec="none"))
    ax.text(30, y0 + 6, "IL-1α", ha="center", va="center", fontsize=5)
    igg(ax, 30, y0 + 19.5, s=0.9, angle=180)           # bound autoantibody on top
    if kind == "olink":
        igg(ax, 15, y0 + 6, s=0.9, color=C_OLINK, angle=-90)   # left assay antibody reaches IL-1 alpha
        igg(ax, 47, y0 + 6, s=0.9, color=C_OLINK, angle=90)    # right one cannot (epitope covered)
        ax.plot([36.5, 40.5], [y0 + 10, y0 + 14], color=INK, lw=0.6); ax.plot([36.5, 40.5], [y0 + 14, y0 + 10], color=INK, lw=0.6)
    else:
        xs = np.linspace(14, 25.5, 40)
        ax.plot(xs, y0 + 1 + 1.6 * np.sin((xs - 14) * 1.3), color=C_SOMA, lw=1.1, solid_capstyle="round")
    ax.add_patch(FancyArrowPatch((56, y0 + 6), (68, y0 + 6), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
    ax.text(71, y0 + 6, verdict, ha="left", va="center", fontsize=6)

# ---------------------------------------------------------------- B: antibody specificity at the tag
spec = pd.read_csv(RES / "antibody_specificity.tsv", sep="\t")
spec = spec.iloc[::-1].reset_index(drop=True)
ax = mm_axes(fig, 70, 72, 34, 42)
style_axes(ax)
cols = [C_AB if t == "IL1a" else GREY for t in spec["trait"]]
ax.barh(np.arange(len(spec)), spec["z_tag"], height=0.62, color=cols)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(np.arange(len(spec))); ax.set_yticklabels([f"anti-{x}" for x in spec["label"]])
ax.set_xlabel("Aligned z at the DRB1*13:02 tag")
ax.set_xlim(-3, 17); ax.set_xticks([0, 5, 10, 15])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "B", dx_mm=-17)

# ---------------------------------------------------------------- C: MHC-wide mirror (DBDS vs SCALLOP)
mm = pd.read_csv(RES / "mirror_scallop.tsv.gz", sep="\t")
ax = mm_axes(fig, 124, 72, 44, 42)
style_axes(ax)
tag = mm["r1302"] ** 2 >= 0.8
ax.scatter(mm.loc[~tag, "z_alt_ab"], mm.loc[~tag, "z_alt_pr"], s=1.2, color=GREY, lw=0, rasterized=True)
ax.scatter(mm.loc[tag, "z_alt_ab"], mm.loc[tag, "z_alt_pr"], s=4, color=C_AB, lw=0, rasterized=True)
ax.axhline(0, color=INK, lw=0.4); ax.axvline(0, color=INK, lw=0.4)
ax.set_xlabel("Anti-IL-1α IgG z (DBDS)")
ax.set_ylabel("Olink IL-1α z (SCALLOP)")
lim = 18
ax.set_xlim(-lim, lim); ax.set_ylim(-13, 13)
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3, color=C_AB, label="DRB1*13:02 tags"),
                   Line2D([], [], ls="", marker="o", ms=3, color=GREY, label="Other MHC SNPs")],
          loc="upper right", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------------------------------------------------------------- D: cross-allele (11 DRB1 alleles, UK Biobank)
ca = pd.read_csv(RES / "cross_allele.tsv", sep="\t")
ax = mm_axes(fig, 15, 10, 40, 44)
style_axes(ax)
c = [C_AB if a == "DRB1*13:02" else PAL["ink2"] for a in ca["allele"]]
ax.scatter(ca["z_antibody"], ca["z_il1a_ukb"], s=12, color=c, lw=0, zorder=3)
ax.axhline(0, color=INK, lw=0.4); ax.axvline(0, color=INK, lw=0.4)
offs = {"DRB1*13:02": (-0.9, 0.0, "right"), "DRB1*16:01": (0.6, 0.0, "left"), "DRB1*08:01": (-0.6, 0.2, "right"),
        "DRB1*10:01": (0.6, 0.2, "left"), "DRB1*03:01": (-0.2, 1.0, "center"), "DRB1*13:01": (0.0, -1.1, "center"),
        "DRB1*07:01": (0.5, 0.9, "left"), "DRB1*15:01": (-0.6, 0.0, "right"), "DRB1*01:01": (-0.6, 0.0, "right"),
        "DRB1*12:01": (0.6, 0.0, "left"), "DRB1*09:01": (-0.2, 1.0, "center")}
for _, r in ca.iterrows():
    dx, dy, ha = offs[r["allele"]]
    ax.text(r["z_antibody"] + dx, r["z_il1a_ukb"] + dy, r["allele"].replace("DRB1*", ""), fontsize=5, ha=ha, va="center")
ax.set_xlabel("Anti-IL-1α IgG z (DBDS)")
ax.set_ylabel("Olink IL-1α z (UK Biobank)")
ax.set_xlim(-9, 17); ax.set_ylim(-16.5, 6.5)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: platform contrast
plat = pd.read_csv(RES / "platform_tests.tsv", sep="\t").set_index("dataset")
order = [("LOYA_IL1A", "UK Biobank"), ("SCALLOP_IL1A", "SCALLOP"), ("SOREMEKUN_IL1A", "Uganda"),
         ("AGES_IL1A", "AGES"), ("INTERVAL_IL1A", "INTERVAL"), ("YANG_EUR_IL1A", "Knight ADRC"), ("KORA_IL1A", "KORA"),
         ("THAREJA_IL1A", "Qatar"), ("CAKIR_IL1A_early", "Pregnancy")]
ax = mm_axes(fig, 80, 10, 40, 44)
style_axes(ax)
ys = np.arange(len(order))[::-1].astype(float)
ys[3:] -= 0.6; ys[8:] -= 0.6
for y, (d, lab) in zip(ys, order):
    r = plat.loc[d]
    col = {"Olink": C_OLINK, "SomaScan": C_SOMA, "Bead immunoassay": C_BEAD}[r["platform"]]
    ax.plot([r["z_expected"], r["zbar"]], [y, y], color=PAL["light"], lw=1.6, zorder=1, solid_capstyle="round")
    ax.scatter([r["z_expected"]], [y], s=14, facecolor="white", edgecolor=col, lw=0.8, zorder=2)
    ax.scatter([r["zbar"]], [y], s=14, color=col, lw=0, zorder=3)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks(ys); ax.set_yticklabels([lab for _, lab in order])
ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.set_xlim(-16, 3); ax.set_xticks([-15, -10, -5, 0])
ax.set_xlabel("Mean aligned z at DRB1*13:02 tags")
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.5, color=C_OLINK, label="Olink"),
                   Line2D([], [], ls="", marker="o", ms=3.5, color=C_SOMA, label="SomaScan"),
                   Line2D([], [], ls="", marker="o", ms=3.5, color=C_BEAD, label="Bead assay"),
                   Line2D([], [], ls="", marker="o", ms=3.5, mfc="white", mec=PAL["ink2"], label="Expected if depleted")],
          loc="lower left", fontsize=5.5, bbox_to_anchor=(0.0, 0.0))
panel_letter(fig, ax, "E", dx_mm=-17)

# ---------------------------------------------------------------- F: IL-1 family in UK Biobank Olink data
fam = pd.read_csv(RES / "il1_family_ukb.tsv", sep="\t")
fam = fam[fam["cohort"] == "UK Biobank"].copy()
lab = {"IL1A": "IL-1α", "IL1B": "IL-1β", "IL1RN": "IL-1RA", "IL18": "IL-18", "IL18BP": "IL-18BP", "IL18R1": "IL-18R1",
       "IL18RAP": "IL-18RAP", "IL1R1": "IL-1R1", "IL1R2": "IL-1R2", "IL1RAP": "IL-1RAP", "IL1RL1": "IL-1RL1",
       "IL1RL2": "IL-1RL2", "IL33": "IL-33", "IL36A": "IL-36α", "IL36G": "IL-36γ"}
fam = pd.concat([fam[fam["protein"] == "IL1A"], fam[fam["protein"] != "IL1A"].sort_values("zbar")]).iloc[::-1]
ax = mm_axes(fig, 140, 10, 28, 44)
style_axes(ax)
ax.barh(np.arange(len(fam)), fam["zbar"], height=0.62,
        color=[C_OLINK if p == "IL1A" else GREY for p in fam["protein"]])
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(np.arange(len(fam))); ax.set_yticklabels([lab[p] for p in fam["protein"]], fontsize=5.5)
ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.set_xlim(-16, 4); ax.set_xticks([-15, -10, -5, 0])
ax.set_xlabel("Mean aligned z (UK Biobank)")
panel_letter(fig, ax, "F", dx_mm=-15)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "anti-il1a-olink"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("fig1 written")
