"""Figure 1: DRB1*13:02 raises anti-IL-1alpha IgG and DRB1*13:01 lowers it, yet both protect equally against
rheumatoid arthritis; across alleles antibody level does not track RA risk; the DRB1*13:02 tag lowers autoimmune
diseases but not IL-1-driven or coronary disease.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/<slug>/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
C02, C01, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: the argument
ax = mm_axes(fig, 3, 62, 60, 44)
ax.set_xlim(0, 100); ax.set_ylim(0, 80); ax.axis("off")
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=-1.5)
for y, name, fill, ab in [(56, "DRB1*13:02", PAL["magenta_light"], "more anti-IL-1α"),
                          (22, "DRB1*13:01", PAL["blue_light"], "less anti-IL-1α")]:
    ax.add_patch(FancyBboxPatch((2, y - 6), 30, 12, boxstyle="round,pad=0.4,rounding_size=2", fc=fill, ec="none"))
    ax.text(17, y, name, ha="center", va="center", fontsize=6)
    ax.add_patch(FancyArrowPatch((34, y + 3), (52, y + 9), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
    ax.text(54, y + 9, ab, ha="left", va="center", fontsize=6)
    ax.add_patch(FancyArrowPatch((34, y - 3), (52, y - 9), arrowstyle="-|>", mutation_scale=6, color=INK, lw=0.6))
    ax.text(54, y - 9, "lower RA risk", ha="left", va="center", fontsize=6)

# ---------------------------------------------------------------- B: antibody effect per allele
ax = mm_axes(fig, 76, 66, 26, 38)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-11, dy_mm=0.5)
c = N["contrast"]
vals = [c["antibody_1302"], c["antibody_1301"]]
ax.bar([0, 1], vals, width=0.6, color=[C02, C01], lw=0)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks([0, 1]); ax.set_xticklabels(["13:02", "13:01"])
ax.tick_params(axis="x", length=0)
ax.spines["bottom"].set_visible(False)
ax.set_xlim(-0.6, 1.6); ax.set_ylim(-0.3, 0.6)
ax.set_ylabel("Anti-IL-1α IgG (SD per allele)")
ax.set_xlabel("DRB1 allele")

# ---------------------------------------------------------------- C: RA log OR for the two alleles in two cohorts
ax = mm_axes(fig, 120, 66, 46, 38)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-12, dy_mm=0.5)
for xi, cohort, filled in [(0, "finngen", True), (1, "panukb", False)]:
    k = c[cohort]
    for dx, key, col in [(-0.13, "1302", C02), (0.13, "1301", C01)]:
        b, se = k[f"ra_{key}"], k[f"se_{key}"]
        ax.plot([xi + dx] * 2, [b - 1.96 * se, b + 1.96 * se], color=col, lw=0.8, solid_capstyle="butt")
        ax.scatter([xi + dx], [b], s=16, facecolor=col if filled else "white", edgecolor=col, lw=0.8, zorder=3)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks([0, 1]); ax.set_xticklabels(["FinnGen", "UK Biobank"])
ax.tick_params(axis="x", length=0)
ax.spines["bottom"].set_visible(False)
ax.set_xlim(-0.5, 1.5); ax.set_ylim(-0.6, 0.05)
ax.set_ylabel("RA log OR per allele")
ax.legend(handles=[Line2D([], [], marker="o", ls="none", color=C02, markersize=4, label="DRB1*13:02 tag"),
                   Line2D([], [], marker="o", ls="none", color=C01, markersize=4, label="DRB1*13:01 tag")],
          loc="lower right", bbox_to_anchor=(1.02, -0.02))

# ---------------------------------------------------------------- D: across alleles
ax = mm_axes(fig, 15, 10, 52, 40)
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-12, dy_mm=0.5)
ar = pd.read_csv(RES / "allele_ra.tsv", sep="\t")
ar = ar[ar["in_finngen"] & ar["same_id"]].copy()
u = ar.drop_duplicates("tag")
hi = {"DQB1*06:04": C02, "DRB1*13:01": C01}
for r in u.itertuples(index=False):
    col = hi.get(r.allele, GREY)
    ax.scatter([r.aligned_z], [r.ra_beta], s=14, color=col, lw=0, zorder=3 if r.allele in hi else 2)
labels = {"DQB1*06:04": ("DQB1*06:04\n(13:02 haplotype)", (-1.0, 0.06), "right"),
          "DRB1*13:01": ("DRB1*13:01", (0.0, -0.075), "center"),
          "DQB1*03:02": ("DQB1*03:02", (0.6, 0.0), "left"),
          "DRB1*03:01": ("DRB1*03:01", (-0.5, 0.063), "left")}
for a, (txt, (dx, dy), ha) in labels.items():
    r = u[u["allele"].isin([a])]
    if r.empty:
        r = ar[ar["allele"] == a]
    r = r.iloc[0]
    ax.text(r.aligned_z + dx, r.ra_beta + dy, txt, ha=ha, va="center", fontsize=5.5)
ax.axhline(0, color=INK, lw=0.5)
ax.set_xlim(-9, 17); ax.set_ylim(-0.65, 0.65)
ax.set_xlabel("Anti-IL-1α IgG, z of best tag")
ax.set_ylabel("RA log OR per allele (FinnGen)")

# ---------------------------------------------------------------- E: the DRB1*13:02 tag across diseases
ax = mm_axes(fig, 113, 10, 55, 42)
style_axes(ax)
panel_letter(fig, ax, "E", dx_mm=-37, dy_mm=-1.5)
rows = [("Rheumatoid arthritis", "M13_RHEUMA", "714.1"), ("Ulcerative colitis", "K11_UC_STRICT2", "555.2"),
        ("Psoriasis", "L12_PSORIASIS", "696.4"), ("Gout", "M13_GOUT", "274.1"),
        ("Hidradenitis suppurativa", "L12_HIDRADENITISSUP", "705.3"), ("Pericarditis", "I9_PERICARD", "420.2"),
        ("Coronary disease", "I9_CHD", "411"), ("Myocardial infarction", "I9_MI_STRICT", "411.2")]
XL = (-0.75, 0.95)
for i, (name, ep, code) in enumerate(rows):
    y = len(rows) - 1 - i
    for dy, src, key, filled in [(0.17, "finngen", ep, True), (-0.17, "panukb", code, False)]:
        v = N[src][key]["rs7451882"]
        b, se = v["beta"], v["se"]
        lo, hi_ = b - 1.96 * se, b + 1.96 * se
        ax.plot([max(lo, XL[0]), min(hi_, XL[1])], [y + dy] * 2, color=C02, lw=0.8, solid_capstyle="butt")
        if hi_ > XL[1]:
            ax.annotate("", xy=(XL[1], y + dy), xytext=(XL[1] - 0.06, y + dy),
                        arrowprops=dict(arrowstyle="-|>", color=C02, lw=0.8, mutation_scale=5))
        ax.scatter([b], [y + dy], s=12, facecolor=C02 if filled else "white", edgecolor=C02, lw=0.8, zorder=3)
for yb in [4.5, 1.5]:
    ax.axhline(yb, color=PAL["light"], lw=0.5)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(*XL); ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Log OR per DRB1*13:02 tag allele")
ax.legend(handles=[Line2D([], [], marker="o", ls="none", color=C02, markersize=3.5, label="FinnGen"),
                   Line2D([], [], marker="o", ls="none", markerfacecolor="white", markeredgecolor=C02,
                          markersize=3.5, label="UK Biobank")],
          loc="lower right", bbox_to_anchor=(1.02, 0.0))

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("fig1 written")
