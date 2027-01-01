"""Figure 1: about a third of US cancer deaths arise in replaceable lineages, but cancers with a surface antigen absent
from vital tissues and present in most tumors account for about 10-20%.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import REPO, HERE, RES, FIG, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, gene, audit_text, save  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
D, C = N["deaths"], N["census"]
SC = pd.read_csv(RES / "final_scenarios.tsv", sep="\t")
SITES = pd.read_csv(RES / "scenario_sites.tsv", sep="\t")
GREY, GREY_L, MAG, MAG_L, BLUE = PAL["mid"], PAL["light"], PAL["magenta"], PAL["magenta_light"], PAL["blue"]

fig = new_figure(118)

# ------------------------------------------------------------------ (A) from all deaths to covered deaths
ax = mm_axes(fig, 6, 68, 72, 40)
ax.set_xlim(0, 100)
ax.set_ylim(0, 40)
ax.axis("off")
total = D["acs2026_total"]
rows = [(100.0, GREY_L, "All US cancer deaths, 2026", f"{total:,}"),
        (C["calibrated_variant_ceiling_pct"], GREY, "In ablatable, replaceable lineages",
         f"{D['map_ceiling_pct']:.0f}–{D['card_ceiling_pct']:.0f}%"),
        (C["calibrated_variant_pct"], MAG, "With a lineage surface antigen absent from\nvital tissues and present in most tumors",
         f"about {C['claim_range_pct'][0]}–{C['claim_range_pct'][1]}%")]
ys = [32, 19, 6]
for (w, col, lab, val), y in zip(rows, ys):
    ax.add_patch(Rectangle((0, y), w, 4.2, fc=col, ec="none"))
    ax.text(0, y + 5.4, lab, ha="left", va="bottom", fontsize=6)
    xe = C["cldn18_high_pct"] if col == MAG else w
    ax.text(xe + 1.5 if w < 80 else 98.5, y + 2.1, val, ha="left" if w < 80 else "right", va="center", fontsize=6)
# CLDN18.2 extension of the covered bar (pancreas, 40.4% eligibility)
ax.add_patch(Rectangle((C["calibrated_variant_pct"], ys[2]), C["cldn18_high_pct"] - C["calibrated_variant_pct"], 4.2,
                       fc=MAG_L, ec="white", hatch="//////", lw=0))
panel_letter(fig, ax, "A", dx_mm=-5)

# ------------------------------------------------------------------ (B) deaths by lineage and deaths covered
ax = mm_axes(fig, 104, 68, 64, 42)
style_axes(ax)
g = SITES[SITES.scenario == "S3_calibrated_variant"].groupby("group")[["deaths", "covered"]].sum()
g = g.sort_values("deaths", ascending=True)
y = np.arange(len(g))
ax.barh(y, g["deaths"] / 1000, height=0.66, color=GREY_L, lw=0, zorder=2)
ax.barh(y, g["covered"] / 1000, height=0.66, color=MAG, lw=0, zorder=3)
ip = list(g.index).index("Pancreas")
extra = C["pancreas_cldn18_high_covered"] - g.loc["Pancreas", "covered"]
ax.barh(ip, extra / 1000, left=g.loc["Pancreas", "covered"] / 1000, height=0.66, color=MAG_L, lw=0, zorder=3,
        hatch="//////", edgecolor="white")
for i, (k, v) in enumerate(g.iterrows()):
    ax.text(v.deaths / 1000 + 0.8, i, f"{100 * v.covered / v.deaths:.0f}%", va="center", ha="left", fontsize=5.5)
ax.set_yticks(y)
ax.set_yticklabels(list(g.index))
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(fc=MAG, lw=0, label="Covered"),
                   Patch(fc=MAG_L, ec="white", hatch="//////", lw=0, label="Covered if CLDN18.2 counts"),
                   Patch(fc=GREY_L, lw=0, label="Not covered")], loc="lower right", bbox_to_anchor=(1.0, 0.02))
ax.tick_params(axis="y", length=0)
ax.set_xlabel("US cancer deaths, 2026 (thousands)")
ax.set_xlim(0, 60)
ax.set_ylim(-0.6, len(g) - 0.4)
panel_letter(fig, ax, "B", dx_mm=-26)

# ------------------------------------------------------------------ (C) best qualifying antigen per solid cancer
ax = mm_axes(fig, 30, 12, 58, 40)
style_axes(ax)
s3 = SITES[SITES.scenario == "S3_calibrated_variant"].set_index("site")
order = ["Prostate", "Melanoma of the skin", "Testis", "Stomach", "Uterine corpus", "Ovary", "Pancreas", "Breast",
         "Uterine cervix", "Thyroid"]
labels = {"Melanoma of the skin": "Melanoma (metastases)", "Uterine corpus": "Uterine corpus",
          "Uterine cervix": "Uterine cervix"}
ph = pd.read_csv(RES / "tumor_intrinsic.tsv", sep="\t", dtype={"code": str})
fail = {"Thyroid": ("TSHR", float(ph[(ph.cohort == "THCA") & (ph.gene == "TSHR")].frac_pos.iloc[0])),
        "Pancreas": ("CLDN18", float(ph[(ph.cohort == "PAAD") & (ph.gene == "CLDN18")].frac_pos.iloc[0]))}
yy = np.arange(len(order))[::-1]
for yi, site in zip(yy, order):
    f = s3.loc[site, "frac"] * 100
    gname = s3.loc[site, "gene"]
    ax.plot([0, 100], [yi, yi], color=PAL["faint"], lw=0.6, zorder=1)
    if isinstance(gname, str) and gname:
        ax.scatter([f], [yi], s=16, color=MAG, lw=0, zorder=3)
        ax.text(f + 3 if f < 70 else f - 3, yi + 0.02, gene(gname), fontsize=5.5, va="center",
                ha="left" if f < 70 else "right")
    else:
        ax.text(1, yi, "none", fontsize=5.5, va="center", ha="left", color=INK)
    if site in fail:
        fg, fv = fail[site]
        ax.scatter([fv * 100], [yi], s=16, facecolor="white", edgecolor=BLUE, lw=0.8, zorder=3)
        ax.text(fv * 100 - 3, yi + 0.02, gene(fg), fontsize=5.5, va="center", ha="right")
ax.set_yticks(yy)
ax.set_yticklabels([labels.get(s, s) for s in order])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-2, 104)
ax.set_ylim(-0.7, len(order) - 0.3)
ax.set_xlabel("Tumors positive for the best antigen (%)")
from matplotlib.lines import Line2D  # noqa: E402
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, mfc=MAG, mec=MAG, label="Passes the vital filter"),
                   Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=BLUE, mew=0.8,
                          label="Fails the vital filter")], loc="center", bbox_to_anchor=(0.52, 0.2))
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "C", dx_mm=-28)

# ------------------------------------------------------------------ (D) share of deaths under each census rule
ax = mm_axes(fig, 120, 12, 48, 40)
style_axes(ax)
band = C["claim_range_pct"]
ax.axvspan(band[0], band[1], color=PAL["faint"], zorder=0, lw=0)
items = [("Lineage ceiling", None, D["card_ceiling_pct"], [D["map_ceiling_pct"], D["card_ceiling_pct"]], GREY),
         ("Strict rule", "S0_primary", C["primary_pct"], C["grid_T20_range_pct"], BLUE),
         (f"Without {gene('CUZD1')}", "S1_minus_CUZD1", C["minus_cuzd1_pct"], None, MAG),
         ("Also prostate × 0.83", "S2_prostate_x0.83", C["prostate_x083_pct"], None, MAG),
         ("Calibrated variant", "S3_calibrated_variant", C["calibrated_variant_pct"], None, MAG),
         ("CLDN18.2 at 26.7%", "S4_CLDN18.2_low_IHC", C["cldn18_low_pct"], None, MAG),
         ("CLDN18.2 at 40.4%", "S4_CLDN18.2_high_IHC", C["cldn18_high_pct"], None, MAG),
         (f"{gene('CLDN18')} bulk bound", "S4_CLDN18.2_TCGA_bulk_proxy", C["cldn18_bulk_pct"], None, MAG)]
yy = np.arange(len(items))[::-1]
for yi, (lab, key, val, rng, col) in zip(yy, items):
    if rng is None and key is not None:
        x = SC[SC.scenario == key].share_pct
        rng = [x.min(), x.max()]
    if rng is not None:
        ax.plot(rng, [yi, yi], color=col, lw=1.0, zorder=2, solid_capstyle="butt")
    ax.scatter([val], [yi], s=16, color=col, lw=0, zorder=3)
ax.set_yticks(yy)
ax.set_yticklabels([it[0] for it in items])
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 40)
ax.set_xticks([0, 10, 20, 30, 40])
ax.set_ylim(-0.7, len(items) - 0.3)
ax.set_xlabel("US cancer deaths covered (%)")
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "D", dx_mm=-28)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
