"""Figure 1: the codebook formulas against the deposited table, unclassified neoplasms, and what changes for reusers.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/<slug>/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import FIG, HERE, RES

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
rows = pd.read_csv(RES / "row_checks.tsv", sep="\t")
pg = pd.read_csv(RES / "pgls_numerator.tsv", sep="\t")
# Tumor types (panels A and E) use their own hues so that blue (deposited values) and magenta (codebook formulas)
# keep one meaning across panels.
MAL, BEN, UNC, NONE = PAL["violet_mid"], PAL["sage"], PAL["mid"], PAL["faint"]
CB, OK, DEP = PAL["magenta"], PAL["mid"], PAL["blue"]

fig = new_figure(112)


def sqrt_axes(ax, lim=1.3):
    f = (lambda x: np.sqrt(np.clip(x, 0, None)), lambda x: np.square(x))
    ax.set_xscale("function", functions=f)
    ax.set_yscale("function", functions=f)
    ticks = [0, 0.05, 0.2, 0.5, 1]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xticklabels(["0", "0.05", "0.2", "0.5", "1"])
    ax.set_yticklabels(["0", "0.05", "0.2", "0.5", "1"])
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.plot([0, lim], [0, lim], ls="--", lw=0.6, color=PAL["ink2"], zorder=1)


# (A) the Asian elephant row
ax = mm_axes(fig, 8, 66, 52, 36)
ax.set_xlim(0, 11.6)
ax.set_ylim(-5.6, 3.2)
ax.axis("off")
cols = [MAL] * N["eleph_malignant"] + [BEN] * N["eleph_benign"] + [UNC] * N["eleph_unclassified"]
cols += [NONE] * (N["eleph_records"] - len(cols))
for i, c in enumerate(cols):
    x, y = i % 11, 1.6 - (i // 11) * 1.15
    ax.add_patch(Rectangle((x + 0.3, y), 0.9, 0.9, facecolor=c, edgecolor=PAL["ink2"], lw=0.3))
ax.text(0.3, 2.75, f"{N['eleph_records']} necropsies of Asian elephants", fontsize=6, va="bottom")
leg = [(MAL, "malignant"), (BEN, "benign"), (UNC, "type not recorded"), (NONE, "no neoplasm")]
for j, (c, lab) in enumerate(leg):
    x = 0.3 + (j % 2) * 5.6
    y = -0.45 - (j // 2) * 0.95
    ax.add_patch(Rectangle((x, y), 0.55, 0.55, facecolor=c, edgecolor=PAL["ink2"], lw=0.3))
    ax.text(x + 0.8, y + 0.27, lab, fontsize=6, va="center")
bars = [("deposited malignancy", N["eleph_pub_pct"], DEP), ("neoplasia", N["eleph_neo_pct"], UNC),
        ("codebook formula", N["eleph_codebook_pct"], CB)]
for j, (lab, v, c) in enumerate(bars):
    y = -2.75 - j * 0.95
    ax.text(0.3, y + 0.3, lab, fontsize=6, va="center")
    ax.add_patch(Rectangle((5.0, y), 6.0 * v / 100, 0.6, facecolor=c, edgecolor="none"))
    ax.text(5.0 + 6.0 * v / 100 + 0.15, y + 0.3, f"{v:.1f}%", fontsize=6, va="center")
panel_letter(fig, ax, "A", dx_mm=-6)

# (B) deposited malignancy prevalence against the codebook formula
ax = mm_axes(fig, 76, 70, 36, 32)
style_axes(ax)
sqrt_axes(ax)
m = rows.codebook_match
ax.scatter(rows.pub_malignancy_prev[m], rows.codebook_malignancy_prev[m], s=5, color=OK, lw=0, zorder=2)
ax.scatter(rows.pub_malignancy_prev[~m], rows.codebook_malignancy_prev[~m], s=5, color=CB, lw=0, zorder=3)
ax.set_xlabel("Deposited malignancy prevalence")
ax.set_ylabel("MalignancyKnown / records")
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) codebook malignancy prevalence against neoplasia prevalence
ax = mm_axes(fig, 128, 70, 36, 32)
style_axes(ax)
sqrt_axes(ax)
above = rows.codebook_malignancy_prev > rows.neoplasia_prev + 1e-6
ax.scatter(rows.neoplasia_prev[~above], rows.codebook_malignancy_prev[~above], s=5, color=OK, lw=0, zorder=2)
ax.scatter(rows.neoplasia_prev[above], rows.codebook_malignancy_prev[above], s=5, color=CB, lw=0, zorder=3)
ax.set_xlabel("Neoplasia prevalence")
ax.set_ylabel("MalignancyKnown / records")
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) share of rows each candidate formula reproduces
ax = mm_axes(fig, 37, 12, 30, 38)
style_axes(ax)
fm = [("Malignant / records", N["n_match_malignant"], N["n_rows"], DEP),
      ("MalignancyKnown / records", N["n_match_codebook"], N["n_rows"], CB),
      ("MalignancyKnown / neoplasms", N["n_propmal_codebook"], N["n_propmal_nonmissing"], CB),
      ("Malignant / neoplasms", N["n_propmal_mal_over_neo"], N["n_propmal_nonmissing"], OK),
      ("Malignant / typed neoplasms", N["n_propmal_typed_subset"], N["n_propmal_nonmissing"], OK),
      ("Typed neoplasms, all sources", N["n_prop_sum1_and_integer"], N["n_propmal_nonmissing"], DEP)]
ys = [5.6, 4.6, 3.0, 2.0, 1.0, 0.0]
for (lab, k, n, c), y in zip(fm, ys):
    ax.barh(y, 100 * k / n, height=0.7, color=c, lw=0)
    ax.text(100 * k / n + 2, y, f"{k}/{n}", fontsize=5.5, va="center")
ax.set_yticks(ys)
ax.set_yticklabels([f[0] for f in fm])
ax.set_xlim(0, 100)
ax.set_xticks([0, 50, 100])
ax.set_ylim(-0.6, 6.2)
ax.set_xlabel("Rows reproduced (%)")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "D", dx_mm=-30)

# (E) neoplasm counts of the reanalysis' 164 species: table columns against the deposited reanalysis counts
ax = mm_axes(fig, 92, 12, 30, 38)
style_axes(ax)
segs = {"Table": [(N["butler_mal_total"], MAL), (N["butler_benign_total"], BEN), (N["butler_extra_total"], UNC)],
        "Reanalysis": [(N["butler_mal_total"], MAL), (N["butler_ben_total"], BEN)]}
for y, (lab, ss) in zip([1, 0], segs.items()):
    left = 0
    for v, c in ss:
        ax.barh(y, v, left=left, height=0.55, color=c, lw=0)
        left += v
ax.set_yticks([1, 0])
ax.set_yticklabels(list(segs))
ax.set_xlim(0, 800)
ax.set_xticks([0, 400, 800])
ax.set_ylim(-0.6, 1.6)
ax.set_xlabel("Neoplasms")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
for y in [1, 0]:
    ax.text(N["butler_mal_total"] / 2, y, "malignant", fontsize=6, ha="center", va="center")
    bt = N["butler_benign_total"] if y == 1 else N["butler_ben_total"]
    ax.text(N["butler_mal_total"] + bt / 2, y, "benign", fontsize=6, ha="center", va="center")
ax.annotate("type not recorded", xy=(N["butler_mal_total"] + N["butler_benign_total"] + N["butler_extra_total"] / 2, 1.3),
            xytext=(800, 1.5), fontsize=6, ha="right", va="bottom",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
panel_letter(fig, ax, "E", dx_mm=-16)

# (F) gestation-adjusted mass slope with the deposited and the codebook numerator
ax = mm_axes(fig, 138, 12, 30, 38)
style_axes(ax)
g = pg[pg.model == "mal_gest_mass"].set_index(["subset", "response"])
ypos = {("all", "published"): 3.3, ("all", "codebook"): 2.7, ("Mammalia", "published"): 1.3, ("Mammalia", "codebook"): 0.7}
for (sub, resp), y in ypos.items():
    r = g.loc[(sub, resp)]
    c = DEP if resp == "published" else CB
    ax.plot([100 * (r.slope_mass - 1.96 * r.se_mass), 100 * (r.slope_mass + 1.96 * r.se_mass)], [y, y], color=c, lw=1.0)
    ax.plot(100 * r.slope_mass, y, "o", ms=3.2, color=c, mec="none")
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls="--")
ax.set_yticks([3.0, 1.0])
ax.set_yticklabels([f"All species\n(n = {N['pgls_all_mal_gest_mass_published_n']})",
                    f"Mammals\n(n = {N['pgls_mam_mal_gest_mass_published_n']})"])
ax.set_ylim(0, 4)
ax.set_xlim(-4, 9)
ax.set_xticks([-4, 0, 4, 8])
ax.set_xlabel("Mass slope (% per log10 g)")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.plot([], [], "o-", color=DEP, ms=3, lw=1, label="deposited")
ax.plot([], [], "o-", color=CB, ms=3, lw=1, label="codebook")
ax.legend(loc="upper right", bbox_to_anchor=(1.05, 1.08), fontsize=5.5)
panel_letter(fig, ax, "F", dx_mm=-17)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / HERE.name
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", site / "fig1.png")
print("wrote", FIG / "fig1.png")
