#!/usr/bin/env python3
"""Figure 1: the ISG contrast by cohort and region, what explains its spread, and the method controls.

Reads results/cohort_table.tsv, pools.tsv, metareg.tsv, random_sets_region.tsv. Writes figures/fig1.{pdf,png} and
copies the PNG to site/assets/figures/heart-interferon-cohorts/.
"""
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon

from common import FIG, REPO, RES, SITE

sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

C = pd.read_csv(RES / "cohort_table.tsv", sep="\t").set_index("cohort")
P = pd.read_csv(RES / "pools.tsv", sep="\t").set_index("pool")
T = pd.read_csv(RES / "metareg.tsv", sep="\t")
RR = pd.read_csv(RES / "random_sets_region.tsv", sep="\t")

COL = {"Penn": PAL["magenta"], "US": PAL["blue"], "Europe": PAL["ink2"], "Asia": PAL["mid"], "unknown": PAL["mid"]}
SHORT = {"GSE141910": "Penn MAGNet RNA-seq", "GSE57338": "Penn MAGNet arrays", "GSE5406": "Penn arrays",
         "GSE165303": "Duke", "GSE116250": "Colorado", "GSE79962": "WashU", "GSE46224": "WashU (LVAD)",
         "GSE1869": "Johns Hopkins", "GSE76701": "Michigan", "GSE52601": "Rockefeller", "GSE328059": "Utah (LVAD)",
         "GSE1145": "US, site not stated", "GSE48166": "Mayo depositor",
         "GSE21610": "Bad Oeynhausen (LVAD)", "GSE29819": "Bad Oeynhausen", "GSE42955": "Valencia",
         "GSE55296": "Valencia", "GSE3585": "Munich", "GSE71613": "Naples",
         "GSE135055": "Beijing", "GSE9800": "Fujita", "GSE133054": "Not stated"}


def group_of(c):
    r = C.loc[c]
    return "Penn" if r.role == "Penn" else r.region


groups = [("Penn", "Penn biobank"), ("US", "Other US"), ("Europe", "Europe"), ("Asia", "Asia"), ("unknown", "Not stated")]
rows = []          # (kind, label, payload)
for g, title in groups:
    members = [c for c in C.index if group_of(c) == g]
    members = sorted(members, key=lambda c: (-int(C.loc[c, "site_documented"]), -C.loc[c, "d_qc"]))
    for c in members:
        rows.append(("cohort", f"{SHORT[c]}  {c}", c))
rows.append(("gap", "", None))
for key, lab in (("penn3", "Penn biobank, 3 datasets"), ("us_documented", "Other US, 8 documented sites"),
                 ("europe", "Europe, 6 cohorts"), ("asia", "Asia, 2 cohorts"), ("other19", "All 19 non-Penn cohorts")):
    rows.append(("pool", lab, key))

fig = new_figure(height_mm=112)
# ---------------------------------------------------------------- A: forest plot
axA = mm_axes(fig, 44, 9, 52, 98)
style_axes(axA)
n = len(rows)
y = np.arange(n)[::-1].astype(float)
wmax = (1 / C.v).max()
for (kind, lab, key), yy in zip(rows, y):
    if kind == "cohort":
        r = C.loc[key]
        col = COL[group_of(key)]
        axA.plot([r.lo, r.hi], [yy, yy], color=col, lw=0.7, solid_capstyle="butt", zorder=2)
        size = 4 + 26 * (1 / r.v) / wmax
        face = col if r.site_documented == 1 else "white"
        axA.scatter([r.d_qc], [yy], s=size, color=face, edgecolor=col, lw=0.7, zorder=3)
    elif kind == "pool":
        r = P.loc[key]
        col = {"penn3": COL["Penn"], "us_documented": COL["US"], "europe": COL["Europe"], "asia": COL["Asia"],
               "other19": PAL["violet"]}[key]
        h = 0.32
        axA.add_patch(Polygon([[r.lo, yy], [r.d, yy + h], [r.hi, yy], [r.d, yy - h]], closed=True, facecolor=col,
                              edgecolor=col, lw=0.5, zorder=3))
        if key == "other19":
            axA.plot([r.pi_lo, r.pi_hi], [yy, yy], color=col, lw=0.6, ls=(0, (2, 1.5)), zorder=2)
axA.axvline(0, color=PAL["ink"], lw=0.5, zorder=1)
axA.set_yticks(y)
axA.set_yticklabels([lab for _, lab, _ in rows], fontsize=5.5)
axA.tick_params(axis="y", length=0, pad=2)
axA.spines["left"].set_visible(False)
axA.set_ylim(-0.7, n - 0.3)
axA.set_xlim(-3.3, 3.4)
axA.set_xticks([-3, -2, -1, 0, 1, 2, 3])
axA.set_xlabel("ISG effect size, failing vs non-failing (d)")
# light bands for the region groups
start = 0
for g, title in groups:
    k = sum(1 for kind, _, key in rows if kind == "cohort" and group_of(key) == g)
    if k == 0:
        continue
    top, bot = y[start] + 0.5, y[start + k - 1] - 0.5
    if groups.index((g, title)) % 2 == 0:
        axA.axhspan(bot, top, color=PAL["faint"], zorder=0, lw=0)
    start += k
panel_letter(fig, axA, "A", dx_mm=-42)
handles = [Line2D([], [], marker="o", ls="", color=COL[g], markersize=3.2, label=t)
           for g, t in (("Penn", "Penn biobank"), ("US", "Other US"), ("Europe", "Europe"), ("Asia", "Asia or not stated"))]
handles.append(Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=PAL["blue"], markersize=3.2,
                      label="Site uncertain"))
axA.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.01, 0.857), fontsize=5.5, handletextpad=0.2,
           borderaxespad=0.1, labelspacing=0.25)

# ---------------------------------------------------------------- B: share of between-cohort variance by moderator
prim = T[T.set == "primary"].set_index("moderator")
mods = [("region_us", "Region (US vs other)"), ("control_donor", "Donor controls"), ("lvad_core", "LVAD-core tissue"),
        ("isch_frac", "Ischemic fraction"), ("rnaseq", "RNA-seq vs array"), ("year", "Submission year")]
axB = mm_axes(fig, 128, 80, 40, 27)
style_axes(axB)
yb = np.arange(len(mods))[::-1]
vals = [prim.loc[m, "R2"] for m, _ in mods]
axB.barh(yb, vals, height=0.62, color=[PAL["blue"]] + [PAL["mid"]] * (len(mods) - 1), zorder=2)
axB.set_yticks(yb)
axB.set_yticklabels([lab for _, lab in mods])
axB.tick_params(axis="y", length=0)
axB.set_xlim(0, 100)
axB.set_xticks([0, 25, 50, 75, 100])
axB.set_xlabel("Between-cohort variance explained (%)")
panel_letter(fig, axB, "B", dx_mm=-28)

# ---------------------------------------------------------------- C: random 12-gene sets through the region model
axC = mm_axes(fig, 110, 45, 58, 22)
style_axes(axC)
isg_b = prim.loc["region_us", "b_us"]
bins = np.linspace(-1.2, 1.6, 57)
axC.hist(RR.b_us.clip(-1.2, 1.6), bins=bins, color=PAL["mid"], zorder=2)
axC.axvline(isg_b, color=PAL["magenta"], lw=1.0, zorder=3)
axC.set_xlim(-1.2, 1.6)
axC.set_xlabel("US minus non-US difference in d (meta-regression)")
axC.set_ylabel("Random gene sets")
axC.text(isg_b - 0.04, axC.get_ylim()[1] * 0.92, "ISGs", ha="right", va="top", fontsize=6)
panel_letter(fig, axC, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: positive controls by region
axD = mm_axes(fig, 110, 9, 58, 24)
style_axes(axD)
cats = [("Penn", "Penn"), ("US", "Other US"), ("Europe", "Europe"), ("Asia", "Asia, other")]
xs = {g: i for i, (g, _) in enumerate(cats)}
for c in C.index:
    g = group_of(c)
    g = "Asia" if g in ("Asia", "unknown") else g
    members = [m for m in C.index if (("Asia" if group_of(m) in ("Asia", "unknown") else group_of(m)) == g)]
    j = members.index(c)
    off = (j - (len(members) - 1) / 2) * (0.30 / max(len(members) - 1, 1))
    nat = np.nanmax([C.loc[c, "d_NPPA"], C.loc[c, "d_NPPB"]])
    axD.scatter([xs[g] - 0.2 + off], [nat], s=7, color=COL[g if g != "Asia" else "Asia"], lw=0, zorder=3)
    if np.isfinite(C.loc[c, "d_MYH6"]):
        axD.scatter([xs[g] + 0.2 + off], [C.loc[c, "d_MYH6"]], s=7, facecolor="white",
                    edgecolor=COL[g if g != "Asia" else "Asia"], lw=0.6, zorder=3)
axD.axhline(0, color=PAL["ink"], lw=0.5, zorder=1)
axD.set_xticks(range(len(cats)))
axD.set_xticklabels([t for _, t in cats])
axD.set_xlim(-0.6, len(cats) - 0.4)
axD.set_ylabel("Effect size (d)")
axD.tick_params(axis="x", length=0)
hd = [Line2D([], [], marker="o", ls="", color=PAL["ink2"], markersize=2.8, label=f"{gene('NPPA')} or {gene('NPPB')}"),
      Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=PAL["ink2"], markersize=2.8, label=gene("MYH6"))]
axD.legend(handles=hd, loc="upper right", bbox_to_anchor=(1.0, 1.12), ncol=2, fontsize=5.5, columnspacing=0.8)
panel_letter(fig, axD, "D", dx_mm=-10)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
