"""Figure 1: human and macaque livers carry SLC6A1 (GAT1) mRNA that mouse and rat livers lack at every stage.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import numpy as np
import pandas as pd

from common import ADULT, AN, GESTATION, REPO, RES, SLUG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(AN / "numbers.json"))
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
SITE.mkdir(parents=True, exist_ok=True)
cm = pd.read_csv(RES / "dev_long.tsv", sep="\t")
ad = pd.read_csv(RES / "dev_adult.tsv", sep="\t")
st = pd.read_csv(RES / "dev_stage_medians.tsv", sep="\t")
br = pd.read_csv(RES / "bulk_ratios.tsv", sep="\t")
bv = pd.read_csv(RES / "bulk_values.tsv", sep="\t")
dn = pd.read_csv(RES / "sc_hepatocyte_donors.tsv", sep="\t")

PS = 0.01            # added before plotting RPKM on a log axis (some rodent samples are 0)
COL = {"human": PAL["blue"], "macaque": PAL["violet_mid"], "rabbit": PAL["mid"], "opossum": PAL["mid"],
       "cow": PAL["mid"], "rat": PAL["sage"], "mouse": PAL["magenta"]}
GCOL = {"SLC6A1": PAL["blue"], "SLC6A13": PAL["ink2"], "SLC6A12": PAL["mid"]}
rng = np.random.default_rng(5)


def log_axis(ax, lo, hi, ticks, labels):
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels)
    ax.minorticks_off()


def xlabels(ax, labels):
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(labels) - 0.4)


fig = new_figure(118)
TOP, BOT, H = 70, 14, 38
RTICKS = ([0.01, 0.1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"])

# (A) adult liver SLC6A1 in the developmental series, every sample
ax = mm_axes(fig, 13, TOP, 40, H)
style_axes(ax)
SPA = ["human", "macaque", "rabbit", "opossum", "rat", "mouse"]
a1 = ad[ad.gene == "SLC6A1"].set_index("species")
for i, sp in enumerate(SPA):
    d = cm[(cm.species == sp) & (cm.gene == "SLC6A1") & (cm.organ == "Liver") & cm.stage.isin(ADULT[sp])]
    ax.scatter(i + rng.uniform(-0.16, 0.16, len(d)), d.rpkm + PS, s=9, color=COL[sp], lw=0, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [a1.loc[sp, "liver_median"] + PS] * 2, color=INK, lw=0.8, zorder=4)
log_axis(ax, 0.006, 400, *RTICKS)
xlabels(ax, SPA)
ax.set_ylabel(f"Adult liver {gene('SLC6A1')} (RPKM)")
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) liver SLC6A1 across development (stage medians); open circle = stage nearest birth
ax = mm_axes(fig, 67, TOP, 52, H)
style_axes(ax)
lc = st[(st.gene == "SLC6A1") & (st.organ == "Liver")]
for sp in ["human", "macaque", "rat", "mouse"]:
    d = lc[lc.species == sp].sort_values("days")
    ax.plot(d.days, d["median"] + PS, color=COL[sp], lw=0.9, zorder=2)
    ax.scatter(d.days, d["median"] + PS, s=7, color=COL[sp], lw=0, zorder=3)
    b = d.iloc[(d.days - GESTATION[sp]).abs().argmin()]
    ax.scatter(b.days, b["median"] + PS, s=24, facecolor="white", edgecolor=COL[sp], lw=0.8, zorder=4)
    last = d.iloc[-1]
    yf = {"human": 1.6, "macaque": 0.55, "rat": 1.0, "mouse": 1.0}[sp]
    ax.text(last.days * 1.2, (last["median"] + PS) * yf, sp, fontsize=6, va="center", ha="left")
ax.set_xscale("log")
ax.set_xlim(9, 60000)
ax.set_xticks([10, 100, 1000, 10000])
ax.set_xticklabels(["10", "100", "1,000", "10,000"])
log_axis(ax, 0.006, 400, *RTICKS)
ax.set_xlabel("Days after conception")
ax.set_ylabel(f"Liver {gene('SLC6A1')} (RPKM)")
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) liver SLC6A1 as a fraction of brain SLC6A1 within each dataset (zeros drawn on the bottom line)
ax = mm_axes(fig, 133, TOP, 36, H)
style_axes(ax)
ORDER = ["human", "macaque", "rabbit", "opossum", "cow", "rat", "mouse"]
XS = {s: i for i, s in enumerate(ORDER)}
MK = {"dev": "o", "Merkin": "s", "TMS": "^", "BodyMap": "^", "HPA": "D", "HPA_GTEx": "P", "GTEx_portal": "o"}
OFF = {"dev": -0.22, "Merkin": 0.0, "TMS": 0.2, "BodyMap": 0.2, "HPA": 0.05, "HPA_GTEx": 0.2, "GTEx_portal": 0.35}
ZERO = 2e-5
pts = [("dev", sp, a1.loc[sp, "liver_over_brain"]) for sp in SPA]
pts += [(r.dataset, r.species, r.liver_over_brain) for r in br.itertuples() if r.dataset != "HPA_consensus"]
for ds, sp, v in pts:
    y = v if v > 0 else ZERO
    hollow = ds == "GTEx_portal"
    ax.scatter(XS[sp] + OFF[ds], y, s=12, marker=MK[ds], facecolor="white" if hollow else COL[sp],
               edgecolor=COL[sp], lw=0.7 if hollow else 0, zorder=3)
log_axis(ax, ZERO / 1.8, 4, [ZERO, 1e-4, 1e-3, 1e-2, 0.1, 1], ["0", "0.0001", "0.001", "0.01", "0.1", "1"])
ax.plot([-0.02, 0.02], [ZERO * 1.7, ZERO * 2.4], transform=ax.get_yaxis_transform(), color=INK, lw=0.6, clip_on=False)
ax.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
xlabels(ax, ORDER)
ax.set_ylabel(f"Liver / brain {gene('SLC6A1')}")
LEG = [("dev", "dev. series", False), ("Merkin", "Merkin et al.", False), ("TMS", "TMS, BodyMap", False),
       ("HPA", "HPA tissues", False), ("HPA_GTEx", "GTEx, HPA", False), ("GTEx_portal", "GTEx portal", True)]
for j, (ds, lab, hollow) in enumerate(LEG):
    y = 0.86 - j * 0.065
    ax.scatter(0.5, y, s=9, marker=MK[ds], facecolor="white" if hollow else PAL["ink2"], edgecolor=PAL["ink2"],
               lw=0.6 if hollow else 0, transform=ax.transAxes, clip_on=False, zorder=3)
    ax.text(0.56, y, lab, fontsize=5.5, va="center", ha="left", transform=ax.transAxes)
panel_letter(fig, ax, "C", dx_mm=-13)

# (D) the three liver GABA transporters within each dataset
ax = mm_axes(fig, 13, BOT, 62, H)
style_axes(ax)
GRP = [("human", "dev", "Human, dev. series"), ("human", "GTEx_portal", "Human, GTEx"),
       ("human", "HPA_consensus", "Human, HPA"), ("mouse", "dev", "Mouse, dev. series"), ("mouse", "TMS", "Mouse, TMS"),
       ("rat", "dev", "Rat, dev. series"), ("rat", "BodyMap", "Rat, BodyMap")]
GO = {"SLC6A1": -0.2, "SLC6A12": 0.0, "SLC6A13": 0.2}
for i, (sp, ds, _) in enumerate(GRP):
    for g, o in GO.items():
        if ds == "dev":
            v = float(ad[(ad.species == sp) & (ad.gene == g)].liver_median.iloc[0])
        else:
            v = float(bv[(bv.dataset == ds) & (bv.species == sp) & (bv.organ == "liver") & (bv.gene == g)].value.iloc[0])
        ax.plot([i + o, i + o], [PS, v + PS], color=GCOL[g], lw=1.6, solid_capstyle="butt", zorder=2)
log_axis(ax, PS, 600, [0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
xlabels(ax, [lab for _, _, lab in GRP])
ax.set_ylabel("Liver mRNA (dataset units)")
for j, g in enumerate(GO):
    ax.plot([0.03 + j * 0.25, 0.08 + j * 0.25], [1.07, 1.07], color=GCOL[g], lw=1.6, transform=ax.transAxes, clip_on=False)
    ax.text(0.095 + j * 0.25, 1.07, gene(g), fontsize=6, va="center", ha="left", transform=ax.transAxes)
panel_letter(fig, ax, "D", dx_mm=-11)

# (E) hepatocytes with one or more reads, per dataset (bars) and per donor (dots, SLC6A1)
ax = mm_axes(fig, 92, BOT, 77, H)
style_axes(ax)
SC = [("53d208b0", "cell", "Tabula Sapiens"), ("ddb22b3d", "cell", "Andrews, cells"),
      ("ddb22b3d", "nucleus", "Andrews, nuclei"), ("e84f2780", "nucleus", "Guilliams, nuclei"),
      ("4546e757", "cell", "TMS mouse, SS2"), ("6202a243", "cell", "TMS mouse, 10x")]
for i, (ds, sus, _) in enumerate(SC):
    v = NUM["sc"][f"{ds}_{sus}"]
    ax.bar(i - 0.19, v["pct_SLC6A1"], width=0.36, color=GCOL["SLC6A1"], lw=0, zorder=2)
    ax.bar(i + 0.19, v["pct_SLC6A13"], width=0.36, color=GCOL["SLC6A13"], lw=0, zorder=2)
    d = dn[(dn.dataset == ds) & (dn.suspension == sus) & (dn.gene == "SLC6A1")]
    ax.scatter(i - 0.19 + rng.uniform(-0.08, 0.08, len(d)), 100 * d.frac, s=5, facecolor="white",
               edgecolor=INK, lw=0.5, zorder=3)
ax.set_ylim(0, 100)
ax.set_yticks([0, 25, 50, 75, 100])
ax.axvline(3.5, color=PAL["mid"], lw=0.5, zorder=1)
ax.text(1.5, 103, "human", fontsize=6, ha="center", va="bottom")
ax.text(4.5, 103, "mouse", fontsize=6, ha="center", va="bottom")
xlabels(ax, [lab for _, _, lab in SC])
ax.set_ylabel("Hepatocytes with reads (%)")
for j, g in enumerate(["SLC6A1", "SLC6A13"]):
    ax.add_patch(plt.Rectangle((0.03, 0.9 - j * 0.1), 0.03, 0.06, color=GCOL[g], transform=ax.transAxes, lw=0))
    ax.text(0.08, 0.93 - j * 0.1, gene(g), fontsize=6, va="center", ha="left", transform=ax.transAxes)
ax.scatter(0.045, 0.73, s=5, facecolor="white", edgecolor=INK, lw=0.5, transform=ax.transAxes, clip_on=False)
ax.text(0.08, 0.73, f"one donor, {gene('SLC6A1')}", fontsize=6, va="center", ha="left", transform=ax.transAxes)
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
