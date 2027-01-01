"""Figure 1: adult human hepatocytes carry far more ANO1 (TMEM16A) mRNA than mouse hepatocytes, and rat liver is
similarly low. Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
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
bm = pd.read_csv(RES / "bodymap_organs.tsv", sep="\t")
dn = pd.read_csv(RES / "sc_hepatocyte_donors.tsv", sep="\t")
ct = pd.read_csv(RES / "sc_celltypes.tsv", sep="\t")

COL = {"human": PAL["blue"], "macaque": PAL["violet_mid"], "rabbit": PAL["mid"], "opossum": PAL["mid"],
       "cow": PAL["mid"], "rat": PAL["sage"], "mouse": PAL["magenta"]}
GCOL = {"ANO1": PAL["blue"], "CLCN2": PAL["ink2"]}
rng = np.random.default_rng(7)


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
RTICKS = ([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])

# (A) adult liver ANO1 in the developmental series, every sample
ax = mm_axes(fig, 13, TOP, 40, H)
style_axes(ax)
SPA = ["human", "macaque", "rabbit", "opossum", "rat", "mouse"]
a1 = ad[ad.gene == "ANO1"].set_index("species")
for i, sp in enumerate(SPA):
    d = cm[(cm.species == sp) & (cm.gene == "ANO1") & (cm.organ == "Liver") & cm.stage.isin(ADULT[sp])]
    ax.scatter(i + rng.uniform(-0.16, 0.16, len(d)), d.rpkm, s=9, color=COL[sp], lw=0, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [a1.loc[sp, "liver_median"]] * 2, color=INK, lw=0.8, zorder=4)
log_axis(ax, 0.2, 200, *RTICKS)
xlabels(ax, SPA)
ax.set_ylabel(f"Adult liver {gene('ANO1')} (RPKM)")
panel_letter(fig, ax, "A", dx_mm=-11)

# (B) liver ANO1 across development (stage medians); open circle = stage nearest birth
ax = mm_axes(fig, 67, TOP, 52, H)
style_axes(ax)
lc = st[(st.gene == "ANO1") & (st.organ == "Liver")]
for sp in ["human", "macaque", "rat", "mouse"]:
    d = lc[lc.species == sp].sort_values("days")
    ax.plot(d.days, d["median"], color=COL[sp], lw=0.9, zorder=2)
    ax.scatter(d.days, d["median"], s=7, color=COL[sp], lw=0, zorder=3)
    b = d.iloc[(d.days - GESTATION[sp]).abs().argmin()]
    ax.scatter(b.days, b["median"], s=24, facecolor="white", edgecolor=COL[sp], lw=0.8, zorder=4)
    last = d.iloc[-1]
    yf = {"human": 0.7, "macaque": 1.35, "rat": 1.3, "mouse": 0.75}[sp]
    ax.text(last.days * 1.2, last["median"] * yf, sp, fontsize=6, va="center", ha="left")
ax.set_xscale("log")
ax.set_xlim(9, 60000)
ax.set_xticks([10, 100, 1000, 10000])
ax.set_xticklabels(["10", "100", "1,000", "10,000"])
log_axis(ax, 0.2, 200, *RTICKS)
ax.set_xlabel("Days after conception")
ax.set_ylabel(f"Liver {gene('ANO1')} (RPKM)")
panel_letter(fig, ax, "B", dx_mm=-11)

# (C) liver ANO1 as a multiple of heart ANO1 within each dataset
ax = mm_axes(fig, 133, TOP, 36, H)
style_axes(ax)
ORDER = ["human", "macaque", "rabbit", "opossum", "cow", "rat", "mouse"]
XS = {s: i for i, s in enumerate(ORDER)}
MK = {"dev": "o", "Merkin": "s", "TMS": "^", "BodyMap": "^", "HPA": "D", "HPA_GTEx": "P", "GTEx_portal": "o"}
OFF = {"dev": -0.22, "Merkin": 0.0, "TMS": 0.2, "BodyMap": 0.2, "HPA": 0.05, "HPA_GTEx": 0.2, "GTEx_portal": 0.35}
pts = [("dev", sp, a1.loc[sp, "liver_over_heart"]) for sp in SPA]
pts += [(r.dataset, r.species, r.liver_over_heart) for r in br.itertuples() if r.dataset != "HPA_consensus"]
for ds, sp, v in pts:
    hollow = ds == "GTEx_portal"
    ax.scatter(XS[sp] + OFF[ds], v, s=12, marker=MK[ds], facecolor="white" if hollow else COL[sp],
               edgecolor=COL[sp], lw=0.7 if hollow else 0, zorder=3)
ax.axhline(1, color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
log_axis(ax, 0.04, 40, [0.1, 1, 10], ["0.1", "1", "10"])
xlabels(ax, ORDER)
ax.set_ylabel(f"Liver / heart {gene('ANO1')}")
LEG = [("dev", "dev. series", False), ("Merkin", "Merkin et al.", False), ("TMS", "TMS, BodyMap", False),
       ("HPA", "HPA tissues", False), ("HPA_GTEx", "GTEx, HPA", False), ("GTEx_portal", "GTEx portal", True)]
for j, (ds, lab, hollow) in enumerate(LEG):
    y = 0.36 - j * 0.065
    ax.scatter(0.03, y, s=9, marker=MK[ds], facecolor="white" if hollow else PAL["ink2"], edgecolor=PAL["ink2"],
               lw=0.6 if hollow else 0, transform=ax.transAxes, clip_on=False, zorder=3)
    ax.text(0.09, y, lab, fontsize=5.5, va="center", ha="left", transform=ax.transAxes)
panel_letter(fig, ax, "C", dx_mm=-11)

# (D) hepatocytes with one or more reads (bars) and per donor (dots, ANO1); mouse stellate cells as a control
ax = mm_axes(fig, 13, BOT, 96, H)
style_axes(ax)
SC = [("53d208b0", "cell", "Tabula Sapiens"), ("ddb22b3d", "cell", "Andrews, cells"),
      ("ddb22b3d", "nucleus", "Andrews, nuclei"), ("e84f2780", "nucleus", "Guilliams, nuclei"),
      ("4546e757", "cell", "TMS mouse, SS2"), ("6202a243", "cell", "TMS mouse, 10x")]
for i, (ds, sus, _) in enumerate(SC):
    v = NUM["sc"][f"{ds}_{sus}"]
    ax.bar(i - 0.19, v["pct_ANO1"], width=0.36, color=GCOL["ANO1"], lw=0, zorder=2)
    ax.bar(i + 0.19, v["pct_CLCN2"], width=0.36, color=GCOL["CLCN2"], lw=0, zorder=2)
    d = dn[(dn.dataset == ds) & (dn.suspension == sus) & (dn.gene == "ANO1")]
    ax.scatter(i - 0.19 + rng.uniform(-0.08, 0.08, len(d)), 100 * d.frac, s=5, facecolor="white",
               edgecolor=INK, lw=0.5, zorder=3)
k = len(SC)
ax.bar(k - 0.19, NUM["sc_summary"]["mouse_stellate_pct"], width=0.36, color=GCOL["ANO1"], lw=0, zorder=2,
       hatch="//////", edgecolor="white")
ax.set_ylim(0, 100)
ax.set_yticks([0, 25, 50, 75, 100])
ax.axvline(3.5, color=PAL["mid"], lw=0.5, zorder=1)
ax.text(1.5, 103, "human hepatocytes", fontsize=6, ha="center", va="bottom")
ax.text(5.0, 103, "mouse", fontsize=6, ha="center", va="bottom")
xlabels(ax, [lab for _, _, lab in SC] + ["mouse stellate, 10x"])
ax.set_ylabel("Cells with reads (%)")
for j, g in enumerate(["ANO1", "CLCN2"]):
    ax.add_patch(plt.Rectangle((0.03, 0.9 - j * 0.1), 0.025, 0.06, color=GCOL[g], transform=ax.transAxes, lw=0))
    ax.text(0.065, 0.93 - j * 0.1, gene(g), fontsize=6, va="center", ha="left", transform=ax.transAxes)
ax.scatter(0.0425, 0.73, s=5, facecolor="white", edgecolor=INK, lw=0.5, transform=ax.transAxes, clip_on=False)
ax.text(0.065, 0.73, f"one donor, {gene('ANO1')}", fontsize=6, va="center", ha="left", transform=ax.transAxes)
panel_letter(fig, ax, "D", dx_mm=-11)

# (E) rat BodyMap: ANO1 per organ, FPKM rescaled to one million per sample
ax = mm_axes(fig, 128, BOT, 41, H)
style_axes(ax)
bms = bm.sort_values("ano1_per_million_median")
cols = [PAL["sage"] if o == "liver" else PAL["mid"] for o in bms.organ]
ax.bar(range(len(bms)), bms.ano1_per_million_median, width=0.7, color=cols, lw=0, zorder=2)
xlabels(ax, list(bms.organ))
ax.set_ylabel(f"Rat {gene('ANO1')} (per million)")
ax.set_ylim(0, 140)
panel_letter(fig, ax, "E", dx_mm=-11)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
