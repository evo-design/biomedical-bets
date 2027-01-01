#!/usr/bin/env python3
"""Figure 1: amyloid-β antibody and secretase inhibitor trials were terminated far more often than other trials.

    python3 analysis/amyloid-trial-terminations/07_fig1.py

Reads results/ tables and numbers.json only. Writes figures/fig1.{pdf,png} and copies fig1.png to
site/assets/figures/amyloid-trial-terminations/.
(A) how the trial set was built; (B) terminated share by drug class with Wilson 95% intervals; (C) terminated share
for each antibody and secretase inhibitor program; (D) odds ratios under sensitivity analyses and program
clustering; (E) odds ratios after shuffling class labels within strata (negative control) and after resampling
programs.
"""
import json
import shutil
import sys
from pathlib import Path

import matplotlib
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import A, FIG, RES, SLUG  # noqa: E402
from paths import REPO  # noqa: E402

N = json.load(open(A / "numbers.json"))
T = pd.read_csv(RES / "tests.tsv", sep="\t")
CR = pd.read_csv(RES / "class_rates.tsv", sep="\t")
PR = pd.read_csv(RES / "programmes_registry.tsv", sep="\t", keep_default_na=False, na_values=[""])
FR = pd.read_csv(RES / "frame.tsv", sep="\t", keep_default_na=False, na_values=[""])
BS = pd.read_csv(RES / "bootstrap_registry.tsv", sep="\t")
PM = pd.read_csv(RES / "permutation_registry.tsv", sep="\t")
C_MAB, C_SEC = PAL["magenta"], PAL["blue"]
C_OTHER, C_COMP = PAL["violet_mid"], PAL["mid"]
GREY = PAL["ink2"]
C_PROG = PAL["ink2"]  # program-level analyses in (D): grey diamonds, distinct from the class colors and shapes
NULL = matplotlib.ticker.NullLocator()


def log_x(ax, lo, hi, ticks):
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.xaxis.set_minor_locator(NULL)


def box(ax, x, y, w, h, text, fc):
    ax.add_patch(mpatches.FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.02",
                                         fc=fc, ec="none"))
    ax.text(x, y, text, ha="center", va="center", fontsize=6, linespacing=1.15)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.5, color=GREY,
                                                                  mutation_scale=5, shrinkA=0, shrinkB=0))


fig = new_figure(height_mm=118)
top_y, top_h = 66, 44
bot_y, bot_h = 10, 44

# ---------------------------------------------------------------- (A) how the trial set was built
ax = mm_axes(fig, 3, top_y, 46, top_h + 2)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
d = N["data"]
box(ax, 0.5, 0.93, 0.96, 0.12, f"Five brain-disease searches,\n{d['n_drug_trials']:,} drug trials", PAL["faint"])
arrow(ax, 0.5, 0.87, 0.5, 0.815)
box(ax, 0.5, 0.75, 0.96, 0.13, f"{d['n_p23_ended']:,} Phase 2/3 trials\ncompleted or terminated", PAL["faint"])
ax.plot([0.5, 0.5], [0.685, 0.60], color=GREY, lw=0.5)
ax.text(0.54, 0.645, f"−{d['n_removed_soc']} standard symptomatic\n−{d['n_removed_nonther']} imaging or amyloidosis",
        ha="left", va="center", fontsize=5.5, color=INK, linespacing=1.1)
ax.plot([0.25, 0.75], [0.60, 0.60], color=GREY, lw=0.5)
arrow(ax, 0.25, 0.60, 0.25, 0.55)
arrow(ax, 0.75, 0.60, 0.75, 0.55)
box(ax, 0.25, 0.43, 0.47, 0.23, f"{d['n_class']} Aβ, tau or\nα-synuclein\ntrials", PAL["violet_light"])
box(ax, 0.75, 0.43, 0.47, 0.23, f"{d['n_comparator']:,} other\ndrug trials", PAL["light"])
arrow(ax, 0.25, 0.315, 0.25, 0.245)
arrow(ax, 0.75, 0.315, 0.75, 0.245)
box(ax, 0.25, 0.125, 0.47, 0.23, f"{N['main']['n1']} antibody or\nsecretase\ninhibitor trials", PAL["magenta_light"])
box(ax, 0.75, 0.125, 0.47, 0.23, f"{N['ad_only']['n0']} in\nAlzheimer's\ndisease", PAL["light"])
panel_letter(fig, ax, "A", dx_mm=-1.5, dy_mm=-1.0)

# ---------------------------------------------------------------- (B) terminated share by class
ax = mm_axes(fig, 80, top_y, 32, top_h)
style_axes(ax)
c = CR[CR.frame == "registry"].set_index("cls")
rows = [("AB_mAb", "Aβ antibodies", C_MAB), ("AB_secretase", "BACE/γ-secretase inhibitors", C_SEC),
        ("AB_vaccine", "Aβ vaccines", C_OTHER), ("AB_other", "Other Aβ-directed", C_OTHER),
        ("tau", "Tau-directed", C_OTHER), ("synuclein", "α-Synuclein-directed", C_OTHER),
        ("comparator_ad", "Other Alzheimer's trials", C_COMP)]
for i, (k, lab, col) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.barh(y, 100 * c.loc[k, "share"], height=0.62, color=col, lw=0)
    ax.plot([100 * c.loc[k, "lo"], 100 * c.loc[k, "hi"]], [y, y], color=INK, lw=0.6)
    ax.text(101, y, f"{int(c.loc[k, 'terminated'])}/{int(c.loc[k, 'n'])}", va="center", ha="left", fontsize=5.5)
ax.axvline(100 * c.loc["comparator_ad", "share"], color=GREY, lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[1] for r in rows][::-1])
ax.set_xlim(0, 100)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Terminated (%)")
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "B", dx_mm=-31)

# ---------------------------------------------------------------- (C) programs
ax = mm_axes(fig, 141, top_y, 23, top_h)
style_axes(ax)
P = PR[PR.cls == 1].copy()
cls_of = FR[FR.AS == 1].groupby("programme").cls.first()
P["sub"] = P.programme.map(cls_of)
P = P.sort_values(["frac", "n", "programme"], ascending=[True, True, False]).reset_index(drop=True)
for i, r in P.iterrows():
    col = C_MAB if r["sub"] == "AB_mAb" else C_SEC
    mk = "o" if r["sub"] == "AB_mAb" else "s"
    ax.scatter(100 * r.frac, i, s=6 + 5 * r.n, color=col, marker=mk, lw=0, zorder=3)
    ax.text(116, i, f"{int(r.t)}/{int(r.n)}", va="center", ha="left", fontsize=5, clip_on=False)
ax.axvline(100 * N["cluster"]["prog_frac_comp"], color=GREY, lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(range(len(P)))
ax.set_yticklabels(P.programme.str.replace("ly", "LY", regex=False).str.replace("evp-", "EVP-", regex=False)
                   .str.replace("abbv-", "ABBV-", regex=False), fontsize=5)
ax.set_ylim(-0.7, len(P) - 0.3)
ax.set_xlim(-8, 108)
ax.set_xticks([0, 50, 100])
ax.set_xlabel("Terminated (%)")
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "C", dx_mm=-16)

# ---------------------------------------------------------------- (D) sensitivity forest
ax = mm_axes(fig, 38, bot_y, 62, bot_h)
style_axes(ax)
R = T[T.frame == "registry"].set_index("label")
O = T[T.frame == "ondisease"].set_index("label")
S = N["sens"]
cl = N["cluster"]
items = [
    ("Main contrast", R.loc["two classes vs comparator"], C_MAB),
    ("Off-disease trials removed", O.loc["two classes vs comparator"], C_MAB),
    ("Sponsor class as a stratum", R.loc["sponsor class added as a stratum"], C_MAB),
    ("Start era as a stratum", R.loc["start era added as a stratum"], C_MAB),
    ("Industry-sponsored only", R.loc["industry-sponsored only"], C_MAB),
    ("Extension-type titles removed", R.loc["extension and long-term studies removed"], C_MAB),
    ("Cascade terminations removed", R.loc["terminations citing another trial or programme removed"], C_MAB),
    ("Both removed", R.loc["extensions and cascade terminations removed"], C_MAB),
    ("Business terminations removed", R.loc["business terminations removed"], C_MAB),
    ("Symptomatic titles removed", R.loc["symptomatic-indication titles removed from comparator"], C_MAB),
    ("Corrected secretase vocabulary", R.loc["corrected secretase vocabulary"], C_MAB),
    ("Programs resampled", dict(mh_or=N["main"]["or_"], lo=cl["boot_lo"], hi=cl["boot_hi"]), C_PROG),
    ("Clustered by sponsor", dict(mh_or=cl["gee_sponsor_or"], lo=cl["gee_sponsor_lo"], hi=cl["gee_sponsor_hi"]),
     C_PROG),
    ("One vote per program", dict(mh_or=cl["prog_or"], lo=cl["prog_lo"], hi=cl["prog_hi"]), C_PROG),
    ("Other Aβ, tau, α-synuclein", R.loc["remaining Aβ/tau/α-synuclein trials (two classes removed)"], C_OTHER),
]
for i, (lab, r, col) in enumerate(items):
    y = len(items) - 1 - i
    ax.plot([r["lo"], r["hi"]], [y, y], color=INK, lw=0.6, zorder=2)
    ax.scatter(r["mh_or"], y, s=10 if col == C_PROG else 12, color=col, lw=0, zorder=3,
               marker="D" if col == C_PROG else "o")
ax.axvline(1, color=GREY, lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(range(len(items)))
ax.set_yticklabels([it[0] for it in items][::-1], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(items) - 0.4)
log_x(ax, 0.5, 20, [0.5, 1, 2, 5, 10, 20])
ax.set_xlabel("Odds ratio of termination")
panel_letter(fig, ax, "D", dx_mm=-34)

# ---------------------------------------------------------------- (E) negative control and program bootstrap
ax = mm_axes(fig, 117, bot_y, 51, bot_h)
style_axes(ax)
bins = np.logspace(np.log10(0.25), np.log10(20), 46)
hp, _, _ = ax.hist(PM.mh_or, bins=bins, color=C_COMP, lw=0)
hb, _, _ = ax.hist(BS.mh_or, bins=bins, color=C_MAB, alpha=0.6, lw=0)
ymax = max(hp.max(), hb.max())
ax.text(0.5, ymax * 0.8, "Labels\nshuffled", ha="right", va="center", fontsize=5.5)
ax.text(6.6, ymax * 0.8, "Programs\nresampled", ha="left", va="center", fontsize=5.5)
ax.set_ylim(0, ymax * 1.05)
ax.axvline(N["main"]["or_"], color=INK, lw=0.7)
ax.axvline(1, color=GREY, lw=0.5, ls=(0, (2, 2)))
log_x(ax, 0.25, 20, [0.25, 0.5, 1, 2, 5, 10, 20])
ax.set_xlabel("Odds ratio of termination")
ax.set_ylabel("Draws")
panel_letter(fig, ax, "E", dx_mm=-9)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", site / "fig1.png")
print("wrote", FIG / "fig1.png")
