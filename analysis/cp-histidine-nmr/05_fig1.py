"""Figure 1: the CP-locus histidine signal is strong in Nightingale plasma NMR and weak or absent elsewhere, although
other histidine loci replicate; it is specific to histidine and does not follow ceruloplasmin amount.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies fig1.png to
site/assets/figures/cp-histidine-nmr/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from common import CP_LEAD  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
rep = pd.read_csv(RES / "replication.tsv", sep="\t", dtype={"chr": str})
ph = pd.read_csv(RES / "pheweb_traits.tsv", sep="\t")
cer = json.load(open(RES / "ceruloplasmin.json"))
CP, OTHER, NMR, MS = PAL["magenta"], PAL["mid"], PAL["violet"], PAL["blue"]

fig = new_figure(112)

# ---------------------------------------------------------------- A: rs10935742-C on histidine in each study
ax = mm_axes(fig, 33, 64, 40, 40)
style_axes(ax)
S = N["studies"]
rows = [("UK Biobank, NMR", N["ukb"]["cp_beta"], N["ukb"]["cp_se"], NMR),
        ("Estonian Biobank, NMR", S["estbb"]["cp_beta"], S["estbb"]["cp_se"], NMR),
        ("33 cohorts, NMR", S["karjalainen"]["cp_beta"], S["karjalainen"]["cp_se"], NMR),
        ("CLSA, mass spec.", S["clsa"]["cp_beta"], S["clsa"]["cp_se"], MS)]
for i, (lab, b, se, c) in enumerate(rows):
    y = len(rows) - i
    ax.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=c, lw=0.8)
    ax.scatter([b], [y], s=12, color=c, zorder=3, lw=0)
    ax.text(-0.125, y, lab, fontsize=6, ha="right", va="center")
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.axvline(N["ukb"]["cp_beta"], color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xlim(-0.12, 0.08)
ax.set_xticks([-0.1, -0.05, 0, 0.05])
ax.set_ylim(0.4, len(rows) + 0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Histidine per C allele (SD)")
panel_letter(fig, ax, "A", dx_mm=-31)


# ---------------------------------------------------------------- B, C: every UK Biobank lead in two other NMR studies
def scatter(ax, key, ylabel):
    g = rep[rep.study == key]
    o = g[~g.in_cp]
    ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
    ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
    lim = 0.13
    xs = np.array([-lim, lim])
    ax.plot(xs, xs, color=PAL["light"], lw=0.6, zorder=0)
    ax.plot(xs, S[key]["slope"] * xs, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.scatter(o.beta_ukb, o.beta_s, s=6, color=OTHER, lw=0, zorder=2)
    c = g[g.lead == CP_LEAD].iloc[0]
    ax.errorbar(c.beta_ukb, c.beta_s, yerr=1.96 * c.se_s, fmt="none", ecolor=CP, elinewidth=0.7, capsize=0, zorder=3)
    ax.scatter([c.beta_ukb], [c.beta_s], s=14, color=CP, lw=0, zorder=4)
    ax.text(c.beta_ukb + 0.012, c.beta_s, gene("CP"), fontsize=6, ha="left", va="center")
    ax.set_xlim(-0.11, 0.13)
    ax.set_ylim(-0.11, 0.13)
    ax.set_xticks([-0.1, 0, 0.1])
    ax.set_yticks([-0.1, 0, 0.1])
    ax.set_xlabel("UK Biobank (SD)")
    ax.set_ylabel(ylabel)


ax = mm_axes(fig, 95, 64, 30, 40)
style_axes(ax)
scatter(ax, "estbb", "Estonian Biobank (SD)")
panel_letter(fig, ax, "B", dx_mm=-10)
ax = mm_axes(fig, 140, 64, 30, 40)
style_axes(ax)
scatter(ax, "karjalainen", "33-cohort NMR meta-analysis (SD)")
panel_letter(fig, ax, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: rs10935742 across the 249 NMR traits
ax = mm_axes(fig, 14, 11, 84, 36)
style_axes(ax)
d = ph[ph.rsid == "rs10935742"].copy()
cats = list(dict.fromkeys(d.sort_values(["category", "phenocode"]).category))
d["cat_i"] = d.category.map({c: i for i, c in enumerate(cats)})
d = d.sort_values(["cat_i", "phenocode"]).reset_index(drop=True)
d["x"] = np.arange(len(d)) + d.cat_i * 3
d["lp"] = -np.log10(d.pval.clip(lower=1e-300))
his = d.phenocode == "His"
ax.scatter(d.x[~his], d.lp[~his], s=4, color=[PAL["mid"] if i % 2 else PAL["ink2"] for i in d.cat_i[~his]], lw=0)
ax.scatter(d.x[his], d.lp[his], s=14, color=CP, lw=0, zorder=3)
h = d[his].iloc[0]
ax.text(h.x + 4, h.lp, "Histidine", fontsize=6, ha="left", va="center")
ax.axhline(5, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
ax.set_xticks([])
ax.set_xlim(-3, d.x.max() + 3)
ax.set_ylim(0, 145)
ax.set_xlabel("249 NMR traits, grouped by class")
ax.set_ylabel("UK + Estonian Biobank, \u2212log$_{10}$ P")
panel_letter(fig, ax, "D", dx_mm=-10)

# ---------------------------------------------------------------- E: ceruloplasmin amount and NMR histidine
ax = mm_axes(fig, 125, 11, 44, 36)
style_axes(ax)
C = N["ceruloplasmin"]
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
xs = np.array([-0.7, 0.3])
for rs in cer:
    ax.plot(xs, cer[rs]["his_per_cer"] * xs, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)), zorder=1)
pts = [(C["cp_lead"], N["meta"]["rs10935742"]["beta"], N["meta"]["rs10935742"]["se"], CP, "rs10935742", (-0.03, -0.014, "right")),
       (C["cp_second"], N["meta"]["rs34004251"]["beta"], N["meta"]["rs34004251"]["se"], CP, "rs34004251",
        (-0.03, 0.016, "right")),
       (C["atp7b"], C["atp7b_his_beta"], C["atp7b_his_se"], MS, f"{gene('ATP7B')} H1069Q", (0.04, 0.03, "left"))]
for x, y, se, c, lab, (dx, dy, ha) in pts:
    ax.errorbar(x, y, yerr=1.96 * se, fmt="none", ecolor=c, elinewidth=0.7, capsize=0, zorder=2)
    ax.scatter([x], [y], s=14, color=c, lw=0, zorder=3)
    ax.text(x + dx, y + dy, lab, fontsize=6, ha=ha, va="center")
ax.set_xlim(-0.72, 0.32)
ax.set_ylim(-0.12, 0.3)
ax.set_xlabel("Serum ceruloplasmin per allele (SD)")
ax.set_ylabel("NMR histidine per allele (SD)")
panel_letter(fig, ax, "E", dx_mm=-12)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "cp-histidine-nmr"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
print("wrote figures/fig1")
