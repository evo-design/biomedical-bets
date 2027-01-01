"""Figure 1: plasma FAD tracks circulating PCYOX1 across independent genetic instruments, although PCYOX1 is too
scarce to carry most plasma FAD. Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and copies
fig1.png to site/assets/figures/pcyox1-plasma-fad/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
man = pd.read_csv(RES / "clsa_manhattan.tsv", sep="\t", dtype={"chromosome": str})
loc = pd.read_csv(RES / "clsa_locus.tsv", sep="\t")
mem = pd.read_csv(RES / "ot_members.tsv", sep="\t")
sets = pd.read_csv(RES / "ot_sets.tsv", sep="\t")
forest = pd.read_csv(RES / "forest_rs2706762.tsv", sep="\t")
ins = pd.read_csv(RES / "instruments.tsv", sep="\t")
CIS, TRANS, FADC, PROT = PAL["magenta"], PAL["blue"], PAL["magenta"], PAL["violet"]

fig = new_figure(118)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 3, 66, 50, 46)
ax.set_xlim(0, 50); ax.set_ylim(0, 46); ax.axis("off")
ax.add_patch(Circle((13, 26), 10, facecolor=PAL["wheat"], edgecolor="none", alpha=0.6))
ax.text(10, 33, "lipoprotein", ha="center", va="center", fontsize=6)
ax.add_patch(Ellipse((18, 20), 12, 7, facecolor=PAL["violet_light"], edgecolor=PROT, lw=0.6))
ax.add_patch(Circle((21.6, 20), 1.4, facecolor=FADC, edgecolor="none"))
ax.text(16.2, 20, "PCYOX1", ha="center", va="center", fontsize=5.5)
for (x, y) in [(5.5, 7.5), (9, 5), (12.5, 8.5)]:
    ax.add_patch(Circle((x, y), 1.1, facecolor=FADC, edgecolor="none", alpha=0.45))
ax.text(9, 1.0, "other plasma FAD", ha="center", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((26, 14), (36.5, 14), arrowstyle="-|>", mutation_scale=7, lw=0.7, color=INK))
ax.text(31.2, 15.8, "extraction", ha="center", va="bottom", fontsize=6)
ax.add_patch(Circle((40.5, 14), 1.4, facecolor=FADC, edgecolor="none"))
ax.add_patch(Circle((44, 14), 1.4, facecolor=FADC, edgecolor="none", alpha=0.45))
ax.text(42.2, 9.8, "measured FAD", ha="center", va="center", fontsize=6)
ax.text(36, 31.5, "S149F lowers\nPCYOX1", ha="center", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((32, 29), (24.5, 22.5), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=INK,
                             linestyle=(0, (2, 1.5))))
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)

# ---------------------------------------------------------------- B: genome-wide FAD associations
ax = mm_axes(fig, 62, 70, 66, 40)
style_axes(ax)
CAP = 22
chroms = [str(k) for k in range(1, 23)]
off, ticks, x0 = {}, [], 0
for c in chroms:
    mx = man.loc[man.chromosome == c, "base_pair_location"].max()
    off[c] = x0; ticks.append(x0 + mx / 2); x0 += mx + 2e7
man["gx"] = [off[c] + p for c, p in zip(man.chromosome, man.base_pair_location)]
man["lp"] = -np.log10(man.p_value)
HL = {"PCYOX1": ("2", 70_261_338), "MHC": ("6", 31_461_735), "TM6SF2": ("19", 19_268_740), "QSOX1": ("1", 180_194_255)}
hl = np.zeros(len(man), bool)
for c, p in HL.values():
    hl |= (man.chromosome == c).values & (np.abs(man.base_pair_location - p) < 500_000).values
cols = np.where(np.isin(man.chromosome, chroms[::2]), PAL["mid"], PAL["mid2"])
lo = ~hl
ax.scatter(man.gx[lo], np.minimum(man.lp[lo], CAP), s=1.2, c=cols[lo], lw=0, rasterized=True)
ax.scatter(man.gx[hl], np.minimum(man.lp[hl], CAP), s=2.5, c=PAL["violet"], lw=0, rasterized=True)
over = man[man.lp > CAP]
ax.scatter(over.gx, np.full(len(over), CAP), s=10, marker="^", color=PAL["violet"], lw=0, zorder=3)
ax.axhline(-np.log10(5e-8), color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
for name, (c, p) in HL.items():
    sub = man[(man.chromosome == c) & (np.abs(man.base_pair_location - p) < 500_000)]
    y = min(sub.lp.max(), CAP)
    lab = {"PCYOX1": f"{gene('PCYOX1')} (P = 10$^{{{int(np.floor(np.log10(N['clsa']['p'])))}}}$)", "MHC": "MHC", "TM6SF2": gene("TM6SF2"), "QSOX1": gene("QSOX1")}[name]
    dx = {"PCYOX1": 0.9e8, "MHC": 0.25e8, "TM6SF2": -0.5e8, "QSOX1": 0.0}[name]
    dy = 0.8
    ha = {"PCYOX1": "left", "MHC": "left", "TM6SF2": "center", "QSOX1": "center"}[name]
    rot = 90 if name == "QSOX1" else 0
    ax.text(off[c] + p + dx, y + dy, lab, fontsize=6, ha=ha, va="bottom", rotation=rot)
ax.set_xticks([ticks[i] for i in range(0, 22, 3)] + [ticks[21]])
ax.set_xticklabels([chroms[i] for i in range(0, 22, 3)] + ["22"])
ax.set_xlim(-2e7, x0)
ax.set_ylim(0, CAP + 4)
ax.set_xlabel("Chromosome")
ax.set_ylabel("Plasma FAD, \u2212log$_{10}$ P")
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------------------------------------------------------- C: the PCYOX1 locus
ax = mm_axes(fig, 140, 70, 29, 40)
style_axes(ax)
s2 = sets[(sets.studyId == "GCST90200376") & (sets.leadVariantId != "2_70261338_C_T")].id.iloc[0]
s2pos = set(int(v.split("_")[1]) for v in mem[mem.credibleSetId == s2].variantId)
loc["lp"] = -np.log10(loc.p_value)
inset = loc.base_pair_location.isin(s2pos)
ax.scatter(loc.base_pair_location[~inset] / 1e6, loc.lp[~inset], s=1.5, color=PAL["mid"], lw=0, rasterized=True)
ax.scatter(loc.base_pair_location[inset] / 1e6, loc.lp[inset], s=3, color=PAL["blue"], lw=0, zorder=2)
m = loc[loc.base_pair_location == 70_261_338].iloc[0]
ax.scatter([m.base_pair_location / 1e6], [m.lp], s=16, color=CIS, edgecolor="white", lw=0.5, zorder=3)
ax.text(m.base_pair_location / 1e6 - 0.01, m.lp, "S149F", fontsize=6, ha="right", va="center")
k = loc[loc.base_pair_location == 70_200_444].iloc[0]
ax.scatter([k.base_pair_location / 1e6], [k.lp], s=10, color=PAL["blue"], edgecolor="white", lw=0.5, zorder=3)
ax.annotate("rs72902450", xy=(k.base_pair_location / 1e6, k.lp), xytext=(k.base_pair_location / 1e6 - 0.03, k.lp + 14),
            fontsize=6, ha="center", va="bottom", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0.5, shrinkB=2))
ax.set_xlim(70.01, 70.51)
ax.set_xticks([70.1, 70.3, 70.5])
ax.set_ylim(0, 100)
ax.set_xlabel("Chromosome 2 (Mb)")
ax.set_ylabel("Plasma FAD, \u2212log$_{10}$ P")
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: rs2706762-T on PCYOX1 and FAD
ax = mm_axes(fig, 30, 11, 38, 44)
style_axes(ax)
rows = [(r.label, r.beta, r.se, PROT) for r in forest.itertuples()]
rows += [("FAD, CLSA", N["clsa"]["beta"], N["clsa"]["se"], FADC),
         ("FAD, METSIM", N["metsim"]["beta"], N["metsim"]["se"], FADC)]
labels = {"Fenland": "Fenland", "AGES": "AGES 2018", "Iceland": "AGES 2022", "Shetland": "Shetland", "CSF": "Spinal fluid",
          "Mass spectrometry": "Plasma, mass spec."}
for i, (lab, b, se, c) in enumerate(rows):
    y = len(rows) - i - (0.6 if i >= 6 else 0)
    ax.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=c, lw=0.8)
    ax.scatter([b], [y], s=12, color=c, zorder=3, lw=0)
    ax.text(-1.32, y, labels.get(lab, lab), fontsize=6, ha="right", va="center")
ax.axvline(0, color=PAL["ink2"], lw=0.5)
ax.set_xlim(-1.25, 0.05)
ax.set_ylim(0.0, len(rows) + 0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.text(-1.32, len(rows) + 0.75, "PCYOX1 protein", fontsize=6, ha="right", va="bottom")
ax.set_xlabel("Effect of S149F allele (SD)")
panel_letter(fig, ax, "D", dx_mm=-27)

# ---------------------------------------------------------------- E: instruments
ax = mm_axes(fig, 84, 11, 38, 44)
style_axes(ax)
xs = np.linspace(-0.95, 0.6, 10)
ax.plot(xs, N["ivw_all"]["slope"] * xs, color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0); ax.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
lab = {"rs2706762": "S149F", "rs72902450": "rs72902450", "rs62395307": "MHC", "rs58542926": f"{gene('TM6SF2')} E167K",
       "rs668948": gene("APOB"), "rs483082": gene("APOE"), "rs174556": gene("FADS")}
pos = {"rs2706762": (0.05, -0.05, "left"), "rs72902450": (-0.06, 0.035, "right"), "rs62395307": (0.02, -0.075, "left"),
       "rs58542926": (0.05, -0.035, "left"), "rs668948": (-0.03, 0.03, "right"), "rs483082": (0.03, -0.045, "left"),
       "rs174556": (-0.03, -0.045, "right")}
for r in ins.itertuples():
    c = CIS if r.kind.startswith("cis") else TRANS
    ax.errorbar(r.ms_beta, r.fad_beta, xerr=1.96 * r.ms_se, yerr=1.96 * r.fad_se, fmt="none", ecolor=c, elinewidth=0.6,
                capsize=0, zorder=2)
    ax.scatter([r.ms_beta], [r.fad_beta], s=14, color=c, zorder=3, lw=0)
    dx, dy, ha = pos[r.rsid]
    ax.text(r.ms_beta + dx, r.fad_beta + dy, lab[r.rsid], fontsize=6, ha=ha, va="center")
ax.set_xlim(-0.98, 0.62)
ax.set_ylim(-0.58, 0.36)
ax.set_xlabel("PCYOX1 protein, mass spec. (SD)")
ax.set_ylabel("Plasma FAD, CLSA (SD)")
panel_letter(fig, ax, "E", dx_mm=-10)

# ---------------------------------------------------------------- F: amounts
ax = mm_axes(fig, 145, 11, 24, 44)
style_axes(ax)
vals = [N["stoich"]["pcyox1_nM"], N["stoich"]["implied_drop_nM"], N["stoich"]["fad_1999_nM"], N["stoich"]["fad_2002_nM"]]
cols = [PROT, PAL["magenta_light"], FADC, FADC]
labs = ["PCYOX1", "FAD drop per\nS149F allele", "FAD, cohort 1", "FAD, cohort 2"]
ys = [3, 2, 1, 0]
ax.barh(ys, vals, color=cols, height=0.62)
ax.set_yticks(ys)
ax.set_yticklabels(labs, fontsize=6)
ax.set_ylim(-0.6, 3.6)
ax.set_xlim(0, 80)
ax.set_xticks([0, 25, 50, 75])
ax.set_xlabel("Plasma level (nM)")
panel_letter(fig, ax, "F", dx_mm=-19)

audit_text(fig)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "pcyox1-plasma-fad"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(HERE / "figures" / "fig1.png", site / "fig1.png")
