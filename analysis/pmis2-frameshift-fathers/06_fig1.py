"""Figure 1: a common East Asian PMIS2 frameshift that removes both membrane segments, and homozygous men who father
children (reads results/ and numbers.json only)."""
import json
import shutil
import sys

import pandas as pd
from matplotlib.patches import Rectangle

from common import FIG, HERE, MU, RES, SITE

sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import MM, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
fig = new_figure(height_mm=90)
W, HH = fig.get_size_inches() / MM

# A: protein products
P = N["protein"]
ax = mm_axes(fig, 40, 63, 120, 20)
ax.set_xlim(0, 152)
ax.set_ylim(0.3, 3.9)
rows = [(3.3, f"Reference ({P['ref_len']} aa)"), (2.1, f"c.69del ({P['mut_len']} aa)"),
        (0.9, f"Restart at Met{P['first_met']} ({P['reinit_len']} aa)")]
h = 0.5


def bar(y, a, b, color, ls="-", fill=True):
    ax.add_patch(Rectangle((a - 0.5, y - h / 2), b - a + 1, h, facecolor=color if fill else "white",
                           edgecolor=PAL["ink2"], lw=0.5, ls=ls))


bar(3.3, 1, P["ref_len"], PAL["light"])
for a, b in P["tm"]:
    bar(3.3, a, b, PAL["blue"])
bar(2.1, 1, P["native_aa"], PAL["light"])
bar(2.1, P["native_aa"] + 1, P["mut_len"], PAL["magenta"])
bar(0.9, P["first_met"], P["ref_len"], PAL["light"], ls=(0, (2, 1.5)))
for a, b in P["tm"]:
    if a >= P["first_met"]:
        bar(0.9, a, b, PAL["blue"], ls=(0, (2, 1.5)))
ax.plot([P["native_aa"] + 0.5] * 2, [3.3 + h / 2 + 0.05, 3.3 + h / 2 + 0.35], color=PAL["ink"], lw=0.6)
ax.text(P["native_aa"] + 0.5, 3.3 + h / 2 + 0.4, "c.69del (codon 24)", ha="center", va="bottom", fontsize=5.5)
for a, b in P["tm"]:
    ax.text((a + b) / 2, 3.3 + h / 2 + 0.1, "membrane segment", ha="center", va="bottom", fontsize=5)
ax.text(P["mut_len"] + 2, 2.1, "frameshifted tail, stop", va="center", fontsize=5.5)
for y, lab in rows:
    ax.text(-3, y, lab, ha="right", va="center", fontsize=6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([1, 25, 50, 75, 100, 125, 150])
ax.set_xlabel("Amino acid position (PMIS2)")
panel_letter(fig, ax, "A", dx_mm=-34, dy_mm=1.5)

# B: allele frequency by gnomAD ancestry group (exomes and genomes combined)
anc = pd.read_csv(RES / "gnomad_by_ancestry.tsv", sep="\t")
ax = mm_axes(fig, 32, 11, 30, 37)
style_axes(ax)
for i, r in enumerate(anc.itertuples()):
    y = len(anc) - i
    ax.barh(y, 100 * r.joint_af, color=PAL["magenta"] if r.group == "eas" else PAL["mid"], height=0.7)
    ax.text(100 * r.joint_af + 0.6, y, f"{r.joint_hom:,}", va="center", fontsize=5)
ax.set_yticks(range(len(anc), 0, -1))
ax.set_yticklabels(anc.name, fontsize=5.5)
ax.set_xlim(0, 30)
ax.set_xlabel("Deletion allele frequency (%)")
ax.text(30, len(anc) + 0.9, "Homozygotes at bar end", ha="right", va="bottom", fontsize=5)
panel_letter(fig, ax, "B", dx_mm=-26, dy_mm=3)

# C: homozygous parents in 1000 Genomes trios, observed and expected
T = N["trios"]
groups = [("EAS|father", "Fathers"), ("EAS|mother", "Mothers"), ("ALL|father", "Fathers"), ("ALL|mother", "Mothers")]
ax = mm_axes(fig, 82, 11, 34, 37)
style_axes(ax)
for i, (k, lab) in enumerate(groups):
    ax.bar(i, T[k]["hom_obs"], width=0.6, color=PAL["blue"] if "father" in k else PAL["mid"])
    ax.plot([i - 0.38, i + 0.38], [T[k]["hom_exp"]] * 2, color=PAL["ink"], lw=0.8)
    if "father" in k:
        ax.plot([i - 0.38, i + 0.38], [0, 0], color=PAL["red"], lw=1.6, solid_capstyle="butt", clip_on=False)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([g[1] for g in groups], fontsize=5.5)
ax.set_ylim(0, 21)
ax.set_ylabel("Homozygous parents")
ax.plot([-0.3, 0.05], [20.2, 20.2], color=PAL["ink"], lw=0.8)
ax.text(0.15, 20.2, "expected (Hardy-Weinberg)", va="center", fontsize=5)
ax.plot([-0.3, 0.05], [18.6, 18.6], color=PAL["red"], lw=1.6)
ax.text(0.15, 18.6, "expected if homozygous men were sterile", va="center", fontsize=5)
for x, lab in ((0.5, "East Asian trios"), (2.5, "All trios")):
    ax.text(x, -3.4, lab, ha="center", va="top", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=3 + 0)

# D: children fathered per deletion allele (Pan-UK Biobank), observed and the sterile-homozygote prediction
ax = mm_axes(fig, 135, 11, 32, 37)
style_axes(ax)
labs = [("EAS", "East Asian"), ("EUR", "European")]
for i, (g, lab) in enumerate(labs):
    x = N["panukb"][g]
    y = len(labs) - i
    lo, hi = sorted(x["pred"])
    ax.add_patch(Rectangle((lo, y - 0.28), hi - lo, 0.56, facecolor=PAL["magenta_light"], edgecolor="none"))
    ax.plot([x["lo95"], x["hi95"]], [y, y], color=PAL["ink"], lw=0.8)
    ax.plot([x["beta"]], [y], "o", ms=3, color=PAL["ink"], mew=0)
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks([2, 1])
ax.set_yticklabels([l for _, l in labs], fontsize=6)
ax.set_ylim(0.3, 2.9)
ax.set_xlim(-0.4, 0.15)
ax.set_xticks([-0.4, -0.3, -0.2, -0.1, 0, 0.1])
ax.set_xticklabels(["−0.4", "−0.3", "−0.2", "−0.1", "0", "0.1"])
ax.set_xlabel("Change in children fathered\nper deletion allele")
ax.add_patch(Rectangle((-0.39, 2.62), 0.03, 0.16, facecolor=PAL["magenta_light"], edgecolor="none"))
ax.text(-0.35, 2.7, "predicted if homozygous\nmen were sterile", va="center", fontsize=5)
panel_letter(fig, ax, "D", dx_mm=-18, dy_mm=3)

FIG.mkdir(exist_ok=True)
audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1")
