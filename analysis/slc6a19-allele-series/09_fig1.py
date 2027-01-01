#!/usr/bin/env python3
"""Figure 1 for slc6a19-allele-series: other SLC6A19 alleles reproduce D173N's kidney-marker effects but not its RDW.
Reads results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, gene, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402
from slc_common import LEAD  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "slc6a19-allele-series" / "fig1.png"

COL = {"creatinine": PAL["blue"], "cystatin_c": PAL["violet"], "rdw": PAL["magenta"]}
TLAB = {"creatinine": "Creatinine", "cystatin_c": "Cystatin C", "rdw": "RDW"}
C_LEAD = INK
pools = pd.read_csv(RES / "pools.tsv", sep="\t")
members = pd.read_csv(RES / "pool_members.tsv", sep="\t")
fr = pd.read_csv(RES / "fractions.tsv", sep="\t")
genes = pd.read_csv(RES / "locus_genes.tsv", sep="\t")


def pool(cohort, trait, name):
    return pools[(pools.cohort == cohort) & (pools.trait == trait) & (pools.pool == name)].iloc[0]


fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: locus schematic
axA = mm_axes(fig, 8, 66, 84, 38)
x0, x1 = 1.000, 1.250
axA.set_xlim(x0, x1)
axA.set_ylim(0, 10)
style_axes(axA)
for s in ("left",):
    axA.spines[s].set_visible(False)
axA.set_yticks([])
axA.set_xticks([1.00, 1.05, 1.10, 1.15, 1.20, 1.25])
axA.set_xticklabels(["1.00", "1.05", "1.10", "1.15", "1.20", "1.25"])
axA.set_xlabel("Chromosome 5 position (Mb, GRCh38)")
ygene = 3.2
axA.plot([x0, x1], [ygene, ygene], color=PAL["mid"], lw=0.6, zorder=1)
for g in genes.itertuples():
    a, b = max(g.start / 1e6, x0), min(g.end / 1e6, x1)
    key = g.gene in ("SLC6A19", "SLC12A7")
    axA.add_patch(Rectangle(
        (a, ygene - 0.55), b - a, 1.1, facecolor=PAL["light"] if key else PAL["faint"],
        edgecolor=INK if key else PAL["mid"], lw=0.5, zorder=2))
    if g.gene == "SLC6A18":   # too close to SLC6A19 for a centred label: put it below, right-aligned to the box end
        axA.text(b, ygene - 2.35, gene(g.gene), ha="right", va="top", fontsize=5.5)
    else:
        axA.text((a + b) / 2, ygene - 1.25, gene(g.gene), ha="center", va="top", fontsize=6 if key else 5.5)
pos_tag = N["rs111910553_grch38_pos"] / 1e6
pos_lead = int(LEAD.split("-")[1]) / 1e6   # D173N GRCh38 position, from slc_common.LEAD
# other alleles of the two primary pools (union) as a comb under the gene line
oth = members[(members.pool == "primary") & (members.trait == "rdw")].vid.unique()
for v in oth:
    p = int(v.split("-")[1]) / 1e6
    axA.plot([p, p], [ygene + 0.75, ygene + 1.75], color=PAL["blue"], lw=0.35, zorder=3)
axA.text(1.2135, ygene + 2.0, "other alleles", ha="center", va="bottom", fontsize=5.5)
# variants
ytick = 6.6
axA.plot([pos_tag, pos_tag], [ygene + 0.6, ytick - 0.4], color=PAL["magenta"], lw=1.0, zorder=3)
axA.scatter([pos_tag], [ytick], s=14, color=PAL["magenta"], zorder=4)
axA.text(pos_tag, ytick + 0.6, "rs111910553", ha="center", va="bottom", fontsize=6)
axA.plot([pos_lead, pos_lead], [ygene + 2.9, ytick - 0.4], color=C_LEAD, lw=1.0, zorder=3)
axA.scatter([pos_lead], [ytick], s=16, marker="D", color=C_LEAD, zorder=4)
axA.text(pos_lead, ytick + 0.6, "D173N", ha="center", va="bottom", fontsize=6)
# shared haplotype bracket
yb = ytick + 2.2
axA.plot([pos_tag, pos_tag, pos_lead, pos_lead], [yb - 0.35, yb, yb, yb - 0.35], color=INK, lw=0.5)
axA.text((pos_tag + pos_lead) / 2, yb + 0.25, f"same haplotype, {N['rs111910553_distance_kb']:.0f} kb apart",
         ha="center", va="bottom", fontsize=6)
axA.set_ylim(0, 10.6)
panel_letter(fig, axA, "A", dx_mm=-7)

# ------------------------------------------------------------------ B: UK Biobank, D173N vs pooled other alleles
axB = mm_axes(fig, 112, 66, 56, 38)
style_axes(axB)
traits = ["creatinine", "cystatin_c", "rdw"]
for i, t in enumerate(traits):
    b, lo, hi = N[f"genebass_d173n_{t}_beta"], N["derived"][f"genebass_d173n_{t}_lo"], N["derived"][f"genebass_d173n_{t}_hi"]
    axB.plot([i - 0.15, i - 0.15], [lo, hi], color=C_LEAD, lw=0.8)
    axB.scatter([i - 0.15], [b], marker="D", s=14, color=C_LEAD, zorder=3)
    r = pool("genebass", t, "primary")
    axB.plot([i + 0.15, i + 0.15], [r["mean"] - 1.96 * r["se"], r["mean"] + 1.96 * r["se"]], color=COL[t], lw=0.9)
    axB.scatter([i + 0.15], [r["mean"]], s=18, color=COL[t], edgecolor="white", linewidth=0.4, zorder=3)
axB.axhline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axB.set_xticks(range(3))
axB.set_xticklabels([TLAB[t] for t in traits])
axB.set_xlim(-0.6, 2.6)
axB.set_ylim(-0.2, 0.08)
axB.set_ylabel("Per-allele effect, UK Biobank (SD)")
axB.legend(handles=[Line2D([], [], marker="D", ls="", color=C_LEAD, ms=3.5, label="D173N"),
                    Line2D([], [], marker="o", ls="", color=PAL["mid"], ms=4, label="Other alleles, pooled")],
           loc="upper left", bbox_to_anchor=(0.0, 1.0))
panel_letter(fig, axB, "B", dx_mm=-12)

# ------------------------------------------------------------------ C: UK Biobank fractions across pool definitions
axC = mm_axes(fig, 37, 12, 42, 40)
style_axes(axC)
rows = [("primary", "Protein-altering"), ("missense", "Missense only"), ("pLoF_ac5", "Predicted LoF"),
        ("drop_heaviest", "Heaviest allele left out"), ("synonymous_control", "Synonymous (control)")]
off = {"creatinine": -0.22, "cystatin_c": 0.0, "rdw": 0.22}
for i, (name, lab) in enumerate(rows):
    for t in traits:
        r = fr[(fr.pool == name) & (fr.trait == t)].iloc[0]
        y = i + off[t]
        axC.plot([r.lo, r.hi], [y, y], color=COL[t], lw=0.8, solid_capstyle="butt")
        axC.scatter([r.fraction], [y], s=12, color=COL[t], zorder=3, edgecolor="white", linewidth=0.3)
axC.axvline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axC.axvline(1, color=PAL["ink2"], lw=0.6, ls=(0, (1, 1.5)), zorder=0)
axC.set_yticks(range(len(rows)))
axC.set_yticklabels([f"{lab} ({int(pool('genebass', 'rdw', name)['k'])})" for name, lab in rows])
axC.set_ylim(len(rows) - 0.5, -0.6)
axC.set_xlim(-1.0, 2.0)
axC.set_xticks([-1, 0, 1, 2])
axC.tick_params(axis="y", length=0)
axC.spines["left"].set_visible(False)
axC.set_xlabel("Fraction of D173N's effect")
axC.legend(handles=[Line2D([], [], marker="o", ls="", color=COL[t], ms=3.5, label=TLAB[t]) for t in traits],
           loc="lower right", bbox_to_anchor=(1.02, 0.0))
panel_letter(fig, axC, "C", dx_mm=-35)

# ------------------------------------------------------------------ D: All of Us per-allele RDW effects (funnel)
axD = mm_axes(fig, 92, 12, 36, 40)
style_axes(axD)
m = members[(members.cohort == "aou") & (members.trait == "rdw") & (members.pool == "primary")]
for cls, mk in (("missense", "o"), ("pLoF", "s"), ("inframe", "^")):
    s = m[m.cls == cls]
    axD.scatter(s.se, s.beta, s=7, marker=mk, color=PAL["mid"], edgecolor=PAL["ink2"], linewidth=0.3, zorder=2)
xs = np.linspace(0, 0.3, 50)
axD.plot(xs, 1.96 * xs, color=PAL["mid"], lw=0.5)
axD.plot(xs, -1.96 * xs, color=PAL["mid"], lw=0.5)
r = pool("aou", "rdw", "primary")
axD.axhline(r["mean"], color=COL["rdw"], lw=0.8, ls=(0, (3, 2)))
axD.scatter([N["aou_d173n_rdw_se"]], [N["aou_d173n_rdw_beta"]], marker="D", s=16, color=C_LEAD, zorder=4)
axD.text(N["aou_d173n_rdw_se"] + 0.012, N["aou_d173n_rdw_beta"], "D173N", ha="left", va="center", fontsize=6)
axD.set_xlim(0, 0.3)
axD.set_ylim(-0.65, 0.65)
axD.set_xlabel("Standard error")
axD.set_ylabel("Per-allele RDW effect, All of Us")
panel_letter(fig, axD, "D", dx_mm=-10)

# ------------------------------------------------------------------ E: All of Us, D173N vs pooled other alleles
axE = mm_axes(fig, 141, 12, 28, 40)
style_axes(axE)
for i, t in enumerate(["creatinine", "rdw"]):
    b, lo, hi = N[f"aou_d173n_{t}_beta"], N["derived"][f"aou_d173n_{t}_lo"], N["derived"][f"aou_d173n_{t}_hi"]
    axE.plot([i - 0.15, i - 0.15], [lo, hi], color=C_LEAD, lw=0.8)
    axE.scatter([i - 0.15], [b], marker="D", s=14, color=C_LEAD, zorder=3)
    r = pool("aou", t, "primary")
    axE.plot([i + 0.15, i + 0.15], [r["mean"] - 1.96 * r["se"], r["mean"] + 1.96 * r["se"]], color=COL[t], lw=0.9)
    axE.scatter([i + 0.15], [r["mean"]], s=18, color=COL[t], edgecolor="white", linewidth=0.4, zorder=3)
axE.axhline(0, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axE.set_xticks([0, 1])
axE.set_xticklabels(["Creatinine", "RDW"])
axE.set_xlim(-0.6, 1.6)
axE.set_ylim(-0.25, 0.08)
axE.set_ylabel("Per-allele effect, All of Us")
panel_letter(fig, axE, "E", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("09_fig1.py: done")
