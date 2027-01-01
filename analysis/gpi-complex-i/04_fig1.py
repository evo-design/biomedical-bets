#!/usr/bin/env python3
"""Figure 1: lines with low complex I protein depend selectively on GPI.

Reads results/ (step 02) only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/gpi-complex-i/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Ellipse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "gpi-complex-i"
LOW = PAL["magenta"]
BROAD = PAL["blue"]
GREY = PAL["mid"]

gly = pd.read_csv(RES / "glycolysis_t.tsv", sep="\t")
scan = pd.read_csv(RES / "genomewide_unit.tsv", sep="\t")
rob = pd.read_csv(RES / "robustness.tsv", sep="\t")
cont = pd.read_csv(RES / "continuous_score.tsv", sep="\t")
lines = pd.read_csv(RES / "lines_gpi.tsv", sep="\t", index_col=0)
GENES = ["SLC2A1", "HK2", "GPI", "PFKP", "ALDOA", "TPI1", "GAPDH", "PGK1", "ENO1", "PKM", "LDHA", "G6PD"]


def rob_n(grp, an):
    """(lines called, lines fitted) for a GPI row of the robustness table."""
    r = rob[(rob.group == grp) & (rob.analysis == an) & (rob.gene == "GPI")].iloc[0]
    return int(r.n_call), int(r.n)


def set_n(st):
    return int(gly[gly.set == st].n_call.iloc[0])


def cont_n(ds):
    return int(cont[(cont.dataset == ds) & (cont.gene == "GPI")].n.iloc[0])

fig = new_figure(height_mm=128)

# ---------------------------------------------------------------- (A) schematic
ax = mm_axes(fig, 3, 74, 50, 50)
ax.set_xlim(0, 50)
ax.set_ylim(0, 50)
ax.axis("off")


def node(x, y, text, **kw):
    ax.text(x, y, text, ha="center", va="center", fontsize=6.5, **kw)


def arrow(x0, y0, x1, y1, color=INK, lw=0.7, ls="-"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, color=color, lw=lw,
                                 linestyle=ls, shrinkA=0, shrinkB=0))


node(9, 45, "Glucose")
arrow(9, 43, 9, 38.5)
node(9, 36.5, "G6P")
arrow(9, 34.5, 9, 28.5, color=LOW, lw=1.4)
ax.text(11.2, 31.5, "GPI", ha="left", va="center", fontsize=6.5)
node(9, 26.5, "F6P")
arrow(9, 24.5, 9, 20)
node(9, 18, "Pyruvate")
arrow(9, 16, 9, 11.5)
node(9, 9.5, "Lactate")
# mitochondrion with a faded complex I
ax.add_patch(Ellipse((35, 22), 26, 17, fc=PAL["faint"], ec=PAL["ink2"], lw=0.6))
ax.add_patch(FancyBboxPatch((27.5, 19.5), 6.5, 5, boxstyle="round,pad=0.3", fc="white", ec=LOW, lw=0.8, ls=(0, (2, 1.2))))
node(30.75, 22, "I")
ax.add_patch(FancyBboxPatch((37, 19.5), 6.5, 5, boxstyle="round,pad=0.3", fc=PAL["light"], ec=PAL["ink2"], lw=0.5))
node(40.25, 22, "O$_2$")
arrow(34.6, 22, 36.6, 22, color=PAL["ink2"], lw=0.5)
node(35, 36, "Low complex I protein\n(NDUFS4, NDUFS7 or NDUFV2)", linespacing=1.1)
arrow(14.5, 18, 22.3, 20, color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)))
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)

# ---------------------------------------------------------------- (B) genome-wide scan
ax = mm_axes(fig, 70, 78, 40, 42)
style_axes(ax)
bins = np.arange(-6.2, 5.01, 0.2)
ax.hist(scan.loc[scan.gene != "GPI", "t"], bins=bins, color=GREY, lw=0)
ax.set_yscale("log")
ax.set_ylim(0.7, 5000)
g = scan[scan.gene == "GPI"].iloc[0]
ax.bar(g.t, 1, width=0.2, color=LOW, lw=0, bottom=0.0001)
ax.scatter([g.t], [1.6], s=10, color=LOW, lw=0, zorder=3)
ax.annotate("GPI", xy=(g.t, 2.2), xytext=(g.t, 12), ha="center", fontsize=6.5,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK))
s2 = scan.iloc[1]
ax.annotate(s2.gene, xy=(s2.t, 1.3), xytext=(s2.t + 0.4, 40), ha="center", fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK))
ax.set_xlim(-6.4, 5)
ax.set_xlabel("t, low complex I lines vs others")
ax.set_ylabel("Genes")
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- (C) per-line GPI effect
ax = mm_axes(fig, 128, 78, 40, 42)
style_axes(ax)
rng = np.random.default_rng(0)
y = lines["GPI_lineage_centered"]
for i, (sel, col, s) in enumerate(((~lines.unit_low.astype(bool), GREY, 2), (lines.unit_low.astype(bool), LOW, 7))):
    v = y[sel].values
    ax.scatter(i + rng.uniform(-0.28, 0.28, len(v)), v, s=s, color=col, lw=0, alpha=0.8 if i == 0 else 1, zorder=2)
    q = np.percentile(v, [25, 50, 75])
    ax.plot([i - 0.36, i + 0.36], [q[1], q[1]], color=INK, lw=1.0, zorder=3)
    ax.plot([i, i], [q[0], q[2]], color=INK, lw=0.6, zorder=3)
ax.axhline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=1)
ax.set_xticks([0, 1])
n_low = int(lines.unit_low.sum())
ax.set_xticklabels([f"Other\n({len(lines) - n_low:,})", f"Low complex I\n({n_low})"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylabel(f"{gene('GPI')} gene effect, lineage centered")
panel_letter(fig, ax, "C", dx_mm=-12)

# ---------------------------------------------------------------- (D) glycolytic genes, narrow vs broad set
ax = mm_axes(fig, 17, 10, 36, 44)
style_axes(ax)
yy = np.arange(len(GENES))[::-1]
for st, col, lab in (("any_nduf", BROAD, f"Any complex I subunit low ({set_n('any_nduf')})"),
                     ("unit", LOW, f"NDUFS4, S7 or V2 low ({set_n('unit')})")):
    t = gly[gly.set == st].set_index("gene").loc[GENES, "t"].values
    ax.scatter(t, yy, s=12, color=col, zorder=3, lw=0, label=lab)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(yy)
ax.set_yticklabels([gene(g_) for g_ in GENES])
ax.set_xlim(-6.5, 1.5)
ax.set_xlabel("t, gene effect")
ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1, fontsize=6, handletextpad=0.2)
panel_letter(fig, ax, "D", dx_mm=-14, dy_mm=8)

# ---------------------------------------------------------------- (E) robustness, RNAi and genetic loss
rows = [
    ("CRISPR", "all", "All lines ({} of {:,})".format(*rob_n("CRISPR", "all")), LOW),
    ("CRISPR", "one_per_patient", "One line per patient", LOW),
    ("CRISPR", "solid_only", "Solid lineages only", LOW),
    ("CRISPR", "no_thyroid", "No thyroid lines", LOW),
    ("CRISPR", "no_thyroid_no_blood", "No thyroid or blood lines", LOW),
    ("CRISPR", "plus_noise_screen_covariates", "Plus noise and screen covariates", LOW),
    ("RNAi", "DEMETER2", "RNAi screens ({} of {:,})".format(*rob_n("RNAi", "DEMETER2")), BROAD),
    ("genetic", "nuclear_NDUF_loss", f"Nuclear NDUF gene loss ({rob_n('genetic', 'nuclear_NDUF_loss')[0]})", GREY),
    ("genetic", "MT-ND_loss", f"Mitochondrial ND gene loss ({rob_n('genetic', 'MT-ND_loss')[0]})", GREY),
]
ax = mm_axes(fig, 101, 10, 24, 44)
style_axes(ax)
yy = np.arange(len(rows))[::-1]
for yi, (grp, an, lab, col) in zip(yy, rows):
    t = rob[(rob.group == grp) & (rob.analysis == an) & (rob.gene == "GPI")].t.iloc[0]
    ax.plot([0, t], [yi, yi], color=col, lw=0.9, zorder=2)
    ax.scatter([t], [yi], s=12, color=col, zorder=3, lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(yy)
ax.set_yticklabels([r[2] for r in rows])
ax.set_xlim(-7, 0.6)
ax.set_xlabel(f"{gene('GPI')} t")
panel_letter(fig, ax, "E", dx_mm=-40, dy_mm=8)

# ---------------------------------------------------------------- (F) continuous complex I protein score
ax = mm_axes(fig, 143, 10, 25, 44)
style_axes(ax)
yy = np.arange(len(GENES))[::-1]
for ds, col, lab in (("ccle", PAL["violet_mid"], f"CCLE ({cont_n('ccle')})"),
                     ("procan", PAL["dusty_dark"], f"ProCan ({cont_n('procan')})")):
    t = cont[cont.dataset == ds].set_index("gene").loc[GENES, "t"].values
    ax.scatter(t, yy, s=12, color=col, zorder=3, lw=0, label=lab)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
ax.set_yticks(yy)
ax.set_yticklabels([gene(g_) for g_ in GENES])
ax.set_xlim(-1.5, 8.8)
ax.set_xlabel("t, lower complex I score")
ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1, fontsize=6, handletextpad=0.2)
panel_letter(fig, ax, "F", dx_mm=-12, dy_mm=8)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig1.png")
print("wrote", out)
