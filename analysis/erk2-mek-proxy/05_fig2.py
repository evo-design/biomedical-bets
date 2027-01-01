#!/usr/bin/env python3
"""Figure 2: the ERK2-over-ERK1 contrast depends on the CRISPR pipeline, and ERK1 scores agree poorly across methods.

Reads results/ (step 02) only. Writes figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/erk2-mek-proxy/.
"""
import shutil
import sys
from pathlib import Path

import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, gene, audit_text, save  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "erk2-mek-proxy"
ERK2 = PAL["magenta"]
ERK1 = PAL["blue"]
GREY = PAL["mid"]

ct = pd.read_csv(RES / "contrasts.tsv", sep="\t").set_index(["screen", "label"])
cc = pd.read_csv(RES / "concordance.tsv", sep="\t").set_index("comparison")
sc = pd.read_csv(RES / "assay_scores.tsv", sep="\t", index_col=0)

fig = new_figure(height_mm=66)

# ---------------------------------------------------------------- (A) ERK2-minus-ERK1 contrast by assay
ax = mm_axes(fig, 33, 12, 36, 47)
style_axes(ax)
rows = [("full", "DepMap Chronos", INK), ("plus_five", "+ five upstream", INK),
        ("no_skin_no_braf_hotspot", f"No skin or {gene('BRAF')} hotspot", INK), ("rnai_full", "DEMETER2 RNAi", INK),
        ("chronos_on_projectscore_lines", "Chronos, Project Score lines", INK),
        ("projectscore_full", "Project Score", PAL["violet"]),
        ("projectscore_lineage_background", "Project Score, light adjustment", PAL["violet"])]
for i, (lbl, _, c) in enumerate(rows):
    for scr, off, filled in (("GDSC2", -0.17, True), ("GDSC1", 0.17, False)):
        r = ct.loc[(scr, lbl)]
        ax.plot([r.lo, r.hi], [i + off, i + off], color=c, lw=0.8, zorder=2)
        ax.scatter([r["diff"]], [i + off], s=11, lw=0.8, zorder=3, facecolor=c if filled else "white", edgecolor=c)
ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=0)
ax.axhline(4.5, color=PAL["light"], lw=0.5, zorder=0)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([t for _, t, _ in rows])
ax.set_ylim(len(rows) - 0.4, -0.6)
ax.tick_params(axis="y", length=0, pad=2)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.15, 0.46)
ax.set_xticks([0, 0.2, 0.4])
ax.set_xlabel("ERK2 minus ERK1 coefficient")
h = [Line2D([], [], marker="o", ls="", ms=3.2, color=INK, mew=0.8, label="GDSC2"),
     Line2D([], [], marker="o", ls="", ms=3.2, mfc="white", mec=INK, mew=0.8, label="GDSC1")]
ax.legend(handles=h, loc="upper right", bbox_to_anchor=(1.06, 1.04), handletextpad=0.2)
panel_letter(fig, ax, "A", dx_mm=-32)

# ---------------------------------------------------------------- (B, C) CRISPR against RNAi, one gene each
both = sc.dropna(subset=["chronos_MAPK1", "chronos_MAPK3", "rnai_MAPK1", "rnai_MAPK3"]).sort_index()
both = both.drop_duplicates("PatientID")   # one model per donor, as in concordance.tsv
for letter, g, c, x0 in (("B", "MAPK1", ERK2, 82), ("C", "MAPK3", ERK1, 113)):
    ax = mm_axes(fig, x0, 12, 26, 47)
    style_axes(ax)
    ax.scatter(both[f"chronos_{g}"], both[f"rnai_{g}"], s=2.5, color=c, lw=0, alpha=0.75, zorder=2)
    ax.set_xlim(-2.15, 0.7)
    ax.set_ylim(-1.6, 0.7)
    ax.set_xticks([-2, -1, 0])
    ax.set_yticks([-1.5, -1.0, -0.5, 0, 0.5])
    ax.set_xlabel("CRISPR (Chronos)")
    if letter == "B":
        ax.set_ylabel("RNAi (DEMETER2)")
    else:
        ax.set_yticklabels([])
    ax.text(0.04, 0.97, f"{gene(g)}", transform=ax.transAxes, ha="left", va="top", fontsize=6.5)
    panel_letter(fig, ax, letter, dx_mm=-9 if letter == "B" else -4)

# ---------------------------------------------------------------- (D) agreement between methods
ax = mm_axes(fig, 151, 12, 19, 47)
style_axes(ax)
groups = [("crispr_rnai_all_donors", "RNAi"), ("chronos_projectscore_all_donors", "Project\nScore")]
w = 0.36
for i, (key, _) in enumerate(groups):
    ax.bar(i - w / 2 - 0.02, cc.loc[key, "rho_MAPK1"], width=w, color=ERK2, lw=0)
    ax.bar(i + w / 2 + 0.02, cc.loc[key, "rho_MAPK3"], width=w, color=ERK1, lw=0)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([t for _, t in groups], fontsize=6, linespacing=1.0)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 0.8)
ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
ax.set_ylabel("Correlation with Chronos")
h = [Line2D([], [], marker="s", ls="", ms=3.5, color=ERK2, mew=0, label=gene("MAPK1")),
     Line2D([], [], marker="s", ls="", ms=3.5, color=ERK1, mew=0, label=gene("MAPK3"))]
ax.legend(handles=h, loc="upper left", bbox_to_anchor=(-0.05, 1.04), handletextpad=0.1)
panel_letter(fig, ax, "D", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig2.png")
print("wrote", out)
