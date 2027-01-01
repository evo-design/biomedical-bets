"""Figure 1: a protein-only MS score on the published 22-peptide CSF panel follows oligoclonal-band status more than
diagnosis, so it ranks OCB-positive non-MS demyelination above OCB-negative MS.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, Rectangle

A = Path(__file__).resolve().parent
REPO = A.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

R = A / "results"
NUM = json.load(open(A / "numbers.json"))
DM = "AIM_DM_nMS"
te = pd.read_csv(R / "test_scores.tsv", sep="\t")
auc = pd.read_csv(R / "auc_strata.tsv", sep="\t")
within = pd.read_csv(R / "within_diagnosis_ocb.tsv", sep="\t")
C_MS, C_DM = PAL["magenta"], PAL["blue"]


def get(scorer, i, j, subset="all_records"):
    t = auc[(auc.subset == subset) & (auc.scorer == scorer) & (auc.comparator == DM) & (auc.ms_ocb == i) & (auc.comp_ocb == j)]
    assert len(t) == 1, (scorer, i, j, subset)
    return t.iloc[0]


fig = new_figure(118)

# ------------------------------------------------------------------ (A) the four groups and the two pairings
ax = mm_axes(fig, 4, 68, 46, 44)
ax.set_xlim(0, 46); ax.set_ylim(0, 46); ax.axis("off")
cells = {("MS", "positive"): (14, 25), ("MS", "negative"): (31, 25), (DM, "positive"): (14, 6), (DM, "negative"): (31, 6)}
n = te.groupby(["grp", "ocb"]).size()
for (g, o), (x0, y0) in cells.items():
    ax.add_patch(Rectangle((x0, y0), 13, 12, fc=(PAL["magenta_light"] if g == "MS" else PAL["blue_light"]), ec=INK, lw=0.5))
    ax.text(x0 + 6.5, y0 + 6, f"n = {n[(g, o)]}", ha="center", va="center", fontsize=6)
ax.text(20.5, 39, "OCB+", ha="center", va="bottom", fontsize=7)
ax.text(37.5, 39, "OCB\u2212", ha="center", va="bottom", fontsize=7)
ax.text(12.5, 31, "MS", ha="right", va="center", fontsize=7)
ax.text(12.5, 12, "Non-MS\ndemyelination", ha="right", va="center", fontsize=7)
ax.add_patch(FancyArrowPatch((25.5, 26.5), (32.5, 16.5), arrowstyle="<->", mutation_scale=6, color=INK, lw=0.6))
ax.add_patch(FancyArrowPatch((32.5, 26.5), (25.5, 16.5), arrowstyle="<->", mutation_scale=6, color=INK, lw=0.6, ls=(0, (2, 1.5))))
panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=-0.5)

# ------------------------------------------------------------------ (B) panel score by diagnosis and OCB status
ax = mm_axes(fig, 62, 70, 46, 40)
style_axes(ax)
order = [("MS", "positive"), (DM, "positive"), ("MS", "negative"), (DM, "negative")]
rng = np.random.default_rng(5)
for k, (g, o) in enumerate(order):
    v = te[(te.grp == g) & (te.ocb == o)].panel.values
    x = k + rng.uniform(-0.28, 0.28, len(v))
    col = C_MS if g == "MS" else C_DM
    ax.scatter(x, v, s=4, color=col, lw=0, alpha=0.8, zorder=2)
    ax.plot([k - 0.34, k + 0.34], [np.median(v)] * 2, color=INK, lw=1.0, zorder=3)
ax.set_xticks(range(4))
ax.set_xticklabels(["MS", "Non-MS\ndemyel.", "MS", "Non-MS\ndemyel."])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, 3.6)
ax.set_ylabel("Panel MS score (log-odds)")
yl = ax.get_ylim()
ax.set_ylim(yl[0], yl[1] + 1.2)
for x0, lab in [(0.5, "OCB+"), (2.5, "OCB\u2212")]:
    ax.plot([x0 - 0.75, x0 + 0.75], [yl[1] + 0.55] * 2, color=INK, lw=0.5)
    ax.text(x0, yl[1] + 0.75, lab, ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-9)

# ------------------------------------------------------------------ (C) within-diagnosis OCB separation vs diagnosis
ax = mm_axes(fig, 134, 70, 34, 40)
style_axes(ax)
rows = [("OCB+ vs OCB\u2212\nwithin MS", within[(within.scorer == "panel") & (within.group == "MS")].iloc[0]),
        ("OCB+ vs OCB\u2212\nwithin non-MS\ndemyelination", within[(within.scorer == "panel") & (within.group == DM)].iloc[0]),
        ("MS vs non-MS\ndemyelination", get("panel", "all", "all"))]
for k, (lab, row) in enumerate(rows):
    col = PAL["violet"] if k < 2 else PAL["ink2"]
    ax.plot([row.lo, row.hi], [k, k], color=col, lw=1.0)
    ax.scatter([row.auc], [k], s=16, color=col, zorder=3, lw=0)
ax.set_yticks(range(3))
ax.set_yticklabels([r[0] for r in rows])
ax.invert_yaxis()
ax.axvline(0.5, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
ax.set_xlim(0.45, 1.0)
ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
ax.set_ylim(2.5, -0.5)
ax.set_xlabel("AUC of the panel score")
panel_letter(fig, ax, "C", dx_mm=-20)

# ------------------------------------------------------------------ (D) AUC by pairing for four scorers
ax = mm_axes(fig, 36, 11, 62, 38)
style_axes(ax)
pairs = [("all", "all", "All MS vs all non-MS"), ("positive", "positive", "OCB+ MS vs OCB+"),
         ("negative", "negative", "OCB\u2212 MS vs OCB\u2212"), ("positive", "negative", "OCB+ MS vs OCB\u2212"),
         ("negative", "positive", "OCB\u2212 MS vs OCB+")]
scorers = [("panel", "Panel, refitted", PAL["violet"], "o"), ("authors_stellar", "Authors' Stellar model", PAL["sage"], "s"),
           ("igg_index_analogue", "IgG-index analog", PAL["peach"], "D"), ("clinical_reference", "Clinical markers with OCB", PAL["ink2"], "^")]
offs = np.linspace(-0.27, 0.27, len(scorers))
for k, (i, j, lab) in enumerate(pairs):
    if k % 2 == 1:
        ax.axhspan(k - 0.45, k + 0.45, color=PAL["faint"], zorder=0, lw=0)
    for (s, slab, col, mk), dy in zip(scorers, offs):
        row = get(s, i, j)
        ax.plot([row.lo, row.hi], [k + dy, k + dy], color=col, lw=0.8, zorder=2)
        ax.scatter([row.auc], [k + dy], s=11, color=col, marker=mk, lw=0, zorder=3, label=slab if k == 0 else None)
ax.axvline(0.5, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.set_yticks(range(len(pairs)))
ax.set_yticklabels([p[2] for p in pairs])
ax.set_ylim(len(pairs) - 0.5, -0.5)
ax.set_xlim(-0.02, 1.02)
ax.set_xlabel("AUC for MS against non-MS demyelination")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=6, handletextpad=0.2, borderaxespad=0.3,
          columnspacing=1.2)
panel_letter(fig, ax, "D", dx_mm=-33, dy_mm=7.5)

# ------------------------------------------------------------------ (E) discordant AUC across specifications
ax = mm_axes(fig, 141, 11, 27, 44)
style_axes(ax)
specs = [("panel", "all_records", "Panel, refitted"), ("panel_C1_unbalanced", "all_records", "Weaker penalty, unweighted"),
         ("panel_ms_vs_dm_training", "all_records", "Trained on MS vs demyel. only"),
         ("panel_minus_humoral", "all_records", "Without 5 humoral markers"),
         ("panel_minus_humoral_ctsw", "all_records", "Also without CTSW"),
         ("authors_stellar", "all_records", "Authors' Stellar model"), ("authors_astral", "all_records", "Authors' Astral model"),
         ("panel", "unlinked_only", "Panel, unlinked records"), ("authors_stellar", "unlinked_only", "Authors' Stellar, unlinked")]
for k, (s, sub, lab) in enumerate(specs):
    row = get(s, "negative", "positive", sub)
    col = PAL["sage"] if s.startswith("authors") else PAL["violet"]
    ax.plot([row.lo, row.hi], [k, k], color=col, lw=0.8)
    ax.scatter([row.auc], [k], s=10, color=col, lw=0, zorder=3, marker="s" if s.startswith("authors") else "o")
ax.axvline(0.5, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
ax.set_yticks(range(len(specs)))
ax.set_yticklabels([s[2] for s in specs])
ax.set_ylim(len(specs) - 0.5, -0.5)
ax.set_xlim(0, 0.6)
ax.set_xticks([0, 0.25, 0.5])
ax.set_xlabel("AUC, OCB\u2212 MS vs OCB+")
panel_letter(fig, ax, "E", dx_mm=-40)

audit_text(fig)
FIG = A / "figures"
save(fig, str(FIG / "fig1"))
site = REPO / "site" / "assets" / "figures" / "ms-panel-ocb"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", site / "fig1.png")
print("wrote", FIG / "fig1.png")
