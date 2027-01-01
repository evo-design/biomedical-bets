"""Figure 2: the TGFA locus in FinnGen hip arthrosis, in brain TGFA eQTL data (ROSMAP), and in testis (a distinct eQTL),
and the effect of the rs3771501 risk allele on TGFA expression across datasets. Reads only results/ (the locus
tracks and gene span are written by 02_coloc.py)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import AN, LEADS, REPO, RES, SLUG  # noqa: E402

POS = int(LEADS["rs3771501"].split(":")[1])
g = json.loads((RES / "tgfa_gene.json").read_text())
G0, G1 = g["start"] / 1e6, g["end"] / 1e6
X0, X1 = 70.24, 70.74

fig = new_figure(height_mm=72)

# locus tracks
loc = pd.read_csv(RES / "fig2_locus.tsv", sep="\t")  # written by 02_coloc.py
fg, ros, tes = (loc[loc.track == k] for k in ["finngen_hip", "rosmap_brain", "gtex_testis"])
tracks = [("Hip arthrosis\n(FinnGen)", fg.position, fg.pvalue, PAL["ink2"]),
          (gene("TGFA") + " eQTL,\nbrain (ROSMAP)", ros.position, ros.pvalue, PAL["blue"]),
          (gene("TGFA") + " eQTL,\ntestis (GTEx)", tes.position, tes.pvalue, PAL["peach"])]
H, Y0, GAP = 15.5, 14, 3.0
axes = []
for i, (lab, x, p, c) in enumerate(tracks):
    y = Y0 + (len(tracks) - 1 - i) * (H + GAP)
    ax = mm_axes(fig, 15, y, 62, H)
    style_axes(ax)
    lp = -np.log10(p.astype(float))
    ax.scatter(x / 1e6, lp, s=1.5, color=c, lw=0, rasterized=False)
    ax.axvline(POS / 1e6, color=PAL["ink"], lw=0.5, ls=(0, (2, 1.5)), zorder=0)
    ax.set_xlim(X0, X1)
    ax.set_ylim(0, lp.max() * 1.12)
    ax.text(X1, lp.max() * 1.12, lab, fontsize=5.5, ha="right", va="top")
    ax.set_ylabel("−log10 P", labelpad=1)
    if i < len(tracks) - 1:
        ax.set_xticklabels([])
    axes.append(ax)
panel_letter(fig, axes[0], "A", dx_mm=-13)
axes[0].text(POS / 1e6, axes[0].get_ylim()[1], "rs3771501", fontsize=5.5, ha="center", va="bottom")
ax = axes[-1]
ax.set_xlabel("Chromosome 2 position (Mb, GRCh38)", labelpad=15)
# gene body under the bottom track
gax = mm_axes(fig, 15, Y0 - 8.0, 62, 2.4)
gax.set_xlim(X0, X1)
gax.set_ylim(0, 1)
gax.axis("off")
gax.plot([G0, G1], [0.5, 0.5], color=PAL["ink"], lw=1.8, solid_capstyle="butt")
gax.text(G1 + 0.006, 0.5, gene("TGFA"), fontsize=5.5, va="center", ha="left")

# (B) forest: risk-allele effect on TGFA at rs3771501
L = pd.read_csv(RES / "leads.tsv", sep="\t")
L = L[L.rsid == "rs3771501"]
pick = [("ROSMAP", "brain_naive", "Brain, ROSMAP", PAL["blue"]),
        ("CommonMind", "DLPFC_naive", "Brain, CommonMind", PAL["blue"]),
        ("GTEx_v10", "brain_amygdala", "Brain, GTEx amygdala", PAL["blue"]),
        ("GTEx_v10", "brain_anterior_cingulate_cortex", "Brain, GTEx cingulate", PAL["blue"]),
        ("Gilchrist_2021", "NK-cell_naive", "NK cells", PAL["magenta"]),
        ("Steinberg_2020", "low_grade_cartilage_naive", "Cartilage, low grade", PAL["sage"]),
        ("Steinberg_2020", "high_grade_cartilage_naive", "Cartilage, high grade", PAL["sage"]),
        ("Steinberg_2020", "synovium_naive", "Synovium", PAL["sage"]),
        ("GTEx_v10", "testis", "Testis, GTEx", PAL["peach"]),
        ("HipSci", "iPSC", "iPSCs, HipSci", PAL["peach"]),
        ("iPSCORE", "iPSC", "iPSCs, iPSCORE", PAL["peach"])]
ax = mm_axes(fig, 120, 14, 47, 52)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-33)
labs = []
for i, (st, gr, lab, c) in enumerate(pick):
    r = L[(L.study == st) & (L.group == gr)].sort_values("p").iloc[0]
    y = len(pick) - 1 - i
    b, se = r.beta_risk, r.se
    ax.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=c, lw=0.8)
    ax.scatter([b], [y], s=10, color=c, lw=0, zorder=3)
    labs.append((y, f"{lab} (n {int(r.n)})"))
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_yticks([y for y, _ in labs])
ax.set_yticklabels([t for _, t in labs], fontsize=5.5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.7, len(pick) - 0.3)
ax.set_xlabel("Risk-allele effect on " + gene("TGFA") + "\nat rs3771501 (± 95% CI)")

audit_text(fig)
out = AN / "figures"
save(fig, str(out / "fig2"))
site = REPO / "site" / "assets" / "figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy2(out / "fig2.png", site / "fig2.png")
print("fig2 done")
