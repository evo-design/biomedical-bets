"""Figure 1: human gut RNA essentially never joins the DMBT1 terminal exon to the membrane-tail exon; mouse gut does."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import A, FIG, RES, SITE  # noqa: E402

N = json.loads((A / "numbers.json").read_text())
C = N["census"]
HUM, MOU = PAL["magenta"], PAL["blue"]

fig = new_figure(height_mm=104)

# (A) schematic -------------------------------------------------------------------------------------------------
ax = mm_axes(fig, 6, 60, 74, 38)
ax.set_xlim(0, 100)
ax.set_ylim(0, 44)
ax.axis("off")


def gene_track(y, label, tail_used):
    ax.plot([2, 98], [y, y], color=PAL["ink2"], lw=0.6, zorder=1)
    ax.add_patch(Rectangle((6, y - 3), 10, 6, fc=PAL["mid2"], ec=PAL["ink"], lw=0.5, zorder=2))     # upstream exon
    ax.add_patch(Rectangle((30, y - 3), 22, 6, fc=PAL["mid2"], ec=PAL["ink"], lw=0.5, zorder=2))    # terminal exon
    ax.add_patch(Rectangle((74, y - 3), 12, 6, fc=MOU if tail_used else "white", ec=PAL["ink"], lw=0.5,
                           ls="-" if tail_used else (0, (2, 1.5)), zorder=2))
    ax.text(2, y + 8.0, label, ha="left", va="bottom", fontsize=7)
    ax.add_patch(FancyArrowPatch((16, y + 3), (30, y + 3), connectionstyle="arc3,rad=-0.5", arrowstyle="-",
                                 lw=0.6, color=PAL["ink"]))
    if tail_used:
        ax.add_patch(FancyArrowPatch((52, y + 3), (74, y + 3), connectionstyle="arc3,rad=-0.45", arrowstyle="-",
                                     lw=1.2, color=MOU))
    else:
        ax.add_patch(FancyArrowPatch((52, y + 3), (74, y + 3), connectionstyle="arc3,rad=-0.45", arrowstyle="-",
                                     lw=0.6, color=HUM, ls=(0, (1.5, 1.5))))
        ax.plot([53.5, 56.5], [y - 1.5, y + 1.5], color=PAL["ink"], lw=0.6)   # stop codon at the exon end
        ax.plot([53.5, 56.5], [y + 1.5, y - 1.5], color=PAL["ink"], lw=0.6)


gene_track(31, "Mouse " + gene("Dmbt1"), True)
gene_track(10, "Human " + gene("DMBT1"), False)
ax.text(41, 26.3, "last coding exon", ha="center", va="top", fontsize=6)
ax.text(80, 26.3, "membrane-tail exon", ha="center", va="top", fontsize=6)
ax.text(63, 38.8, "tail join", ha="center", va="bottom", fontsize=6)
ax.text(63, 19.4, f"{C['srav3h']['intestinal_tail']} read per {N['sra_intestinal_incoming_per_tail_million']:.1f} million",
        ha="center", va="bottom", fontsize=6)
ax.text(55, 2.0, "stop", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=-2)

# (B) pooled tail reads per incoming read by compilation --------------------------------------------------------
ax = mm_axes(fig, 113, 60, 52, 37)
style_axes(ax)
order = ["srav3h", "gtexv2", "tcgav2", "srav2", "gtex", "tcga", "srav1m"]
labels = ["SRA, recount3", "GTEx v8, recount3", "TCGA, recount3", "SRA, Rail-RNA", "GTEx v6, Rail-RNA",
          "TCGA, Rail-RNA", "Mouse SRA, recount3"]
floor = 1e-7
for i, k in enumerate(order):
    y = len(order) - 1 - i
    c = C[k]
    col = MOU if k == "srav1m" else HUM
    f, up = c["intestinal_pooled_f"], c["intestinal_upper95"]
    if c["intestinal_tail"] > 0:
        ax.plot([f], [y], "o", ms=3.2, color=col, zorder=3)
        if k != "srav1m":
            ax.plot([f, up], [y, y], color=col, lw=0.8)
    else:
        ax.annotate("", xy=(floor * 1.6, y), xytext=(up, y),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=0.8, mutation_scale=5))
        ax.plot([up], [y], "|", ms=4, color=col, mew=0.8)
ax.set_xscale("log")
ax.set_xlim(floor, 3)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(labels[::-1])
ax.set_ylim(-0.6, len(order) - 0.4)
ax.set_xlabel("Tail reads per incoming read")
ax.set_xticks([1e-7, 1e-5, 1e-3, 1e-1])
panel_letter(fig, ax, "B", dx_mm=-33)

# (C) per-run tail fraction -------------------------------------------------------------------------------------
ax = mm_axes(fig, 14, 11, 66, 34)
style_axes(ax)
rng = np.random.default_rng(7)
h = pd.read_csv(RES / "runs_srav3h.tsv.gz", sep="\t")
h = h[h.intestinal & (h.incoming >= 100)]
m = pd.read_csv(RES / "runs_srav1m.tsv.gz", sep="\t")
m = m[m.intestinal & (m.incoming >= 100)]
zero_x = 2e-4
for yv, d, col in ((1, h, HUM), (0, m, MOU)):
    x = np.where(d["tail"] > 0, d.f, zero_x)
    ax.scatter(x * np.exp(rng.normal(0, 0.06, len(x))) * np.where(x == zero_x, np.exp(rng.uniform(-0.25, 0.25, len(x))), 1),
               yv + rng.uniform(-0.3, 0.3, len(x)), s=1.2, color=col, alpha=0.5, lw=0, rasterized=True)
ax.set_xscale("log")
ax.set_xlim(1e-4, 20)
ax.axvline(0.1, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_xticks([zero_x, 1e-3, 1e-2, 1e-1, 1, 10])
ax.set_xticklabels(["0", "0.001", "0.01", "0.1", "1", "10"])
ax.set_yticks([0, 1])
ax.set_yticklabels([f"Mouse\n({C['srav1m']['intestinal_runs']:,} runs)", f"Human\n({C['srav3h']['intestinal_runs']:,} runs)"])
ax.set_ylim(-0.55, 1.55)
ax.set_xlabel("Tail reads per incoming read, per run")
panel_letter(fig, ax, "C", dx_mm=-12)

# (D) long reads ------------------------------------------------------------------------------------------------
ax = mm_axes(fig, 110, 11, 31, 34)
style_axes(ax)
lr = pd.read_csv(RES / "long_reads.tsv", sep="\t")
groups = ["adult colon", "fetal large intestine", "fetal small intestine", "mouse cecum"]
glab = ["Adult colon", "Fetal large\nintestine", "Fetal small\nintestine", "Mouse\ncecum"]
cats = [("read_through", "Unspliced", PAL["mid2"]), ("ends_near_donor", "Ends at exon", PAL["light"]),
        ("other_donor_splice", "Other splice", PAL["wheat"]), ("alt_exon_join", "Alternative exon", PAL["lavender"]),
        ("tail_join", "Tail join", MOU)]
g = lr.groupby("group")[[c for c, _, _ in cats]].sum().reindex(groups)
tot = g.sum(axis=1)
for i, grp in enumerate(groups):
    left = 0
    for c, lab, col in cats:
        v = g.loc[grp, c] / tot[grp]
        ax.barh(len(groups) - 1 - i, v, left=left, color=col, height=0.62, lw=0, label=lab if i == 0 else None)
        left += v
ax.set_yticks(range(len(groups)))
ax.set_yticklabels(glab[::-1])
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50", "100"])
ax.set_xlabel("Long reads on the last coding exon (%)")
ax.legend(loc="center left", bbox_to_anchor=(1.03, 0.5), ncol=1, fontsize=6, handlelength=0.8)
panel_letter(fig, ax, "D", dx_mm=-18)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
