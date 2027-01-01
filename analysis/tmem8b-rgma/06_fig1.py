"""Figure 1: at 9p13, the alleles that lower TMEM8B RNA lower plasma RGMA, and no other UK Biobank Olink protein has a
fine-mapped signal at these variants. Reads results/ only; writes figures/fig1.{pdf,png} and the site copy."""
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site/assets/figures/tmem8b-rgma"
LEAD_POS = [35_833_451, 35_838_033]
LO, HI = 35_588_033, 36_088_033


def swarm_x(vals, center, width=0.36, bin_w=0.04, step=0.06):
    vals = np.asarray(vals, float)
    order = np.argsort(vals, kind="stable")
    xs = np.zeros(len(vals))
    bins = {}
    for i in order:
        b = int(np.floor(vals[i] / bin_w))
        k = bins.get(b, 0)
        bins[b] = k + 1
        off = ((k + 1) // 2) * (1 if k % 2 else -1) * step
        xs[i] = center + max(-width, min(width, off))
    return xs


fig = new_figure(height_mm=64)

# ---- A: schematic ---------------------------------------------------------------------------------------------------
ax = mm_axes(fig, 2, 4, 50, 54)
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")
ax.add_patch(Rectangle((2, 30), 96, 9, fc=PAL["light"], ec="none"))
ax.text(97, 27, "Cell membrane", ha="right", va="top", fontsize=6)
ax.add_patch(FancyBboxPatch((12, 22), 16, 26, boxstyle="round,pad=0,rounding_size=4", fc=PAL["blue_light"],
                            ec="none", zorder=3))
ax.text(20, 18, "TMEM8B", ha="center", va="top")  # the protein, so roman
# GPI-anchored RGMA on the membrane
ax.plot([52, 52], [39, 50], color=INK, lw=0.7, zorder=3)
for y in (42, 45.5, 49):
    ax.add_patch(Ellipse((52, y), 2.6, 2.6, fc=PAL["wheat"], ec="none", zorder=4))
ax.add_patch(Ellipse((52, 60), 15, 11, fc=PAL["magenta_light"], ec="none", zorder=3))
ax.text(52, 60, "RGMA", ha="center", va="center", fontsize=6, zorder=5)
ax.text(52, 36.5, "GPI", ha="center", va="top", fontsize=6)
ax.add_patch(FancyArrowPatch((29, 44), (49, 44), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=INK,
                             linestyle=(0, (2, 1.5)), zorder=4))
ax.text(38, 47, "Cleaves?", ha="center", va="bottom", fontsize=6)
# released RGMA
ax.add_patch(FancyArrowPatch((60, 66), (73, 79), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=INK))
ax.add_patch(Ellipse((84, 84), 15, 11, fc=PAL["magenta"], ec="none", alpha=0.55))
ax.text(84, 84, "RGMA", ha="center", va="center", fontsize=6)
ax.text(84, 94, "Soluble, in plasma", ha="center", va="bottom", fontsize=6)
ax.text(50, 6, f"rs1885372-G: less {gene('TMEM8B')} RNA, less plasma RGMA", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=1.5)

# ---- B: UKB-PPP pQTL credible sets led in the window ------------------------------------------------------------------
loc = pd.read_csv(RES / "locus_pqtl.tsv", sep="\t")
genes = pd.read_csv(RES / "ot_genes.tsv", sep="\t")
ax = mm_axes(fig, 66, 22, 52, 36)
style_axes(ax)
for p in LEAD_POS:
    ax.axvline(p / 1e6, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)), zorder=1)
oth = loc[loc.gene != "RGMA"]
ax.scatter(oth.lead_pos / 1e6, oth.top_log10p, s=10, color=PAL["mid"], lw=0, zorder=3)
rg = loc[loc.gene == "RGMA"]
ax.scatter(rg.lead_pos / 1e6, rg.top_log10p, s=14, color=PAL["magenta"], lw=0, zorder=4)
ax.set_yscale("log")
ax.set_ylim(5, 600)
ax.set_yticks([10, 100])
ax.set_yticklabels(["10", "100"])
ax.set_xlim(LO / 1e6, HI / 1e6)
ax.set_xticklabels([])
ax.set_ylabel("Top $-$log$_{10}$ P of credible set")
top = rg.sort_values("top_log10p").iloc[-1]
ax.text(top.lead_pos / 1e6 + 0.012, top.top_log10p, "RGMA", ha="left", va="center", fontsize=6)
lab = oth.sort_values("top_log10p", ascending=False).groupby("gene").head(1)
for _, r in lab.iterrows():
    ax.text(r.lead_pos / 1e6, r.top_log10p * 1.25, r.gene, ha="center", va="bottom", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-9)
# gene track
gx = mm_axes(fig, 66, 8, 52, 12)
gx.set_xlim(LO / 1e6, HI / 1e6)
gx.set_ylim(0, 3)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
gx.set_xlabel("Chromosome 9 position (Mb, GRCh38)")
show = {"TMEM8B", "NPR2", "CD72", "RECK"}
for i, g in genes.reset_index(drop=True).iterrows():
    y = 2.2 if g.approvedSymbol == "TMEM8B" else (1.6 if i % 2 else 1.0)
    c = PAL["blue"] if g.approvedSymbol == "TMEM8B" else PAL["mid2"]
    gx.add_patch(Rectangle((g.start / 1e6, y - 0.18), (g.end - g.start) / 1e6, 0.36, fc=c, ec="none"))
    if g.approvedSymbol in show:
        ty = y + 0.3 if g.approvedSymbol in ("TMEM8B",) else (y - 0.3)
        gx.text((g.start + g.end) / 2e6, ty, gene(g.approvedSymbol), ha="center",
                va="bottom" if ty > y else "top", fontsize=5.5)
for p in LEAD_POS:
    gx.axvline(p / 1e6, color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)), zorder=0)

# ---- C: TMEM8B eQTL credible sets ---------------------------------------------------------------------------------
q = pd.read_csv(RES / "qtl_direction.tsv", sep="\t")
t = q[(q.gene == "TMEM8B") & (q.studyType == "eqtl")]
groups = [("Gene", t[t.gene_level].beta_lead, PAL["blue"]), ("Exon", t[t.level == "exon"].beta_lead, PAL["mid"]),
          ("Transcript", t[t.level == "tx"].beta_lead, PAL["mid"])]
ax = mm_axes(fig, 134, 14, 36, 44)
style_axes(ax)
ax.axhline(0, color=INK, lw=0.5)
for i, (name, vals, c) in enumerate(groups):
    ax.scatter(swarm_x(vals, i), vals, s=6, color=c, lw=0, zorder=3)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([f"{n}\n({len(v)})" for n, v, _ in groups])
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylabel(f"{gene('TMEM8B')} eQTL beta")
panel_letter(fig, ax, "C", dx_mm=-10)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
