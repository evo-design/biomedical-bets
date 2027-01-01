"""Figure 1: VWA1's strongest cis-pQTLs miss the IBD effects that its colocalising signal predicts.
(A) the 1p36.33 locus: FinnGen IBD association, VWA1 and MXRA8 credible sets, genes; (B) fine-mapped effect on plasma
VWA1 against IBD effect for each VWA1 cis credible-set lead in four IBD datasets; (C) ratio-difference z of each
other lead against the colocalising signal; (D) the leads' effects on plasma VWA1 on two assays.
Reads only results/ and numbers.json; writes figures/fig1.{pdf,png} and copies fig1.png to the site folder."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, save, audit_text, style_axes, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "vwa1-ibd"
N = json.loads((HERE / "numbers.json").read_text())
T = pd.read_csv(R / "instruments.tsv", sep="\t")
T = T[T.gene == "VWA1"].set_index("rsid")
Z = pd.read_csv(R / "zdiff.tsv", sep="\t")
Z = Z[(Z.gene == "VWA1") & (Z.frame == "fine-mapped")]
fgw = pd.read_csv(R / "finngen_window.tsv", sep="\t")
cv = pd.read_csv(R / "credible_set_variants.tsv", sep="\t")
genes = pd.read_csv(R / "locus_genes.tsv", sep="\t")

COLOC, STRONG = "rs112301494", ["rs115503338", "rs35564873"]
WEAK = "rs3843248"
ICOL = {COLOC: PAL["magenta"], "rs115503338": PAL["blue"], "rs35564873": PAL["blue"], WEAK: PAL["violet_mid"]}
DS = ["FinnGen", "Pan-UKBB", "Shigesi 2025", "Liu 2023"]
DMARK = {"FinnGen": "o", "Pan-UKBB": "s", "Shigesi 2025": "^", "Liu 2023": "D"}
DFILL = {"FinnGen": True, "Pan-UKBB": False, "Shigesi 2025": False, "Liu 2023": True}
DLAB = {"FinnGen": "FinnGen R12", "Pan-UKBB": "Pan-UKBB", "Shigesi 2025": "UKB meta-analysis", "Liu 2023": "Multi-ancestry"}
FS = 6
fig = new_figure(60)
H = 44   # panel height (mm)
Y0 = 11

# ---------------------------------------------------------------- A: locus
X0, X1 = 1.20, 1.46
axA = mm_axes(fig, 10, Y0 + 13, 40, H - 13)
axG = mm_axes(fig, 10, Y0 - 0.5, 40, 12)
style_axes(axA)
v = fgw[(fgw.pos >= X0 * 1e6) & (fgw.pos <= X1 * 1e6)]   # every FinnGen variant in the plotted range
lp = -np.log10(v.pval.astype(float))
axA.scatter(v.pos / 1e6, lp, s=1.2, color=PAL["mid2"], lw=0, zorder=1, rasterized=False)
mx = cv[(cv.gene == "MXRA8") & (cv.studyLocusId == N["coloc_mxra8"]["studyLocusId"])] if "studyLocusId" in N[
    "coloc_mxra8"] else cv[(cv.gene == "MXRA8") & (cv.lead == N["coloc_mxra8"]["lead"])]
vw = cv[(cv.gene == "VWA1") & (cv.lead == N["coloc_vwa1"]["lead"])]
for sub, col in [(mx, PAL["sage"]), (vw, PAL["magenta"])]:
    m = v[v.pos.isin(sub.pos)]
    axA.scatter(m.pos / 1e6, -np.log10(m.pval.astype(float)), s=5, color=col, lw=0, zorder=3)
for rs in STRONG + [WEAK]:
    p = int(T.loc[rs, "lead"].split("_")[1])
    m = v[v.pos == p]
    axA.scatter(m.pos / 1e6, -np.log10(m.pval.astype(float)), s=12, marker="D", color=ICOL[rs], lw=0, zorder=4)
lead = N["finngen_lead"]
axA.annotate("IBD lead", (lead["pos"] / 1e6, -np.log10(lead["p"])), xytext=(1.225, 10.3), fontsize=FS,
             arrowprops=dict(arrowstyle="-", lw=0.4, color=INK), va="center")
axA.axhline(-np.log10(5e-8), color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axA.set_xlim(X0, X1)
axA.set_ylim(0, 11)
axA.set_xticks([])
axA.spines["bottom"].set_visible(False)
axA.set_ylabel("IBD association (−log$_{10}$ P)")
axA.legend(handles=[Line2D([], [], marker="o", ls="", ms=2.5, color=PAL["magenta"], label="VWA1 colocalizing set"),
                    Line2D([], [], marker="o", ls="", ms=2.5, color=PAL["sage"], label="MXRA8 colocalizing set"),
                    Line2D([], [], marker="D", ls="", ms=2.5, color=PAL["blue"], label="Strong VWA1 pQTLs")],
           loc="upper right", fontsize=5.5, bbox_to_anchor=(1.03, 1.08))
# genes
axG.set_xlim(X0, X1)
axG.set_ylim(-1.6, 1.0)
for s in ("left", "right", "top"):
    axG.spines[s].set_visible(False)
axG.set_yticks([])
axG.set_xticks([1.2, 1.3, 1.4])
axG.set_xticklabels(["1.2", "1.3", "1.4"])
axG.set_xlabel("Chromosome 1 position (Mb, GRCh38)", labelpad=1)
row = {}
for i, g in enumerate(genes.itertuples()):
    s_, e_ = max(g.start / 1e6, X0), min(g.end / 1e6, X1)
    if e_ <= s_:
        continue
    y = 0.35 if (i % 2 == 0) else -0.25
    hi = g.gene in ("VWA1", "MXRA8")
    col = PAL["magenta"] if g.gene == "VWA1" else (PAL["sage"] if g.gene == "MXRA8" else PAL["mid2"])
    axG.add_patch(Rectangle((s_, y - 0.17), e_ - s_, 0.34, color=col, lw=0, zorder=2 if hi else 1))
    if hi:
        axG.text((s_ + e_) / 2, -0.75, gene(g.gene), ha="center", va="top", fontsize=FS)
panel_letter(fig, axA, "A", dx_mm=-9)

# ---------------------------------------------------------------- B: fine-mapped VWA1 effect vs IBD effect
axB = mm_axes(fig, 61, Y0, 32, H)
style_axes(axB)
off = {"FinnGen": -0.024, "Pan-UKBB": -0.008, "Shigesi 2025": 0.008, "Liu 2023": 0.024}
xs = np.array([-1.05, 0.75])
axB.plot(xs, N["coloc_vwa1"]["wald"] * xs, color=PAL["magenta"], lw=0.6, ls=(0, (3, 2)), zorder=1)
axB.axhline(0, color=PAL["mid"], lw=0.4, zorder=0)
axB.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
for rs in [COLOC] + STRONG + [WEAK]:
    x0 = T.loc[rs, "b_post"]
    for d in DS:
        b, se = T.loc[rs, f"{d}|b"], T.loc[rs, f"{d}|se"]
        if np.isnan(b):
            continue
        x = x0 + off[d]
        axB.plot([x, x], [b - 1.96 * se, b + 1.96 * se], color=ICOL[rs], lw=0.5, zorder=2)
        axB.scatter([x], [b], s=9, marker=DMARK[d], facecolor=ICOL[rs] if DFILL[d] else "white",
                    edgecolor=ICOL[rs], lw=0.6, zorder=3)
lab = {COLOC: (0.14, 0.36, "center"), "rs115503338": (-0.68, 0.36, "center"), "rs35564873": (0.52, -0.26, "center"),
       WEAK: (0.24, -0.1, "center")}
for rs, (x, y, ha) in lab.items():
    axB.text(x, y, rs, fontsize=5.5, ha=ha, va="center")
axB.set_xlim(-1.05, 0.75)
axB.set_ylim(-0.95, 0.65)
axB.set_xticks([-0.8, -0.4, 0, 0.4])
axB.set_yticks([-0.8, -0.4, 0, 0.4])
axB.set_xlabel("Fine-mapped effect on plasma\nVWA1 per allele")
axB.set_ylabel("IBD log odds ratio")
axB.legend(handles=[Line2D([], [], marker=DMARK[d], ls="", ms=2.8, markerfacecolor=INK if DFILL[d] else "white",
                           markeredgecolor=INK, markeredgewidth=0.6, label=DLAB[d]) for d in DS],
           loc="lower right", fontsize=5.5, bbox_to_anchor=(1.03, -0.02))
panel_letter(fig, axB, "B", dx_mm=-9)

# ---------------------------------------------------------------- C: ratio-difference z
axC = mm_axes(fig, 114, Y0, 23, H)
style_axes(axC)
order = ["rs115503338", "rs35564873", WEAK, COLOC]
yoff = {"FinnGen": 0.24, "Pan-UKBB": 0.08, "Shigesi 2025": -0.08, "Liu 2023": -0.24}
axC.axvline(-3, color=INK, lw=0.5, ls=(0, (2, 2)), zorder=0)
for i, rs in enumerate(order):
    for d in DS:
        r = Z[(Z.instrument == rs) & (Z.dataset == d)]
        if not len(r):
            continue
        axC.scatter(r.z_diff, [len(order) - 1 - i + yoff[d]], s=9, marker=DMARK[d],
                    facecolor=ICOL[rs] if DFILL[d] else "white", edgecolor=ICOL[rs], lw=0.6, zorder=3)
axC.text(-0.25, 0, "reference", fontsize=5.5, ha="right", va="center")
axC.set_yticks(range(len(order)))
axC.set_yticklabels(order[::-1], fontsize=5.5)
axC.set_ylim(-0.6, len(order) - 0.4)
axC.set_xlim(-6.6, 0)
axC.set_xticks([-6, -4, -2, 0])
axC.set_xlabel("Departure from the\ncolocalizing ratio (z)")
panel_letter(fig, axC, "C", dx_mm=-17)

# ---------------------------------------------------------------- D: effects on plasma VWA1 by assay
axD = mm_axes(fig, 143, Y0, 26, H)
style_axes(axD)
order = ["rs115503338", "rs35564873", WEAK, COLOC]
assays = [("UKB-PPP VWA1", "Olink, UKB-PPP", "o", True, 0.25), ("Fenland VWA1", "SomaScan, Fenland", "s", False, 0.0),
          ("AGES VWA1", "SomaScan, AGES", "^", False, -0.25)]
axD.axvline(0, color=PAL["mid"], lw=0.4, zorder=0)
for i, rs in enumerate(order):
    for col, lab_, mk, fill, dy in assays:
        b, se = T.loc[rs, f"{col}|b"], T.loc[rs, f"{col}|se"]
        if np.isnan(b):
            continue
        z = b / se
        axD.scatter([z], [len(order) - 1 - i + dy], s=9, marker=mk, facecolor=ICOL[rs] if fill else "white",
                    edgecolor=ICOL[rs], lw=0.6, zorder=3)
axD.set_xscale("symlog", linthresh=3, linscale=0.6)
axD.set_xlim(-80, 80)
axD.set_xticks([-50, -10, 0, 10, 50])
axD.set_xticklabels(["−50", "−10", "0", "10", "50"], fontsize=5.5)
axD.set_xticks([-30, -20, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 20, 30], minor=True)
axD.tick_params(axis="x", which="minor", length=1.2, width=0.4)
axD.set_yticks(range(len(order)))
axD.set_yticklabels([])
axD.set_ylim(-0.6, len(order) - 0.4)
axD.set_xlabel("Marginal effect on\nplasma VWA1 (z)")
# direct labels on the top row instead of a legend
for col, lab_, mk, fill, dy in assays:
    b, se = T.loc["rs115503338", f"{col}|b"], T.loc["rs115503338", f"{col}|se"]
    axD.text(b / se * 0.55, len(order) - 1 + dy, lab_, fontsize=5.5, ha="left", va="center")
panel_letter(fig, axD, "D", dx_mm=-4)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
