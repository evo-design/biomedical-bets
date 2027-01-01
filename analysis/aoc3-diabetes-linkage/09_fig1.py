"""Figure 1: the AOC3 (VAP-1) pQTL signal that Open Targets pairs with type 2 diabetes sits in MLX, 282 kb from AOC3, and
its diabetes association disappears once the neighbouring MLX-region lead is accounted for, while AOC3's own pQTL
signals show no matching diabetes effect. Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and the
site copy."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, LEAD, RES, SITE, TOP  # noqa: E402
from figstyle import PAL, gene, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory as blend  # noqa: E402

num = json.load(open(HERE / "numbers.json"))
reg = pd.read_csv(RES / "region_t2d.tsv", sep="\t")
pq = pd.read_csv(RES / "region_pqtl.tsv", sep="\t")
loc = pd.read_csv(RES / "locus.tsv", sep="\t").set_index("feature")
oc = pd.read_csv(RES / "ot_coloc_t2d.tsv", sep="\t")
cz = pd.read_csv(RES / "conditional.tsv", sep="\t")
C_LEAD, C_AOC3, C_TOP = PAL["magenta"], PAL["blue"], PAL["ink"]
X0, X1 = 42.40, 42.90
fig = new_figure(height_mm=100)


def ylab(ax, y, s):
    ax.text(-0.04, y, s, ha="right", va="center", fontsize=6, transform=blend(ax.transAxes, ax.transData))


# ------------------------------------------------------------------ A: locus
axP = mm_axes(fig, 16, 77, 150, 16)
axT = mm_axes(fig, 16, 58, 150, 16)
axG = mm_axes(fig, 16, 50, 150, 5)
for ax in (axP, axT):
    style_axes(ax)
    ax.set_xlim(X0, X1)
    ax.set_xticklabels([])
# pQTL credible-set leads (UKB-PPP), stems on a log scale of -log10 P
p = pq[(pq["pos"] / 1e6 >= X0) & (pq["pos"] / 1e6 <= X1)].copy()
p["m"] = -p["pq_log10p"]
for _, x in p.iterrows():
    col = C_LEAD if x["variantId"] == LEAD["vid"] else (C_AOC3 if x["in_AOC3"] else PAL["mid"])
    axP.plot([x["pos"] / 1e6] * 2, [5, x["m"]], color=col, lw=0.8)
    axP.scatter([x["pos"] / 1e6], [x["m"]], s=9, color=col, lw=0, zorder=3)
axP.set_yscale("log")
axP.set_ylim(5, 2500)
axP.set_yticks([10, 100, 1000])
axP.set_yticklabels(["10", "100", "1000"])
axP.minorticks_off()
axP.set_ylabel("−log10 P", labelpad=2)
axP.text(0.005, 1.0, "VAP-1 (Olink, UK Biobank): lead variant of each credible set", transform=axP.transAxes,
         ha="left", va="top", fontsize=6)
lead_m = -p.loc[p["variantId"] == LEAD["vid"], "pq_log10p"].iloc[0]
axP.text(LEAD["pos"] / 1e6 + 0.004, lead_m, "rs650558", ha="left", va="center", fontsize=6)
r = p.loc[p["rsid"] == "rs33986943"].iloc[0]
axP.text(r["pos"] / 1e6 - 0.004, -r["pq_log10p"], "rs33986943\n(" + gene("AOC3") + " Arg426His)", ha="right", va="center", fontsize=6)
r = p.loc[p["rsid"] == "rs2229595"].iloc[0]
axP.text(r["pos"] / 1e6 - 0.004, -r["pq_log10p"], "rs2229595", ha="right", va="center", fontsize=6)

# T2D, FinnGen, coloured by LD with rs665268 (SISu)
bins = [(-1, 0.2, PAL["mid2"]), (0.2, 0.5, PAL["violet_light"]), (0.5, 0.8, PAL["violet_mid"]),
        (0.8, 1.01, PAL["violet"])]
reg["r2"] = reg["sisu_r2_with_rs665268"].fillna(-0.5)
for lo, hi, col in bins:
    d = reg[(reg["r2"] > lo) & (reg["r2"] <= hi)]
    axT.scatter(d["pos"] / 1e6, d["mlogp"], s=2.2, color=col, lw=0, zorder=2 if lo < 0.2 else 3)
for v, col, mk in ((LEAD, C_LEAD, "o"), (TOP, C_TOP, "D")):
    d = reg[(reg["pos"] == v["pos"]) & (reg["alt"] == v["alt"])].iloc[0]
    axT.scatter([v["pos"] / 1e6], [d["mlogp"]], s=14, color=col, marker=mk, lw=0, zorder=5)
dT = reg[(reg["pos"] == TOP["pos"])].iloc[0]
axT.annotate("rs665268 (" + gene("MLX") + " missense)", (TOP["pos"] / 1e6, dT["mlogp"]), xytext=(TOP["pos"] / 1e6 + 0.03, 12.4),
             ha="left", va="center", fontsize=6, arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.5))
dL = reg[(reg["pos"] == LEAD["pos"])].iloc[0]
axT.annotate("rs650558", (LEAD["pos"] / 1e6, dL["mlogp"]), xytext=(LEAD["pos"] / 1e6 - 0.03, 8.3),
             ha="right", va="center", fontsize=6, arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.5))
axT.set_ylim(0, 13.5)
axT.set_yticks([0, 5, 10])
axT.set_ylabel("−log10 P", labelpad=2)
axT.text(0.005, 1.0, "Type 2 diabetes (FinnGen)", transform=axT.transAxes, ha="left", va="top", fontsize=6)
hs = [Line2D([], [], marker="o", ls="", ms=3, color=c, mec="none") for _, _, c in bins]
axT.legend(hs, ["<0.2", "0.2–0.5", "0.5–0.8", "≥0.8"], title="r² with rs665268", fontsize=5.5, title_fontsize=5.5,
           loc="upper right", frameon=False, ncol=4, handletextpad=0.1, columnspacing=0.8)
# genes
axG.set_xlim(X0, X1)
axG.set_ylim(0, 1)
for g in ("MLX", "AOC3"):
    s, e = loc.loc[g, "start"] / 1e6, loc.loc[g, "end"] / 1e6
    axG.add_patch(Rectangle((s, 0.25), e - s, 0.5, color=PAL["ink2"], lw=0))
    axG.text(e + 0.003, 0.5, gene(g), ha="left", va="center", fontsize=6)
for s in ("top", "right", "left"):
    axG.spines[s].set_visible(False)
axG.set_yticks([])
axG.set_xlabel("Chromosome 17 position (Mb, GRCh38)")
panel_letter(fig, axP, "A", dx_mm=-14, dy_mm=1.5)

# ------------------------------------------------------------------ B: Open Targets colocalisation, glycaemic GWAS
axB = mm_axes(fig, 26, 10, 26, 26)
style_axes(axB)
classes = ["Diabetes", "HbA1c", "Glucose", "Diabetes medication"]
for i, c in enumerate(classes):
    d = oc[oc["trait_class"] == c]
    yy = len(classes) - i
    jit = np.linspace(-0.18, 0.18, len(d)) if len(d) > 1 else np.zeros(1)
    fg = d["otherStudyId"] == "FINNGEN_R12_T2D"
    axB.scatter(d["h4"][~fg], yy + jit[~fg.values], s=7, color=PAL["ink2"], lw=0)
    if fg.any():
        axB.scatter(d["h4"][fg], yy + jit[fg.values], s=12, color=C_TOP, marker="D", lw=0)
    ylab(axB, yy, {"Diabetes medication": "Medication"}.get(c, c))
axB.set_xlim(0.85, 1.0)
axB.set_xticks([0.85, 0.9, 0.95, 1.0])
axB.set_xticklabels(["0.85", "0.90", "0.95", "1"])
axB.set_ylim(0.4, len(classes) + 0.6)
axB.set_yticks([])
axB.spines["left"].set_visible(False)
axB.set_xlabel("Open Targets h4 with VAP-1")
axB.text(num["ot_coloc"]["finngen_h4"], len(classes) + 0.45, "FinnGen", ha="center", va="bottom", fontsize=6)
panel_letter(fig, axB, "B", dx_mm=-22, dy_mm=2.5)

# ------------------------------------------------------------------ C: conditional z
axC = mm_axes(fig, 72, 10, 41, 26)
style_axes(axC)
use = {"FinnGen R12": "1000 Genomes FIN (Ensembl pairwise)",
       "Pan-UKBB EUR phecode 250.2": "1000 Genomes GBR (Ensembl pairwise)"}
w = 0.18
for j, (coh, pnl) in enumerate(use.items()):
    x = cz[(cz["cohort"] == coh) & (cz["ld_panel"] == pnl)].iloc[0]
    vals = [(x["z_lead"], PAL["magenta_light"]), (x["z_lead_given_top"], C_LEAD),
            (x["z_top"], PAL["mid"]), (x["z_top_given_lead"], C_TOP)]
    for k, (v, col) in enumerate(vals):
        axC.bar(j + (k - 1.5) * w, v, width=w * 0.92, color=col, lw=0)
axC.axhline(0, color=PAL["ink"], lw=0.5)
for yv in (-1.96, 1.96):
    axC.axhline(yv, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axC.set_xticks([0, 1])
axC.set_xticklabels(["FinnGen", "UK Biobank"])
axC.set_xlim(-0.55, 1.55)
axC.set_ylim(-4, 11.5)
axC.set_yticks([-3, 0, 3, 6])
axC.set_ylabel("z for type 2 diabetes")
axC.legend([Patch(color=c, lw=0) for c in (PAL["magenta_light"], C_LEAD, PAL["mid"], C_TOP)],
           ["rs650558", "rs650558 | rs665268", "rs665268", "rs665268 | rs650558"], fontsize=5.5, frameon=False,
           loc="upper center", ncol=2, handlelength=0.9, handletextpad=0.4, labelspacing=0.25, columnspacing=0.6,
           borderaxespad=0.1)
panel_letter(fig, axC, "C", dx_mm=-10, dy_mm=2.5)

# ------------------------------------------------------------------ D: diabetes odds ratio per SD lower VAP-1
axD = mm_axes(fig, 146, 10, 24, 26)
style_axes(axD)
s33 = num["signals"]["rs33986943"]
iv = num["ivw"]
rowsD = [(iv["lead"], C_LEAD, "o", "rs650558"),
         (s33["or_marg"], C_AOC3, "o", "rs33986943"),
         (s33["or_cond"], C_AOC3, "s", "rs33986943 | rs665268"),
         (iv["marginal"], PAL["ink2"], "o", f"{iv['marginal']['n']} other signals"),
         (iv["conditional"], PAL["ink2"], "s", f"{iv['conditional']['n']} other | rs665268")]
for i, (d, col, mk, lab) in enumerate(rowsD):
    yy = len(rowsD) - i
    axD.errorbar([d["OR"]], [yy], xerr=[[d["OR"] - d["lo"]], [d["hi"] - d["OR"]]], fmt=mk, ms=3.0, color=col,
                 elinewidth=0.7, capsize=0)
    ylab(axD, yy, lab)
axD.axvline(1, color=PAL["mid"], lw=0.5, zorder=0)
axD.set_xscale("log")
axD.set_xlim(0.88, 1.2)
axD.set_xticks([0.9, 1.0, 1.1])
axD.set_xticklabels(["0.9", "1", "1.1"])
axD.minorticks_off()
axD.set_ylim(0.4, len(rowsD) + 0.6)
axD.set_yticks([])
axD.spines["left"].set_visible(False)
axD.set_xlabel("Diabetes odds ratio\nper SD lower VAP-1")
panel_letter(fig, axD, "D", dx_mm=-30, dy_mm=2.5)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1.pdf, figures/fig1.png and the site copy")
