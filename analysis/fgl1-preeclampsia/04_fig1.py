"""Figure 1 of fgl1-preeclampsia: the FGL1 frameshift leads the FinnGen pre-eclampsia signal, apart from the published
FGL1 missense lead, and both alleles raise the risk of hypertension in pregnancy only.

    python3 -I analysis/fgl1-preeclampsia/04_fig1.py

Reads results/ (including genes_window.tsv, the Ensembl genes of the window) and numbers.json; writes figures/fig1.{pdf,png} and
copies the PNG to site/assets/figures/fgl1-preeclampsia/.
"""
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, SEQ_BLUE, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from paths import REPO  # noqa: E402

SLUG = "fgl1-preeclampsia"
A = REPO / "analysis" / SLUG
R = A / "results"
N = json.loads((A / "numbers.json").read_text())
FS_POS = int(N["external"]["frameshift"]["variant"].split("-")[1])
MS_POS = int(N["external"]["missense"]["variant"].split("-")[1])
W0, W1 = FS_POS - 500_000, FS_POS + 500_000  # 1 Mb window centred on the frameshift
FS_LAB, MS_LAB = N["external"]["frameshift"]["hgvsp"], N["external"]["missense"]["hgvsp"]
C_FS, C_MS, C_OTHER = PAL["magenta"], PAL["violet"], PAL["mid"]

fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: protein schematic
ax = mm_axes(fig, 6, 66, 44, 38)
ax.set_xlim(-8, 330)
ax.set_ylim(0, 10)
ax.axis("off")
L = N["derived"]["fgl1_length"]
d0, d1 = N["derived"]["fbg_domain_start"], N["derived"]["fbg_domain_end"]
fsc, msc = N["derived"]["fs_codon"], N["derived"]["ms_codon"]
s0, s1 = N["derived"]["signal_start"], N["derived"]["signal_end"]


def protein(y, end, label):
    ax.add_patch(__import__("matplotlib").patches.Rectangle((1, y - 0.25), end - 1, 0.5, color=PAL["mid2"], lw=0))
    if end > d0:
        ax.add_patch(__import__("matplotlib").patches.Rectangle((d0, y - 0.6), min(end, d1) - d0, 1.2,
                                                                 color=PAL["blue_light"], lw=0))
    ax.add_patch(__import__("matplotlib").patches.Rectangle((s0, y - 0.45), s1 - s0, 0.9, color=PAL["wheat"], lw=0))
    ax.text(-6, y + 1.05, label, ha="left", va="bottom", fontsize=6)


protein(7.2, L, f"FGL1 ({L} residues)")
ax.text((d0 + d1) / 2, 7.2, "fibrinogen-like domain", ha="center", va="center", fontsize=5.5)
for pos, col in ((fsc, C_FS), (msc, C_MS)):
    ax.plot([pos, pos], [7.2 - 0.6, 7.2 - 1.5], color=col, lw=0.8)
    ax.plot(pos, 7.2 - 1.5, marker="v", ms=3.5, color=col, mec="none")
ax.text(fsc - 4, 4.85, FS_LAB, ha="right", va="center", fontsize=5.5)
ax.text(msc + 4, 4.85, MS_LAB, ha="left", va="center", fontsize=5.5)
protein(2.0, fsc, "frameshift product")
ax.plot([fsc, L], [2.0, 2.0], color=PAL["mid"], lw=0.5, ls=(0, (1.5, 1.5)))
ax.text(L, 2.0 - 1.1, f"{L - fsc} residues lost", ha="right", va="top", fontsize=5.5)

# ---------------------------------------------------------------- B: regional association plot
reg = pd.read_csv(R / "region_O15_PREECLAMPS.tsv", sep="\t")
reg = reg[(reg.pos >= W0) & (reg.pos <= W1)].copy()
reg["lp"] = -np.log10(reg.pval)
axb = mm_axes(fig, 62, 77, 66, 29)
style_axes(axb)
bins = [(0.8, 1.01, SEQ_BLUE[6], "0.8 to 1"), (0.5, 0.8, SEQ_BLUE[4], "0.5 to 0.8"), (0.2, 0.5, SEQ_BLUE[2], "0.2 to 0.5"),
        (0.05, 0.2, SEQ_BLUE[1], "0.05 to 0.2")]
nan = reg[reg.r2_frameshift.isna()]
axb.scatter(nan.pos / 1e6, nan.lp, s=2.0, color=PAL["light"], lw=0, zorder=1, label="below 0.05 or untyped")
for lo, hi, col, lab in bins[::-1]:
    s = reg[(reg.r2_frameshift >= lo) & (reg.r2_frameshift < hi) & (reg.pos != FS_POS)]
    axb.scatter(s.pos / 1e6, s.lp, s=3.5, color=col, lw=0, zorder=2, label=lab)
f = reg[reg.pos == FS_POS].iloc[0]
m = reg[reg.pos == MS_POS].iloc[0]
axb.scatter([f.pos / 1e6], [f.lp], s=16, marker="D", color=C_FS, lw=0, zorder=4)
axb.scatter([m.pos / 1e6], [m.lp], s=16, marker="D", color=C_MS, lw=0, zorder=4)
axb.annotate("frameshift", (f.pos / 1e6, f.lp), xytext=(f.pos / 1e6 + 0.06, f.lp + 0.3), fontsize=5.5, va="center",
             arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
axb.annotate("missense", (m.pos / 1e6, m.lp), xytext=(m.pos / 1e6 - 0.16, m.lp - 1.3), fontsize=5.5, va="center",
             ha="right", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"]))
axb.axhline(-math.log10(5e-8), xmin=0.33, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=0)
axb.set_xlim(W0 / 1e6, W1 / 1e6)
axb.set_ylim(0, 9.2)
axb.set_xticklabels([])
axb.set_ylabel("Preeclampsia, −log10 P")
leg = axb.legend(title="r² with frameshift", loc="upper left", fontsize=5, title_fontsize=5, markerscale=1.6,
                 handletextpad=0.2, borderaxespad=0.0, labelspacing=0.15, bbox_to_anchor=(0.0, 1.04))
leg._legend_box.align = "left"
leg.get_title().set_color(PAL["ink"])
# gene track
axg = mm_axes(fig, 62, 66, 66, 9)
axg.set_xlim(W0 / 1e6, W1 / 1e6)
axg.set_ylim(-1.6, 1.0)
for s in ("top", "right", "left"):
    axg.spines[s].set_visible(False)
axg.set_yticks([])
genes = pd.read_csv(R / "genes_window.tsv", sep="\t").sort_values("start").to_dict("records")
for i, g in enumerate(genes):
    y = 0.35 if i % 2 == 0 else -0.75
    x0, x1 = max(g["start"], W0) / 1e6, min(g["end"], W1) / 1e6
    col = C_FS if g["external_name"] == "FGL1" else PAL["mid"]
    axg.plot([x0, x1], [y, y], color=col, lw=2.0, solid_capstyle="butt")
    axg.text((x0 + x1) / 2, y + 0.45, gene(g["external_name"]), ha="center", va="bottom", fontsize=5)
axg.set_xlabel("Chromosome 8 position (Mb, GRCh38)")
axg.xaxis.set_major_locator(__import__("matplotlib").ticker.MultipleLocator(0.25))
axb.xaxis.set_major_locator(__import__("matplotlib").ticker.MultipleLocator(0.25))

# ---------------------------------------------------------------- C: SuSiE credible set
cs = pd.read_csv(R / "susie_fgl1_cs.tsv", sep="\t").sort_values("position")
axc = mm_axes(fig, 148, 70, 21, 36)
style_axes(axc)
lab = []
for r in cs.itertuples():
    kind = "frameshift" if r.most_severe == "frameshift_variant" else "intron"
    lab.append(f"{r.gene_most_severe} {kind}")
y = np.arange(len(cs))[::-1]
cols = [C_FS if r.most_severe == "frameshift_variant" else C_OTHER for r in cs.itertuples()]
axc.barh(y, cs.cs_specific_prob, color=cols, height=0.65, lw=0)
axc.set_yticks(y)
axc.set_yticklabels(lab)
axc.set_xlim(0, 0.5)
axc.set_xticks([0, 0.25, 0.5])
axc.set_xticklabels(["0", "0.25", "0.5"])
axc.set_xlabel("Posterior inclusion\nprobability")
axc.tick_params(axis="y", length=0)

# ---------------------------------------------------------------- D: allele frequency by ancestry (gnomAD v4.1)
af = pd.read_csv(R / "gnomad_af.tsv", sep="\t")
order = [("fin", "Finnish"), ("eas", "East Asian"), ("amr", "Admixed American"), ("nfe", "Non-Finnish European"),
         ("sas", "South Asian"), ("mid", "Middle Eastern"), ("afr", "African"), ("asj", "Ashkenazi Jewish")]
axd = mm_axes(fig, 30, 9, 24, 44)
style_axes(axd)
yy = np.arange(len(order))[::-1]
for k, (tag, col, off) in enumerate((("frameshift", C_FS, 0.19), ("missense", C_MS, -0.19))):
    v = [100 * af[(af.variant == tag) & (af.group == g)].af.iloc[0] for g, _ in order]
    axd.barh(yy + off, v, height=0.36, color=col, lw=0, label=tag)
axd.set_yticks(yy)
axd.set_yticklabels([n for _, n in order])
axd.tick_params(axis="y", length=0)
axd.set_xlabel("Allele frequency (%)")
axd.set_xlim(0, 4)
axd.legend(loc="center right", fontsize=5.5, borderaxespad=0.0)

# ---------------------------------------------------------------- E: forest plot of pregnancy and hypertension endpoints
T = pd.read_csv(R / "pregnancy_endpoints.tsv", sep="\t")
ep = [("O15_PREECLAMPS", "Preeclampsia"), ("O15_PRE_OR_ECLAMPSIA", "Preeclampsia or eclampsia"),
      ("O15_PREEC_OR_FETGRO", "Preeclampsia or poor fetal growth"),
      ("O15_GESTAT_OEDEM_PREINUR", "Edema and proteinuria, no hypertension"),
      ("O15_HYPTENSPREG", "Any hypertension in pregnancy"), ("O15_GESTAT_HYPERT", "Gestational hypertension"),
      ("I9_HYPTENS", "Hypertension"), ("I9_HYPTENSESS", "Essential hypertension")]
axe = mm_axes(fig, 99, 9, 32, 44)
style_axes(axe)
ye = np.arange(len(ep))[::-1].astype(float)
ye[-2:] -= 0.5
for tag, col, off in (("frameshift", C_FS, 0.17), ("missense", C_MS, -0.17)):
    for (e, _), yv in zip(ep, ye):
        r = T[(T.variant == tag) & (T.phenocode == e)].iloc[0]
        axe.plot([r.OR_lo, r.OR_hi], [yv + off, yv + off], color=col, lw=0.8)
        axe.plot(r.OR, yv + off, "o", ms=2.6, color=col, mec="none")
axe.axvline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
axe.axhline(1.25 - 0.5 + 0.25, color=PAL["light"], lw=0.5)
axe.set_xscale("log")
axe.set_xlim(0.9, 1.7)
axe.set_xticks([0.9, 1.0, 1.2, 1.4, 1.6])
axe.set_xticklabels(["0.9", "1", "1.2", "1.4", "1.6"])
axe.xaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
axe.set_yticks(ye)
axe.set_yticklabels([n for _, n in ep])
axe.tick_params(axis="y", length=0)
axe.set_ylim(-1.0, len(ep) - 0.4)
axe.set_xlabel("Odds ratio per allele (95% CI)")

# ---------------------------------------------------------------- F: phenome-wide results for the frameshift
P = pd.read_csv(R / "pheweb_frameshift_all.tsv", sep="\t")
P = P[P.pval.notna()].copy()
cats = sorted(P.category.unique())
P["lp"] = -np.log10(P.pval)
P["preg"] = P.phenocode.str.startswith("O15_")
P = P.sort_values(["category", "phenocode"]).reset_index(drop=True)
P["x"] = np.arange(len(P))
axf = mm_axes(fig, 142, 9, 27, 44)
style_axes(axf)
axf.scatter(P[~P.preg].x, P[~P.preg].lp, s=3, color=C_OTHER, lw=0, label="other endpoints")
axf.scatter(P[P.preg].x, P[P.preg].lp, s=5, color=C_FS, lw=0, label="pregnancy endpoints")
axf.axhline(-math.log10(0.05 / N["finngen"]["pheweb"]["n_endpoints"]), color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
axf.set_xticks([])
axf.set_xlabel(f"{N['finngen']['pheweb']['n_endpoints']:,} FinnGen endpoints,\nlisted where P < 0.05")
axf.set_ylabel("Frameshift, −log10 P")
axf.set_ylim(0, 8.6)
axf.set_xlim(-3, len(P) + 2)
axf.legend(loc="upper left", fontsize=5, markerscale=1.6, borderaxespad=0.0, handletextpad=0.1)

for a_, l_, dx in ((ax, "A", -5.0), (axb, "B", -9.0), (axc, "C", -27.0), (axd, "D", -28.0), (axe, "E", -41.0),
                   (axf, "F", -10.0)):
    panel_letter(fig, a_, l_, dx_mm=dx)
audit_text(fig)
(A / "figures").mkdir(exist_ok=True)
save(fig, str(A / "figures/fig1"))
site = REPO / "site/assets/figures" / SLUG
site.mkdir(parents=True, exist_ok=True)
shutil.copy(A / "figures/fig1.png", site / "fig1.png")
print("wrote fig1")
