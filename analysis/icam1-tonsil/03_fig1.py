#!/usr/bin/env python3
"""Figure 1 of icam1-tonsil. Reads only results/ and numbers.json; writes figures/fig1.{pdf,png} and copies the PNG
to site/assets/figures/icam1-tonsil/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
from paths import REPO  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
A = N["analysis (01_analysis.py)"]
reg = pd.read_csv(R / "region_cdta.tsv", sep="\t")
genes = pd.read_csv(R / "genes.tsv", sep="\t")
ep = pd.read_csv(R / "endpoints.tsv", sep="\t").set_index("endpoint")
phe = pd.read_csv(R / "icam1_lof_phewas.tsv", sep="\t")
pq = pd.read_csv(R / "pqtl.tsv", sep="\t")
FS, INTRON = "19_10283576_C_CG", "19_10279738_T_C"
HI, GREY = PAL["magenta"], PAL["mid"]

fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: chronic tonsil disease around ICAM1
ax = mm_axes(fig, 12, 68, 78, 36)
style_axes(ax)
x = reg.pos / 1e6
hit = reg.vid.isin([FS, INTRON])
ax.scatter(x[~hit], reg.mlog10p[~hit], s=1.5, color=GREY, lw=0, rasterized=True, zorder=2)
ax.scatter(x[hit], reg.mlog10p[hit], s=10, color=HI, lw=0, zorder=3)
ax.axhline(-np.log10(5e-8), color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
for vid, lab, dx, dy in [(FS, "frameshift\nrs753950049", 0.09, -1.6), (INTRON, "intronic\nrs184461387", -0.09, -1.6)]:
    r = reg[reg.vid == vid].iloc[0]
    ax.annotate(lab, (r.pos / 1e6, r.mlog10p), xytext=(r.pos / 1e6 + dx, r.mlog10p + dy), fontsize=6, ha="center", va="top",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=1.5))
ax.set_xlim(10.0, 10.6)
ax.set_ylim(0, 12.5)
ax.set_xticklabels([])
ax.set_ylabel("Chronic tonsil disease,\n$-$log$_{10}$ P")
panel_letter(fig, ax, "A", dx_mm=-10)
gx = mm_axes(fig, 12, 56, 78, 10)
gx.set_xlim(10.0, 10.6)
gx.set_ylim(-1.6, 1.0)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
show = ["ICAM1", "TYK2", "S1PR2", "DNMT1", "KEAP1", "PDE4A", "CDC37"]
k = 0
for g in genes.itertuples():
    row = k % 2
    k += 1
    col = HI if g.gene == "ICAM1" else PAL["ink2"]
    y0 = 0.4 - row * 0.9
    gx.plot([max(g.start, 10.0e6) / 1e6, min(g.end, 10.6e6) / 1e6], [y0] * 2, color=col, lw=2.0 if g.gene == "ICAM1" else 1.2,
            solid_capstyle="butt")
    if g.gene in show:
        gx.text((max(g.start, 10.0e6) + min(g.end, 10.6e6)) / 2e6, y0 - 0.32, gene(g.gene), fontsize=5.5, ha="center", va="top")
gx.set_xlabel("Chromosome 19 position (Mb, GRCh38)")

# ---------------------------------------------------------------- B: odds ratios of carrying the frameshift
bx = mm_axes(fig, 128, 56, 40, 48)
style_axes(bx)
rows = [("J10_CHRONTONSADEN", "Chronic tonsil disease", HI), ("J10_TONSILLECTOMY", "Tonsillectomy", HI),
        ("J10_PERITONSABSC", "Peritonsillar abscess", HI), ("J10_TONSILLITIS", "Other tonsillitis", HI),
        ("J10_UPPERDIS", "Other upper airway", PAL["violet"]),
        ("U", "Upper-airway infections", PAL["blue"]), ("C", "Other infections", PAL["blue"]),
        ("K11_APPENDECTOMY", "Appendectomy", PAL["ink2"]), ("K11_CHOLECYSTECTOMY", "Cholecystectomy", PAL["ink2"]),
        ("K11_HERNIA", "Hernia", PAL["ink2"])]
ys = []
y = 0
for i, (k_, lab, col) in enumerate(rows):
    if i in (5, 7):
        y -= 0.6
    if k_ in ("U", "C"):
        s = A[f"set_{k_}"]
        b, se = s["beta"], s["se"]
    else:
        b, se = ep.loc[k_, "BETA"], ep.loc[k_, "SE"]
    bx.plot([np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)], [y, y], color=col, lw=0.8)
    bx.scatter([np.exp(b)], [y], s=10, color=col, lw=0, zorder=3, marker="D" if k_ in ("U", "C") else "o")
    ys.append(y)
    y -= 1
bx.axvline(1, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
bx.set_xscale("log")
bx.set_xticks([0.5, 0.7, 1.0, 1.4])
bx.set_xticklabels(["0.5", "0.7", "1.0", "1.4"])
bx.minorticks_off()
bx.set_yticks(ys)
bx.set_yticklabels([r[1] for r in rows], fontsize=6)
bx.set_ylim(y + 0.4, 0.6)
bx.set_xlabel("Odds ratio for carriers (95% CI)")
panel_letter(fig, bx, "B", dx_mm=-31)

# ---------------------------------------------------------------- C: all 2,466 endpoints
cx = mm_axes(fig, 12, 10, 66, 34)
style_axes(cx)
cat_order = sorted(phe.category.fillna("").unique())
ph = phe.sort_values(["category", "PHENO"]).reset_index(drop=True)
xs = np.arange(len(ph))
sign = np.where(ph.BETA < 0, 1, -1)
tons = ph.PHENO.isin(["J10_CHRONTONSADEN", "J10_TONSILLECTOMY", "J10_PERITONSABSC", "J10_TONSILLITIS"])
upd = (ph.PHENO == "J10_UPPERDIS").values
rest = ~tons & ~upd
cx.scatter(xs[rest], (sign * ph.LOG10P)[rest], s=1.5, color=GREY, lw=0, rasterized=True)
cx.scatter(xs[upd], (sign * ph.LOG10P)[upd], s=10, color=PAL["violet"], lw=0, zorder=5)
cx.scatter(xs[tons], (sign * ph.LOG10P)[tons], s=10, color=HI, lw=0, zorder=4)
bon = -np.log10(N["derived (02_numbers.py)"]["bonferroni_p"])
for yy in (bon, -bon):
    cx.axhline(yy, color=PAL["ink2"], lw=0.5, ls=(0, (3, 2)))
cx.axhline(0, color=INK, lw=0.4)
r = ph[ph.PHENO == "J10_CHRONTONSADEN"].iloc[0]
cx.annotate("Chronic tonsil disease", (r.name, r.LOG10P), xytext=(r.name + 250, r.LOG10P - 0.4), fontsize=6, ha="left", va="center",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=1.5))
r = ph[ph.PHENO == "J10_UPPERDIS"].iloc[0]
cx.annotate("Other upper airway", (r.name, r.LOG10P), xytext=(r.name + 250, r.LOG10P + 1.6), fontsize=6, ha="left",
            va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=INK, shrinkA=0, shrinkB=1.5))
cx.set_xlim(-20, len(ph) + 20)
cx.set_ylim(-6.5, 12.5)
cx.set_yticks([-5, 0, 5, 10])
cx.set_yticklabels(["5", "0", "5", "10"])
cx.set_xticks([])
cx.set_xlabel("FinnGen endpoints, grouped by category")
cx.set_ylabel("$-$log$_{10}$ P\n(up, lower risk; down, higher)")
panel_letter(fig, cx, "C", dx_mm=-10)

# ---------------------------------------------------------------- D: plasma ICAM-1 by allele and assay
dx_ = mm_axes(fig, 100, 10, 68, 34)
style_axes(dx_)
dx_.axhline(0, color=PAL["ink2"], lw=0.5)
groups = [(FS, "Frameshift"), (INTRON, "Intronic\npartner"), ("19_10285007_A_G", "rs5498"), ("19_10282558_A_G", "rs5030377")]
for gi, (v, lab) in enumerate(groups):
    for j, plat in enumerate(["Olink", "SomaScan"]):
        r = pq[(pq.variant == v) & (pq.platform == plat)].iloc[0]
        xx = gi * 2.6 + j
        col = (HI if gi < 2 else PAL["blue"]) if plat == "Olink" else (PAL["magenta_light"] if gi < 2 else PAL["blue_light"])
        dx_.bar(xx, r.beta, width=0.8, color=col, lw=0)
        dx_.plot([xx, xx], [r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], color=INK, lw=0.6)
dx_.set_xticks([gi * 2.6 + 0.5 for gi in range(len(groups))])
dx_.set_xticklabels([g[1] for g in groups], fontsize=6)
dx_.set_ylabel("Plasma ICAM-1 per allele (SD)")
dx_.set_ylim(-2.6, 0.8)
from matplotlib.patches import Patch  # noqa: E402
dx_.legend(handles=[Patch(color=PAL["ink2"], label="Olink"), Patch(color=PAL["mid2"], label="SomaScan")],
           loc="lower right", fontsize=5.5, ncol=2)
panel_letter(fig, dx_, "D", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "icam1-tonsil"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
