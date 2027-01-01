"""Figure 1: two ZNF675 alleles, plasma CNDP1, urine carnosine, and ZNF675 binding inside CNDP1 (reads results/ only)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import json  # noqa: E402
import shutil  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

from common import FIG, HERE, RES, SITE  # noqa: E402
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.loads((HERE / "numbers.json").read_text())
C1, C2, GR = PAL["magenta"], PAL["blue"], PAL["mid"]

fig = new_figure(height_mm=118)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 3, 64, 56, 48)
ax.set_xlim(0, 100)
ax.set_ylim(0, 80)
ax.axis("off")
exs = pd.read_csv(RES / "cndp1_exons.tsv", sep="\t")
exs = exs[exs.feature == "exon"]
glen = exs.end_rel.max()
gx = lambda rel: 44 + 54 * rel / glen  # noqa: E731
# chr19 with ZNF675 and the allele
ax.add_patch(FancyBboxPatch((2, 68), 32, 5, boxstyle="round,pad=0,rounding_size=2.5", fc=PAL["light"], ec="none"))
ax.add_patch(Rectangle((15, 68), 7, 5, fc=C1, ec="none"))
ax.text(2, 75, "chr19", fontsize=6, va="bottom")
ax.text(18.5, 65.5, gene("ZNF675"), fontsize=6, ha="center", va="top")
ax.text(18.5, 58, "rs8102710-T\nraises its RNA", fontsize=6, ha="center", va="top", linespacing=1.1)
ax.add_patch(FancyArrowPatch((18.5, 47), (18.5, 40.5), arrowstyle="-|>", mutation_scale=6, color=PAL["ink2"], lw=0.6))
ax.add_patch(FancyBboxPatch((9, 30), 19, 9.5, boxstyle="round,pad=0,rounding_size=4", fc=PAL["magenta_light"], ec=C1, lw=0.6))
ax.text(18.5, 34.75, "ZNF675", fontsize=6, ha="center", va="center")
ax.text(18.5, 22, "no mouse\northolog", fontsize=6, ha="center", va="center", linespacing=1.1)
# chr18 CNDP1 gene, with the two ZNF675 sites
ax.plot([gx(0), gx(glen)], [70.5, 70.5], color=PAL["ink2"], lw=0.8)
for x in exs.itertuples():
    ax.add_patch(Rectangle((gx(x.start_rel), 68), max(gx(x.end_rel) - gx(x.start_rel), 0.9), 5,
                           fc=PAL["blue_light"], ec="none"))
ax.text(44, 75, f"chr18, {gene('CNDP1')}", fontsize=6, va="bottom")
for site in N["chipexo"]["znf675_sites"]:
    xs = gx(site["rel_kb"] * 1000)
    ax.plot([xs], [66], marker="^", ms=3.5, color=C1, mec="none")
    ax.add_patch(FancyArrowPatch((28.5, 35), (xs, 64), arrowstyle="-|>", mutation_scale=5, color=C1, lw=0.5,
                                 connectionstyle="arc3,rad=-0.2"))
# liver to plasma to urine
xc = 74
ax.add_patch(FancyArrowPatch((xc, 61), (xc, 50), arrowstyle="-|>", mutation_scale=6, color=PAL["ink2"], lw=0.6))
ax.text(xc + 2, 55.5, "less made", fontsize=6, va="center")
ax.text(xc, 45, "plasma carnosinase-1\nlower", fontsize=6, ha="center", va="center", linespacing=1.1)
ax.add_patch(FancyArrowPatch((xc, 39), (xc, 28), arrowstyle="-|>", mutation_scale=6, color=PAL["ink2"], lw=0.6))
ax.text(xc + 2, 33.5, "less carnosine\nbroken down", fontsize=6, va="center", linespacing=1.1)
ax.text(xc, 22, "urine carnosine\nhigher", fontsize=6, ha="center", va="center", linespacing=1.1)
panel_letter(fig, ax, "A", dx_mm=-1, dy_mm=1.0)

# ---------------------------------------------------------------- B: plasma CNDP1 across studies
ax = mm_axes(fig, 92, 72, 30, 38)
style_axes(ax)
pq = N["pqtl"]
rows = [("UKB-PPP, Olink", pq["ukbppp"], C1), ("Olink meta-analysis", pq["koprulu"], C1),
        ("Fenland, SomaScan", pq["pietzner"], C1), ("Jackson Heart, SomaScan", pq["katz"], C1),
        ("UKB-PPP, Olink", pq["ukbppp_rs4932922"], C2)]
y = np.array([5.5, 4.5, 3.5, 2.5, 0.8])
for yi, (lab, d, c) in zip(y, rows):
    ax.plot([d["lo"], d["hi"]], [yi, yi], color=c, lw=0.8)
    ax.plot(d["beta"], yi, "o", color=c, ms=3.2, mec="none")
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(0.1, 6.2)
ax.set_xlim(-0.55, 0.35)
ax.set_xlabel("Plasma CN1 (SD per allele)")
ax.text(-0.53, 6.05, "rs8102710-T", fontsize=6, va="bottom")
ax.text(-0.53, 1.35, "rs4932922-A", fontsize=6, va="bottom")
panel_letter(fig, ax, "B", dx_mm=-31)

# ---------------------------------------------------------------- C: ZNF675 RNA (GTEx v8)
ax = mm_axes(fig, 139, 72, 28, 38)
style_axes(ax)
gt = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
z = gt[gt.gene == "ZNF675"]
lv1 = z[(z.tissue == "Liver") & (z.allele == "rs8102710")].iloc[0]
lv2 = z[(z.tissue == "Liver") & (z.allele == "rs4932922")].iloc[0]
br = z[z.brain].sort_values("nes")
for yi, x, c in ((2.6, lv1, C1), (0.6, lv2, C2)):
    ax.plot([x.nes - 1.96 * x.se, x.nes + 1.96 * x.se], [yi, yi], color=c, lw=0.8)
    ax.plot(x.nes, yi, "o", color=c, ms=3.2, mec="none")
jit = np.linspace(-0.25, 0.25, len(br))
ax.scatter(br.nes, 1.6 + jit, s=6, color=PAL["violet_mid"], edgecolor="none", zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks([2.6, 1.6, 0.6])
ax.set_yticklabels(["Liver", "13 brain\nregions", "Liver"])
ax.text(0.98, 3.0, "rs8102710-T", fontsize=6, va="bottom", ha="right")
ax.text(0.98, 0.8, "rs4932922-A", fontsize=6, va="bottom", ha="right")
ax.set_ylim(0.1, 3.5)
ax.set_xlim(-0.8, 1.0)
ax.set_xlabel(f"{gene('ZNF675')} RNA (NES per allele)")
panel_letter(fig, ax, "C", dx_mm=-14)

# ---------------------------------------------------------------- D: ratio test, urine carnosine
ax = mm_axes(fig, 30, 10, 36, 46)
style_axes(ax)
ra = pd.read_csv(RES / "ratios.tsv", sep="\t")
cr = ra[(ra.outcome == "carnosine") & ra.R.notna()]
cis = cr[cr.set == "cis"].sort_values("p_x")
iv = N["ratio"]["carnosine"]["ivw"]
items = [(f"{x.rsid} (cis)", x.R, x.lo, x.hi, PAL["blue_dark"], "o") for x in cis.itertuples()]
items += [("cis leads, pooled", iv["R"], iv["lo"], iv["hi"], PAL["blue_dark"], "D")]
for lab in ("rs8102710-T", "rs4932922-A"):
    x = cr[cr.label == lab].iloc[0]
    items.append((f"{lab} (trans)", x.R, x.lo, x.hi, C1 if lab == "rs8102710-T" else C2, "o"))
ys = np.array([7, 6, 5, 4, 2.9, 1.6, 0.6])
for yi, (lab, R, lo, hi, c, mk) in zip(ys, items):
    ax.plot([lo, hi], [yi, yi], color=c, lw=0.8)
    ax.plot(R, yi, mk, color=c, ms=3.4 if mk == "o" else 3.6, mec="none")
ax.axvspan(iv["lo"], iv["hi"], color=PAL["blue_light"], alpha=0.45, lw=0, zorder=0)
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks(ys)
ax.set_yticklabels([i[0] for i in items])
ax.set_ylim(0, 7.6)
ax.set_xlim(-1.9, 0.25)
ax.set_xlabel("Urine carnosine (log2) per\nplasma CN1 SD")
panel_letter(fig, ax, "D", dx_mm=-27)

# ---------------------------------------------------------------- E: three metabolites
ax = mm_axes(fig, 82, 10, 30, 46)
style_axes(ax)
mets = [("carnosine", "Carnosine"), ("homocarnosine", "Homocarnosine"), ("n_acetylcarnosine", "N-acetyl-\ncarnosine")]
for i, (k, lab) in enumerate(mets):
    yc = 2 - i
    d = N["ratio"][k]
    ax.plot([d["ivw"]["lo"], d["ivw"]["hi"]], [yc + 0.15] * 2, color=PAL["blue_dark"], lw=0.8)
    ax.plot(d["ivw"]["R"], yc + 0.15, "D", color=PAL["blue_dark"], ms=3.4, mec="none")
    t = d["rs8102710"]
    ax.plot([t["lo"], t["hi"]], [yc - 0.15] * 2, color=C1, lw=0.8)
    ax.plot(t["R"], yc - 0.15, "o", color=C1, ms=3.4, mec="none")
ax.axvline(0, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
ax.set_yticks([2, 1, 0])
ax.set_yticklabels([m[1] for m in mets])
ax.set_ylim(-0.95, 2.5)
ax.set_xlim(-1.1, 0.35)
ax.set_xlabel("Urine metabolite (log2) per\nplasma CN1 SD")
ax.plot([], [], "D", color=PAL["blue_dark"], ms=3.4, mec="none", label="cis, pooled")
ax.plot([], [], "o", color=C1, ms=3.4, mec="none", label="rs8102710-T")
ax.legend(loc="lower left", bbox_to_anchor=(-0.03, -0.02), fontsize=6, handletextpad=0.2)
panel_letter(fig, ax, "E", dx_mm=-17)

# ---------------------------------------------------------------- F: ChIP-exo peaks in the CNDP1 window
ax = mm_axes(fig, 126, 10, 43, 46)
style_axes(ax)
ks = pd.read_csv(RES / "kzfp_cndp1_sites.tsv", sep="\t")
ex = pd.read_csv(RES / "cndp1_exons.tsv", sep="\t")
ex = ex[ex.feature == "exon"]
for x in ks.itertuples():
    c = C1 if x.kzfp == "ZNF675" else (C2 if x.kzfp == "ZNF765" else GR)
    z_ = 3 if x.kzfp in ("ZNF675", "ZNF765") else 2
    ax.plot([x.rel_tss / 1000] * 2, [0, x.score], color=c, lw=0.9, zorder=z_)
    ax.plot(x.rel_tss / 1000, x.score, "o", color=c, ms=2.6, mec="none", zorder=z_)
gy = -230
ax.plot([0, glen / 1000], [gy, gy], color=PAL["ink2"], lw=0.7)
for x in ex.itertuples():
    ax.add_patch(Rectangle((x.start_rel / 1000, gy - 60), max((x.end_rel - x.start_rel) / 1000, 0.6), 120,
                           fc=PAL["blue_light"], ec="none"))
ax.text(glen / 2000, gy - 95, gene("CNDP1"), fontsize=6, ha="center", va="top")
s1, s2 = N["chipexo"]["znf675_sites"]
ax.text(s1["rel_kb"] - 1.5, s1["score"] + 40, s1["repeat"], fontsize=6, ha="right", va="bottom")
ax.text(s2["rel_kb"] + 1.5, s2["score"] + 40, s2["repeat"], fontsize=6, ha="left", va="bottom")
ax.set_xlim(-52, 106)
ax.set_ylim(-470, 2000)
ax.spines["left"].set_bounds(0, 2000)
ax.set_xticks([-50, 0, 50, 100])
ax.set_xlabel(f"Position from {gene('CNDP1')} start (kb)")
ax.set_ylabel("ChIP-exo peak score")
ax.set_yticks([0, 500, 1000, 1500, 2000])
ax.plot([], [], color=C1, lw=0.9, label="ZNF675")
ax.plot([], [], color=C2, lw=0.9, label="ZNF765")
ax.plot([], [], color=GR, lw=0.9, label="14 other KZFPs")
ax.legend(loc="center right", fontsize=6, bbox_to_anchor=(1.03, 0.5))
panel_letter(fig, ax, "F", dx_mm=-11)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("wrote figures/fig1.pdf, figures/fig1.png and the site copy")
