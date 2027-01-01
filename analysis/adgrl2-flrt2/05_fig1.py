"""Figure 1: an ADGRL2 allele that lowers liver ADGRL2 raises plasma FLRT2 on antibody and aptamer assays."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrow, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, RES, SITE  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

loc = pd.read_csv(RES / "locus.tsv", sep="\t")
ov = pd.read_csv(RES / "olink_variants.tsv", sep="\t")
so = pd.read_csv(RES / "somascan.tsv", sep="\t")
meta = pd.read_csv(RES / "somascan_meta.tsv", sep="\t").iloc[0]
gt = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
can = pd.read_csv(RES / "locus_genes.tsv", sep="\t").set_index("external_name").loc["ADGRL2"]
can = {"start": int(can.canonical_tss), "end": int(can.canonical_end)}
C_KEY, C_OL, C_SO, C_CSF, C_OTHER = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["dusty"], PAL["mid"]
fig = new_figure(height_mm=104)

# A: FLRT2 association across the ADGRL2 region
ax = mm_axes(fig, 13, 66, 86, 33)
style_axes(ax)
x = loc.base_pair_location / 1e6
y = -np.log10(loc.p_value.clip(lower=1e-320))
ax.scatter(x, y, s=2.5, color=C_OTHER, lw=0)
r = loc[loc.base_pair_location == 81800220].iloc[0]
ax.scatter([r.base_pair_location / 1e6], [-np.log10(r.p_value)], s=14, color=C_KEY, lw=0.4, edgecolor="white", zorder=3)
ax.annotate("rs3748770", (r.base_pair_location / 1e6, -np.log10(r.p_value)), xytext=(8, -2), textcoords="offset points",
            fontsize=6, va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=PAL["ink2"], shrinkA=0, shrinkB=2))
ax.set_xlim(81.5, 82.1)
ax.set_ylim(0, 330)
ax.set_ylabel("FLRT2, −log$_{10}$ P")
ax.set_xticklabels([])
panel_letter(fig, ax, "A", dx_mm=-11)
gx = mm_axes(fig, 13, 54, 86, 10)
gx.set_xlim(81.5, 82.1)
gx.set_ylim(-1.6, 1.4)
for s in ("top", "right", "left"):
    gx.spines[s].set_visible(False)
gx.set_yticks([])
a, b = can["start"] / 1e6, can["end"] / 1e6
gx.add_patch(Rectangle((a, 0.15), b - a, 0.5, color=C_KEY, lw=0))
gx.add_patch(FancyArrow(a, 1.0, 0.04, 0, width=0.05, head_width=0.35, head_length=0.012, color=PAL["ink2"], lw=0))
gx.text((a + b) / 2, -0.4, f"{gene('ADGRL2')} (canonical transcript)", fontsize=6, ha="center", va="center")
gx.set_xlabel("Chromosome 1 position (Mb, GRCh38)")

# B: UKB-PPP FLRT2 per allele at the four FLRT2 loci discussed (95% CI)
ax = mm_axes(fig, 136, 54, 34, 45)
style_axes(ax)
loci = [("rs3748770", "ADGRL2", "rs3748770-A"), ("rs1363490", "TENM2", "rs1363490-C"),
        ("rs35872772", "ADGRL3", "rs35872772-C"), ("rs141826184", "LRP1", "R1993W (T)")]
for i, (rs, g_, lab) in enumerate(loci):
    r = ov[(ov.cohort == "UKB-PPP") & (ov.protein == "FLRT2") & (ov.variant == rs)].iloc[0]
    yi = len(loci) - 1 - i
    c = C_KEY if g_ == "ADGRL2" else C_OTHER
    ax.plot([r.beta - 1.96 * r.se, r.beta + 1.96 * r.se], [yi, yi], color=c, lw=0.8)
    ax.scatter([r.beta], [yi], s=12, color=c, lw=0.3, edgecolor="white", zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(range(len(loci))[::-1])
ax.set_yticklabels([f"{gene(g_)}, {lab}" for _, g_, lab in loci])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.15, 0.5)
ax.set_ylim(-0.6, len(loci) - 0.4)
ax.set_xlabel("FLRT2 change per allele (SD)")
panel_letter(fig, ax, "B", dx_mm=-30)

# C: FLRT2 per allele across cohorts and assays (SD units; SomaScan approximated as z / sqrt(2pqn))
ax = mm_axes(fig, 40, 11, 36, 32)
style_axes(ax)
items = []
u = ov[(ov.protein == "FLRT2") & (ov.variant == "rs3748770")].set_index("cohort")
items.append(("UK Biobank, Olink", u.loc["UKB-PPP", "beta"], u.loc["UKB-PPP", "se"], C_OL, "o"))
items.append(("Greek isolates, Olink", u.loc["Png", "beta"], u.loc["Png", "se"], C_OL, "o"))
s3 = so[(so.variant == "rs3748770") & (so.protein == "FLRT2")].set_index("cohort")
lab = {"AGES": "Iceland", "Qatar": "Qatar", "Knight EUR": "Knight, European", "Knight AA": "Knight, African ancestry",
       "AASK": "AASK", "Shetland": "Shetland"}
for k in ["AGES", "Qatar", "Knight EUR", "Knight AA", "AASK", "Shetland"]:
    rr = s3.loc[k]
    items.append((f"{lab[k]}, SomaScan", rr.sd_scale_beta, 1 / np.sqrt(2 * rr.eaf * (1 - rr.eaf) * rr.n), C_SO, "o"))
se_pool = 1 / np.sqrt(sum(2 * rr.eaf * (1 - rr.eaf) * rr.n for _, rr in s3.loc[list(lab)].iterrows()))
items.append(("SomaScan, pooled", meta.pooled_sd_scale_beta, se_pool, C_SO, "D"))
for k, nm in [("CSF Olink", "CSF, Olink"), ("CSF SomaScan", "CSF, SomaScan")]:
    rr = s3.loc[k]
    items.append((nm, rr.sd_scale_beta, 1 / np.sqrt(2 * rr.eaf * (1 - rr.eaf) * rr.n), C_CSF, "o"))
yv = np.arange(len(items))[::-1]
for yi, (nm, bta, se, col, mk) in zip(yv, items):
    ax.plot([bta - 1.96 * se, bta + 1.96 * se], [yi, yi], color=col, lw=0.8)
    ax.scatter([bta], [yi], s=14 if mk == "D" else 10, marker=mk, color=col, lw=0.3, edgecolor="white", zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(yv)
ax.set_yticklabels([i[0] for i in items])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.35, 0.65)
ax.set_ylim(-0.7, len(items) - 0.3)
ax.set_xlabel("FLRT2 change per A allele (SD)")
panel_letter(fig, ax, "C", dx_mm=-38)

# D: ADGRL2 mRNA in GTEx
ax = mm_axes(fig, 101, 11, 20, 32)
style_axes(ax)
g = [("v8", "Liver", "Liver, v8"), ("v10", "Liver", "Liver, v10"), ("v10", "Brain_Cerebellum", "Cerebellum, v10"),
     ("v10", "Brain_Cerebellar_Hemisphere", "Cerebellar\nhemisphere, v10")]
for i, (rel, t, nm) in enumerate(g):
    rr = gt[(gt.release == rel) & (gt.tissue == t)].iloc[0]
    ax.barh(len(g) - 1 - i, rr.nes, height=0.55, color=C_KEY if t == "Liver" else PAL["magenta_light"], lw=0)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(range(len(g))[::-1])
ax.set_yticklabels([x[2] for x in g])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.55, 0.1)
ax.set_xlabel(f"{gene('ADGRL2')} mRNA (NES)")
panel_letter(fig, ax, "D", dx_mm=-26)

# E: the latrophilin aptamer and the other FLRT proteins on SomaScan (z at rs3748770-A)
ax = mm_axes(fig, 145, 11, 23, 32)
style_axes(ax)
e = [("latrophilin", "AASK", "Latrophilin, AASK", C_KEY), ("latrophilin", "Shetland", "Latrophilin, Shetland", C_KEY),
     ("latrophilin", "CSF SomaScan", "Latrophilin, CSF", C_CSF), ("FLRT1", "Qatar", "FLRT1, Qatar", C_OTHER),
     ("FLRT1", "Knight EUR", "FLRT1, Knight", C_OTHER), ("FLRT3", "Qatar", "FLRT3, Qatar", C_OTHER),
     ("FLRT3", "Knight EUR", "FLRT3, Knight", C_OTHER)]
s4 = so[so.variant == "rs3748770"]
for i, (p, c, nm, col) in enumerate(e):
    rr = s4[(s4.protein == p) & (s4.cohort == c)].iloc[0]
    yi = len(e) - 1 - i
    ax.plot([0, rr.z], [yi, yi], color=PAL["light"], lw=1.6, solid_capstyle="butt", zorder=1)
    ax.scatter([rr.z], [yi], s=10, color=col, lw=0.3, edgecolor="white", zorder=3)
ax.axvline(0, color=PAL["ink2"], lw=0.4)
ax.set_yticks(range(len(e))[::-1])
ax.set_yticklabels([x[2] for x in e])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-11, 4)
ax.set_xlabel("z, rs3748770-A")
panel_letter(fig, ax, "E", dx_mm=-24)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("figure 1 written")
