"""Figure 1: two people in gnomAD are homozygous for different CPT1B loss-of-function variants, whereas mice lacking
Cpt1b die. Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, REPO, RES, SITE  # noqa: E402

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403
from matplotlib.patches import Rectangle  # noqa: E402

NUM = json.load(open(HERE / "numbers.json"))
SITE.mkdir(parents=True, exist_ok=True)
C_DIE, C_OK, C_HUM, C_GRAY = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
fig = new_figure(104)

# ------------------------------------------------------------------ (A) what loss of Cpt1b / CPT1B does
ax = mm_axes(fig, 3, 57, 74, 42)
ax.set_xlim(0, 74)
ax.set_ylim(0, 42)
ax.axis("off")
rows = [  # (who, what is lost, outcome, colour); outcomes from Ji 2008, Haynie 2014, Li 2023, He 2012, this analysis
    ("Mouse", "both copies, whole body", "embryos die by\nmid-gestation", C_DIE),
    ("Mouse", "both copies, heart\nand skeletal muscle", "deaths from 15 weeks,\nenlarged hearts", C_DIE),
    ("Mouse", "both copies, heart\nmuscle cells", "viable; hearts regenerate\nafter injury", C_OK),
    ("Mouse", "one copy, whole body", "heart failure under\npressure overload", PAL["magenta_light"]),
    ("Human", "both copies, whole body", f"{NUM['n_homozygotes']} people in gnomAD;\nhealth unknown", C_HUM),
]
ax.text(0, 40.5, "Species", fontsize=6, va="center")
ax.text(10, 40.5, "Copies lost", fontsize=6, va="center")
ax.text(41, 40.5, "Outcome", fontsize=6, va="center")
ax.plot([0, 74], [38.6, 38.6], color=PAL["ink2"], lw=0.4)
for i, (who, lost, out, col) in enumerate(rows):
    y = 34.2 - i * 7.6
    if i == 4:
        ax.plot([0, 74], [y + 3.8, y + 3.8], color=PAL["light"], lw=0.4)
    ax.text(0, y, who, fontsize=6, va="center")
    ax.text(10, y, lost, fontsize=6, va="center", linespacing=1.05)
    ax.add_patch(Rectangle((37.2, y - 1.6), 2.4, 3.2, color=col, lw=0))
    ax.text(41, y, out, fontsize=6, va="center", linespacing=1.05)
panel_letter(fig, ax, "A", dx_mm=-2.5, dy_mm=1.5)

# ------------------------------------------------------------------ (B) high-confidence pLoF variants along the CDS
P = pd.read_csv(RES / "hc_plof_variants.tsv", sep="\t")
P = P[P.passes_qc].copy()
ncod = NUM["gene"]["cds_length"]
axb = mm_axes(fig, 95, 67, 74, 31)
style_axes(axb)
other = P[P.hom == 0]
homs = P[P.hom > 0]
axb.vlines(other.coding_pos, 1, other.ac, color=PAL["light"], lw=0.5, zorder=1)
axb.scatter(other.coding_pos, other.ac, s=5, color=C_GRAY, lw=0, zorder=2)
axb.vlines(homs.coding_pos, 1, homs.ac, color=C_HUM, lw=0.7, zorder=3)
axb.scatter(homs.coding_pos, homs.ac, s=16, color=C_HUM, lw=0, zorder=4)
for _, r in homs.iterrows():
    lab = r.hgvsp.replace("p.", "") if isinstance(r.hgvsp, str) and r.hgvsp else r.hgvsc
    dx = -95 if r.hgvsc.startswith("c.823") else 40
    axb.text(r.coding_pos + dx, r.ac * 1.6, lab, fontsize=6, ha="right" if dx < 0 else "left", va="bottom")
axb.set_yscale("log")
axb.set_ylim(0.8, 600)
axb.set_xlim(0, ncod)
axb.set_xticks([])
axb.spines["bottom"].set_visible(False)
axb.set_ylabel("Allele count")
panel_letter(fig, axb, "B", dx_mm=-12)
# exon track (MANE Select coding exons, in coding coordinates)
axe = mm_axes(fig, 95, 58.5, 74, 5.5)
axe.set_xlim(0, ncod)
axe.set_ylim(0, 1)
axe.axis("off")
V = NUM["variants"]
acc = 0
lens = json.load(open(RES / "exon_lengths.json"))
for i, n in enumerate(lens, 1):
    col = C_HUM if i in (V["stop"]["cds_exon"], V["splice"]["cds_exon"]) else (PAL["mid"] if i % 2 else PAL["mid2"])
    axe.add_patch(Rectangle((acc, 0.35), n, 0.65, color=col, lw=0))
    if i in (1, 7, 8, 18):
        axe.text(acc + n / 2, 0.12, str(i), fontsize=5.5, ha="center", va="center")
    acc += n
axe.text(ncod / 2, -0.55, f"{gene('CPT1B')} coding sequence (exons 1 to 18)", fontsize=6, ha="center", va="center")

# ------------------------------------------------------------------ (C) pext by tissue
T = pd.read_csv(RES / "pext_tissues.tsv", sep="\t")
axc = mm_axes(fig, 13, 12, 44, 34)
style_axes(axc)
x = np.arange(1, len(T) + 1)
hl = T.tissue.isin(["heart_left_ventricle", "heart_atrial_appendage", "muscle_skeletal"]).values
axc.scatter(x[~hl], T.pext[~hl], s=5, color=C_GRAY, lw=0)
axc.scatter(x[hl], T.pext[hl], s=12, color=C_HUM, lw=0, zorder=3)
axc.axhline(NUM["pext"]["region_mean"], color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)))
axc.plot([4.2, 5.2, 5.2, 4.2], [T.pext[hl].max(), T.pext[hl].max(), T.pext[hl].min(), T.pext[hl].min()],
         color=PAL["ink2"], lw=0.4)
axc.text(6.5, T.pext[hl].mean(), "left ventricle, atrium,\nand skeletal muscle", fontsize=5.5, va="center", linespacing=1.05)
axc.text(len(T), NUM["pext"]["region_mean"] + 0.02, "mean", fontsize=5.5, ha="right", va="bottom")
axc.set_xlim(0, len(T) + 1)
axc.set_ylim(0.3, 0.9)
axc.set_xticks([1, 25, 49])
axc.set_xlabel("GTEx tissue rank")
axc.set_ylabel("pext at both variants")
panel_letter(fig, axc, "C", dx_mm=-11)

# ------------------------------------------------------------------ (D) Genebass burden tests, quantile-quantile
G = pd.read_csv(RES / "genebass_cpt1b_plof.tsv", sep="\t").dropna(subset=["Pvalue_Burden"])
G = G.sort_values("Pvalue_Burden").reset_index(drop=True)
m = len(G)
exp = -np.log10((np.arange(1, m + 1) - 0.5) / m)
obs = -np.log10(G.Pvalue_Burden.values)
sel = G.label.fillna("") != ""
axd = mm_axes(fig, 76, 12, 34, 34)
style_axes(axd)
lim = 5.5
axd.plot([0, lim], [0, lim], color=PAL["ink2"], lw=0.4)
axd.axhline(-np.log10(2.5e-6), color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)))
axd.scatter(exp[~sel], obs[~sel], s=2.2, color=C_GRAY, lw=0)
axd.scatter(exp[sel], obs[sel], s=12, color=C_OK, lw=0, zorder=3)
xe, yo = exp[sel].mean(), obs[sel].mean()
axd.plot([xe + 0.1, 1.0], [yo + 0.1, 1.2], color=PAL["ink2"], lw=0.4)
axd.text(1.05, 1.25, "cardiomyopathy and\nheart failure", fontsize=5.5, va="bottom", linespacing=1.05)
axd.set_xlim(0, lim)
axd.set_ylim(0, lim + 0.5)
axd.set_xlabel(r"Expected $-\log_{10}$ p")
axd.set_ylabel(r"Observed $-\log_{10}$ p")
panel_letter(fig, axd, "D", dx_mm=-10)

# ------------------------------------------------------------------ (E) homozygotes expected in Genes & Health
E = pd.read_csv(RES / "gh_expected_homozygotes.tsv", sep="\t")
axf = mm_axes(fig, 128, 12, 40, 34)
style_axes(axf)
axf.axvspan(0.02, 0.05, color=PAL["faint"], lw=0, zorder=0)
axf.plot(E.F, E.expected_hom, color=C_HUM, lw=0.9)
axf.text(0.059, 0.08, "observed: 0", fontsize=5.5, ha="right", va="bottom")
axf.text(0.035, 1.5, "assumed\nrange", fontsize=5.5, ha="center", va="center", linespacing=1.05)
axf.set_xlim(0, 0.06)
axf.set_ylim(0, 1.6)
axf.set_xticks([0, 0.02, 0.04, 0.06])
axf.set_xticklabels(["0", "0.02", "0.04", "0.06"])
axf.set_xlabel("Inbreeding coefficient")
axf.set_ylabel("Expected homozygotes")
panel_letter(fig, axf, "E", dx_mm=-10)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
