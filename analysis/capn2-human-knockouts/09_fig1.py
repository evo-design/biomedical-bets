"""Figure 1: people homozygous for CAPN2 loss-of-function variants exist although Capn2-null mouse embryos die, and in
FinnGen the CAPN2 frameshift p.Ser462AlafsTer44 associates with coronary disease. Reads only results/ and
numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import FIG, HERE, MANE, REPO, RES, SITE  # noqa: E402

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

NUM = json.load(open(HERE / "numbers.json"))
SITE.mkdir(parents=True, exist_ok=True)
C_DIE, C_OK, C_HUM, C_GRAY = PAL["magenta"], PAL["blue"], PAL["violet"], PAL["mid"]
fig = new_figure(122)

# ------------------------------------------------------------------ (A) what loss of calpain-2 does
ax = mm_axes(fig, 3, 68, 80, 46)
ax.set_xlim(0, 80)
ax.set_ylim(0, 46)
ax.axis("off")
rows = [  # (species, what is lost, outcome, color); outcomes from Dutt 2006, Takano 2011, Postma 2023, this analysis
    ("Mouse", f"{gene('Capn2')}, both copies,\nwhole body (line 1)", "embryos die before\nimplantation", C_DIE),
    ("Mouse", f"{gene('Capn2')}, both copies,\nwhole body (line 2)", "embryos die near day 15;\nplacenta fails", C_DIE),
    ("Mouse", f"{gene('Capn2')}, both copies,\nfetus only", "mice survive", C_OK),
    ("Human", f"{gene('CAPNS1')} (partner subunit),\nboth copies", "born alive, with pulmonary\narterial hypertension",
     PAL["violet_mid"]),
    ("Human", f"{gene('CAPN2')}, both copies", f"{NUM['n_vetted_homozygotes']} people in gnomAD;\nhealth unknown",
     C_HUM),
]
ax.text(0, 44.5, "Species", fontsize=6, va="center")
ax.text(10, 44.5, "Gene and copies lost", fontsize=6, va="center")
ax.text(46, 44.5, "Outcome", fontsize=6, va="center")
ax.plot([0, 80], [42.6, 42.6], color=PAL["ink2"], lw=0.4)
for i, (who, lost, out, col) in enumerate(rows):
    y = 38.2 - i * 8.2
    if i == 3:
        ax.plot([0, 80], [y + 4.1, y + 4.1], color=PAL["light"], lw=0.4)
    ax.text(0, y, who, fontsize=6, va="center")
    ax.text(10, y, lost, fontsize=6, va="center", linespacing=1.05)
    ax.add_patch(Rectangle((42.2, y - 1.6), 2.4, 3.2, color=col, lw=0))
    ax.text(46, y, out, fontsize=6, va="center", linespacing=1.05)
panel_letter(fig, ax, "A", dx_mm=-2.5, dy_mm=1.5)

# ------------------------------------------------------------------ (B) high-confidence pLoF variants along the CDS
P = pd.read_csv(RES / "hc_plof_variants.tsv", sep="\t")
P = P[P.passes_qc & (P.transcript == MANE)].copy()
V = NUM["variants"]
ncod = NUM["gene"]["cds_length"]
axb = mm_axes(fig, 101, 78, 68, 36)
style_axes(axb)
vet_ids = {V[k]["variant_id"] for k in ("fs462", "splice", "fs592")}
other = P[P.hom == 0]
vet = P[P.variant_id.isin(vet_ids)]
dup = P[P.variant_id == V["dup_ex1"]["variant_id"]]
axb.vlines(other.coding_pos, 1, other.ac, color=PAL["light"], lw=0.5, zorder=1)
axb.scatter(other.coding_pos, other.ac, s=5, color=C_GRAY, lw=0, zorder=2)
axb.vlines(vet.coding_pos, 1, vet.ac, color=C_HUM, lw=0.7, zorder=3)
axb.scatter(vet.coding_pos, vet.ac, s=16, color=C_HUM, lw=0, zorder=4)
axb.vlines(dup.coding_pos, 1, dup.ac, color=C_GRAY, lw=0.7, zorder=3)
axb.scatter(dup.coding_pos, dup.ac, s=16, facecolor="white", edgecolor=PAL["ink2"], lw=0.6, zorder=4)
lab = {"fs462": ("Ser462AlafsTer44", 1340, 500), "splice": ("c.1690+1G>A", 1650, 2200),
       "fs592": ("Leu592GlufsTer23", 2090, 9000)}
for k, (txt, x, y) in lab.items():
    r = P[P.variant_id == V[k]["variant_id"]].iloc[0]
    px, py_ = r.coding_pos, r.ac
    axb.plot([px, x - 40 if k != "fs462" else px], [py_ * 1.3, y * 0.7], color=PAL["ink2"], lw=0.4)
    axb.text(x, y, txt, fontsize=6, ha="right", va="center")
axb.text(330, dup.ac.iloc[0], "exon 1 insertion,\nexcluded", fontsize=6, ha="left", va="center", linespacing=1.05)
axb.set_yscale("log")
axb.set_ylim(0.8, 6e4)
axb.set_xlim(0, ncod)
axb.set_xticks([])
axb.spines["bottom"].set_visible(False)
axb.set_ylabel("Allele count")
panel_letter(fig, axb, "B", dx_mm=-12)
axe = mm_axes(fig, 101, 69.5, 68, 5.5)
axe.set_xlim(0, ncod)
axe.set_ylim(0, 1)
axe.axis("off")
acc = 0
lens = json.load(open(RES / "exon_lengths.json"))
hl = {V[k]["cds_exon"] for k in ("fs462", "splice", "fs592")}
for i, n in enumerate(lens, 1):
    col = C_HUM if i in hl else (PAL["mid"] if i % 2 else PAL["mid2"])
    axe.add_patch(Rectangle((acc, 0.35), n, 0.65, color=col, lw=0))
    if i in (1, 12, 15, 17, 21):
        axe.text(acc + n / 2, 0.12, str(i), fontsize=5.5, ha="center", va="center")
    acc += n
axe.text(ncod / 2, -0.55, f"{gene('CAPN2')} coding sequence (exons 1 to 21)", fontsize=6, ha="center", va="center")

# ------------------------------------------------------------------ (C) FinnGen odds ratios, frameshift and missense
E = pd.read_csv(RES / "finngen_endpoints.tsv", sep="\t")
order = ["I9_CORATHER", "I9_ANGINA", "I9_IHD", "I9_CHD", "I9_MI_STRICT", "I9_ATHSCLE", "I9_HEARTFAIL", "I9_STR",
         "C_STROKE"]
axc = mm_axes(fig, 33, 11, 32, 44)
style_axes(axc)
for key, col, dy, mk in (("fs462", C_HUM, -0.17, "o"), ("l600p", PAL["ink2"], 0.17, "s")):
    d = E[E.key == key].set_index("endpoint").loc[order]
    y = np.arange(len(order)) + dy
    axc.hlines(y, d.or_lo, d.or_hi, color=col, lw=0.7)
    axc.scatter(d["or"], y, s=9, color=col, lw=0, marker=mk, zorder=3)
labels = E[E.key == "fs462"].set_index("endpoint").loc[order, "label"]
axc.set_yticks(np.arange(len(order)))
axc.set_yticklabels(labels, fontsize=6)
axc.axvline(1, color=PAL["ink2"], lw=0.4)
axc.set_xscale("log")
axc.set_xlim(0.8, 2.2)
axc.set_xticks([0.8, 1, 1.5, 2])
axc.set_xticklabels(["0.8", "1", "1.5", "2"])
axc.minorticks_off()
axc.set_ylim(len(order) - 0.5, -0.5)
axc.set_xlabel("Odds ratio (95% CI)")
axc.legend(handles=[Line2D([], [], color=C_HUM, marker="o", ms=3, lw=0.7, label="frameshift"),
                    Line2D([], [], color=PAL["ink2"], marker="s", ms=3, lw=0.7, label="Leu600Pro")],
           loc="lower right", bbox_to_anchor=(1.05, 0.0))
panel_letter(fig, axc, "C", dx_mm=-30)

# ------------------------------------------------------------------ (D) the coronary atherosclerosis region
R = pd.read_csv(RES / "finngen_region.tsv.gz", sep="\t")
fs_pos = int(V["fs462"]["variant_id"].split("-")[1])
axd = mm_axes(fig, 80, 11, 36, 44)
style_axes(axd)
x = (R.pos - fs_pos) / 1e6
lp = -np.log10(R.pval)
part = R.r2_fs.fillna(0) >= 0.2
isfs = R.pos == fs_pos
base = ~part & ~isfs
axd.scatter(x[base], lp[base], s=1.5, color=C_GRAY, lw=0, rasterized=True)
axd.scatter(x[part], lp[part], s=7, color=PAL["violet_mid"], lw=0, zorder=3)
axd.scatter(x[isfs], lp[isfs], s=20, color=C_HUM, lw=0, marker="D", zorder=4)
axd.axhline(-np.log10(5e-8), color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)))
axd.text(0.08, lp[isfs].iloc[0] + 0.55, "frameshift", fontsize=6, va="center")
axd.text(0.3, 5.3, "linked\nvariants", fontsize=5.5, va="center", linespacing=1.05)
axd.plot([0.32, 0.23], [4.75, 4.1], color=PAL["ink2"], lw=0.4)
axd.text(-0.62, 9.6, "common variants,\nunlinked", fontsize=5.5, ha="left", va="center", linespacing=1.05)
axd.plot([-0.64, -0.92], [9.6, 9.3], color=PAL["ink2"], lw=0.4)
axd.set_xlim(-1.02, 1.02)
axd.set_ylim(0, 10.5)
axd.set_xticks([-1, 0, 1])
axd.set_xlabel("Distance from frameshift (Mb)")
axd.set_ylabel(r"Coronary atherosclerosis $-\log_{10}$ p")
panel_letter(fig, axd, "D", dx_mm=-10)

# ------------------------------------------------------------------ (E) UK Biobank burden tests, CAPN2 and LDLR
G = pd.read_csv(RES / "genebass_selected.tsv", sep="\t")
short = {131296: "angina (I20)", 131298: "myocardial infarction (I21)", 131306: "chronic IHD (I25)",
         131380: "atherosclerosis (I70)", 131354: "heart failure (I50)", 131366: "stroke (I63)"}
codes = list(short)
axf = mm_axes(fig, 145, 11, 24, 44)
style_axes(axf)
for g, col, dy, mk in (("CAPN2", C_HUM, -0.17, "o"), ("LDLR", PAL["blue"], 0.17, "s")):
    d = G[G.gene == g].set_index("phenocode").loc[codes]
    axf.scatter(d.z_signed, np.arange(len(codes)) + dy, s=10, color=col, lw=0, marker=mk, zorder=3)
axf.axvline(0, color=PAL["ink2"], lw=0.4)
for v in (-1.96, 1.96):
    axf.axvline(v, color=PAL["ink2"], lw=0.4, ls=(0, (3, 2)))
axf.set_yticks(np.arange(len(codes)))
axf.set_yticklabels([short[c] for c in codes], fontsize=6)
axf.set_ylim(len(codes) - 0.5, -0.5)
axf.set_xlim(-3, 9.5)
axf.set_xticks([0, 4, 8])
axf.set_xlabel("Burden z (signed)")
axf.legend(handles=[Line2D([], [], color=C_HUM, marker="o", ms=3, lw=0, label=gene("CAPN2")),
                    Line2D([], [], color=PAL["blue"], marker="s", ms=3, lw=0, label=gene("LDLR"))],
           loc="lower right", bbox_to_anchor=(1.08, 0.0))
panel_letter(fig, axf, "E", dx_mm=-26.5)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
