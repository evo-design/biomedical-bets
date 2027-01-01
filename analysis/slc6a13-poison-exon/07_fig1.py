"""Figure 1: the butyrobetaine-raising SLC6A13 haplotype favors a frameshifting poison exon over the productive transcript.
Reads results/ and numbers.json only."""
import csv
import json
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Rectangle, FancyArrowPatch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
NUM = json.load(open(HERE / "numbers.json"))
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "slc6a13-poison-exon"
gw = {r["label"]: r for r in csv.DictReader(open(RES / "gwas_rs10774021.tsv"), delimiter="\t")}
eq = [r for r in csv.DictReader(open(RES / "eqtlgen_rs10774021.tsv"), delimiter="\t") if r["snp"] == "rs10774021"]
T = NUM["coloc"]["tally"]
E = NUM["exon"]
C_POS, C_NEG, C_NA = PAL["magenta"], PAL["blue"], PAL["light"]

fig = new_figure(height_mm=96)

# (A) exon structure and consequence
ax = mm_axes(fig, 4, 47, 86, 42)
ax.set_xlim(0, 100)
ax.set_ylim(0, 44)
ax.axis("off")
y1, y2 = 30, 11


def exon(x, w, y, col, lab=None):
    ax.add_patch(Rectangle((x, y - 2.2), w, 4.4, color=col, lw=0))
    if lab:
        ax.text(x + w / 2, y - 4.0, lab, ha="center", va="top", fontsize=6)


def arc(x0, x1, y, h, col, lw=0.8):
    ax.add_patch(FancyArrowPatch((x0, y + 2.2), (x1, y + 2.2), connectionstyle=f"arc3,rad=-{h}", arrowstyle="-", color=col, lw=lw))


# productive splicing (top) and exon inclusion (bottom); transcript drawn 5' to 3'
for y in (y1, y2):
    ax.plot([4, 84], [y, y], color=PAL["mid"], lw=0.6, zorder=0)
    exon(4, 13, y, PAL["ink2"], "exon 4")
    exon(71, 13, y, PAL["ink2"], "exon 5")
exon(38, 12, y2, C_POS, f"{E['exon_len']} nt")
arc(17, 71, y1, 0.22, INK)
arc(17, 38, y2, 0.35, INK)
arc(50, 71, y2, 0.35, INK)
ax.text(0, y1 + 11, "Productive splicing (MANE Select)", fontsize=6, ha="left")
ax.text(0, y2 + 10, "Exon included (stop codon and frameshift)", fontsize=6, ha="left")
ax.text(87, y1, f"{E['mane_protein_aa']} aa", fontsize=6, ha="left", va="center")
ax.text(87, y2 + 1.6, f"{E['first_stop_aa']} aa,", fontsize=6, ha="left", va="center")
ax.text(87, y2 - 1.6, "decay", fontsize=6, ha="left", va="center")
panel_letter(fig, ax, "A", dx_mm=-1)

# (B) metabolite effects of rs10774021-T
ax = mm_axes(fig, 120, 52, 48, 38)
style_axes(ax)
items = [("GCKD_P_GBB", "GCKD plasma GBB"), ("GCKD_U_GBB", "GCKD urine GBB"), ("GCKD_P_MIAA", "GCKD plasma MIAA"),
         ("GCKD_U_MIAA", "GCKD urine MIAA"), ("CLSA_GBB", "CLSA plasma GBB"), ("CLSA_MIAA", "CLSA plasma MIAA"),
         ("CLSA_BAIBA", "CLSA plasma BAIBA")]
for i, (k, lab) in enumerate(items):
    z = float(gw[k]["z_T"])
    ax.barh(i, z, color=PAL["violet_mid"] if "urine" in lab else PAL["violet"], height=0.7, lw=0)
ax.axvline(0, color=INK, lw=0.4)
ax.set_yticks(range(len(items)))
ax.set_yticklabels([l for _, l in items])
ax.invert_yaxis()
ax.set_xlabel("Effect of rs10774021-T (z)")
ax.set_xlim(-9, 27)
panel_letter(fig, ax, "B", dx_mm=-30)

# (C) colocalization signs by feature and QTL source
ax = mm_axes(fig, 36, 9, 62, 32)
style_axes(ax)
rows = [("cassette exon::GTEx_v10", "Exon, GTEx"), ("cassette exon::kidney cortex", "Exon, GTEx kidney cortex"),
        ("cassette exon::ROSMAP", "Exon, ROSMAP"), ("cassette exon::BrainSeq", "Exon, BrainSeq"),
        ("NMD transcript::GTEx_v10", "NMD transcript, GTEx"), ("NMD transcript::ROSMAP", "NMD transcript, ROSMAP"),
        ("MANE transcript::GTEx_v10", "MANE transcript, GTEx"), ("gene::GTEx_v10", "Whole gene, GTEx"),
        ("inclusion junction::GTEx_v10", "Inclusion junctions, GTEx"),
        ("skipping junction::GTEx_v10", "Skipping junction, GTEx")]
for i, (k, lab) in enumerate(rows):
    t = T[k]
    n = t["same"] + t["opposite"] + t["na"]
    ax.barh(i, 100 * t["same"] / n, color=C_POS, height=0.7, lw=0)
    ax.barh(i, 100 * t["opposite"] / n, left=100 * t["same"] / n, color=C_NEG, height=0.7, lw=0)
    ax.barh(i, 100 * t["na"] / n, left=100 * (t["same"] + t["opposite"]) / n, color=C_NA, height=0.7, lw=0)
    ax.text(102, i, str(n), va="center", ha="left", fontsize=6)
ax.text(102, -1.05, "n", va="center", ha="left", fontsize=6)
ax.set_xlim(0, 100)
ax.set_ylim(len(rows) - 0.5, -1.5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([l for _, l in rows])
ax.set_xlabel("Colocalizations with metabolite signals (%)")
handles = [Rectangle((0, 0), 1, 1, color=c) for c in (C_POS, C_NEG, C_NA)]
ax.legend(handles, ["Same direction", "Opposite", "No sign"], loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3,
          frameon=False, handlelength=0.8, columnspacing=1.0)
panel_letter(fig, ax, "C", dx_mm=-34)

# (D) blood eQTLs of rs10774021 (eQTLGen); SLC6A13 itself has none
ax = mm_axes(fig, 128, 9, 40, 32)
style_axes(ax)
eq = sorted(eq, key=lambda r: -float(r["z_T_or_C_aligned"]))
for i, r in enumerate(eq):
    ax.barh(i, float(r["z_T_or_C_aligned"]), color=PAL["sage"] if r["gene"] != "SLC6A12" else PAL["dusty"], height=0.7, lw=0)
ax.set_yticks(range(len(eq)))
ax.set_yticklabels([gene(r["gene"]) if not r["gene"].startswith("RP11") else r["gene"] for r in eq])
ax.invert_yaxis()
ax.set_xlabel("Blood eQTL of rs10774021-T (z)")
ax.set_xlim(0, 27)
panel_letter(fig, ax, "D", dx_mm=-22)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")
print("fig1 written")
