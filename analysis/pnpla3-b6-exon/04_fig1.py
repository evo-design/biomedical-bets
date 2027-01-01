#!/usr/bin/env python3
"""Figure 1: the Pnpla3 last-exon deletion, the proteins it leaves, and which mouse genomes and strains carry it.

Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
D = json.load(open(RES / "deletion.json"))
DEL, KEEP, TAIL, HELIX, GREY = PAL["magenta"], PAL["blue"], PAL["blue"], PAL["sage"], PAL["mid"]

fig = new_figure(height_mm=114)

# ------------------------------------------------------------------ A: the 3' end of the gene in 129S1 and C57BL/6J
ax = mm_axes(fig, 4, 62, 104, 48)
ax.set_xlim(0, 104)
ax.set_ylim(0, 48)
ax.axis("off")
ax.text(2, 46, f"{gene('Pnpla3')} 3′ end (not to scale)", ha="left", va="top", fontsize=7)


def exon(x, y, w, h=4.0, fc=PAL["blue_light"]):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=INK, lw=0.5))


# 129S1 track
y1 = 30
ax.text(2, y1 + 9.0, f"129S1/SvImJ and {N['long_form_strains'] - 1} other strains", ha="left", va="bottom", fontsize=6)
exon(4, y1, 16)
ax.text(12, y1 - 1.2, "Exon 8", ha="center", va="top", fontsize=6)
x9 = 56
ax.plot([20, x9], [y1 + 2, y1 + 2], color=INK, lw=0.6)
exon(x9, y1, 14, fc=PAL["blue"])                 # coding part of exon 9
exon(x9 + 14, y1 + 0.8, 10, h=2.4)                # untranslated part
ax.text(x9 + 7, y1 - 1.2, "Exon 9", ha="center", va="top", fontsize=6)
# deleted segment: last 23 intronic bases (with the AG) and the first 81 of 91 coding bases
xs, xe = x9 - 4.5, x9 + 14 * N["deletion_coding_bp"] / N["exon9_coding_bp"]
ax.add_patch(Rectangle((xs, y1 - 0.6), xe - xs, 5.2, fc="none", ec=DEL, lw=1.0, ls=(0, (2, 1))))
ax.annotate("", xy=(xs, y1 + 6.0), xytext=(xe, y1 + 6.0),
            arrowprops=dict(arrowstyle="<->", color=DEL, lw=0.6, shrinkA=0, shrinkB=0))
ax.text((xs + xe) / 2, y1 + 6.6, f"{N['deletion_bp']}-bp deletion", ha="center", va="bottom", fontsize=6)
# the AG acceptor is the last two intronic bases, inside the deleted segment just before exon 9
ax.text(x9 - 0.4, y1 + 1.6, "AG", ha="right", va="top", fontsize=5.5)
ax.text(83, y1 + 2, f"{N['long_protein_aa']} aa", ha="left", va="center", fontsize=6)
# splice lines exon 8 -> exon 9
ax.plot([20, 38, x9], [y1 + 4, y1 + 7.0, y1 + 4], color=INK, lw=0.4)

# C57BL/6J track
y2 = 10
ax.text(2, y2 + 6.6, f"C57BL/6J and {N['genomes_deleted'] - 1} other genomes", ha="left", va="bottom", fontsize=6)
exon(4, y2, 16)
ax.add_patch(Rectangle((20, y2), 1.2, 4.0, fc=PAL["blue"], ec=INK, lw=0.5))
ax.text(21.6, y2 + 2, "*", ha="left", va="center", fontsize=7)
ax.plot([22.8, x9 - 4.5], [y2 + 2, y2 + 2], color=INK, lw=0.6)
ax.plot([x9 - 4.5, x9 + 14 * N["deletion_coding_bp"] / N["exon9_coding_bp"]], [y2 + 2, y2 + 2],
        color=DEL, lw=0.8, ls=(0, (1.5, 1)))
xr = x9 + 14 * N["deletion_coding_bp"] / N["exon9_coding_bp"]
exon(xr, y2 + 0.8, 14 * (1 - N["deletion_coding_bp"] / N["exon9_coding_bp"]) + 10, h=2.4)
ax.text(12, y2 - 1.2, "Exon 8", ha="center", va="top", fontsize=6)
ax.text(22, y2 - 1.2, f"reads {N['b6_intron_bases_read']} intron base,\nthen TAA stop", ha="left", va="top",
        fontsize=5.5, linespacing=1.0)
ax.text((x9 - 4.5 + xr) / 2, y2 - 1.2, "no acceptor", ha="center", va="top", fontsize=5.5)
ax.text(83, y2 + 2, f"{N['b6_protein_aa']} aa", ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-3.5)

# ------------------------------------------------------------------ B: proteins
ax = mm_axes(fig, 122, 66, 46, 36)
ax.set_xlim(0, 500)
ax.set_ylim(-0.05, 4.4)
for s in ("left", "right", "top"):
    ax.spines[s].set_visible(False)
ax.set_yticks([])
rows = [("Human", N["human_aa"]), ("Rat", N["rat_aa"]), ("Mouse, long form", N["long_protein_aa"]),
        ("Mouse, C57BL/6J", N["b6_protein_aa"])]
ys = [3.4, 2.4, 1.4, 0.4]
h = 0.42
for (lab, L), y in zip(rows, ys):
    ax.add_patch(Rectangle((0, y - h / 2), L, h, fc=PAL["light"], ec=INK, lw=0.5))
    ax.text(-8, y, lab, ha="right", va="center", fontsize=6)
    ax.text(L + 6, y, f"{L}", ha="left", va="center", fontsize=6)
# human lipid-droplet-targeting helices (cited) and the human residues after the one aligned with mouse 384; the
# mouse tail resembles part of this region only weakly, and where it lands depends on alignment settings, so only
# the robust junction (mouse 384 / human 406) is connected
ax.add_patch(Rectangle((345 - 1, ys[0] - h / 2), 402 - 345 + 1, h, fc=HELIX, ec=INK, lw=0.5))  # residues 345-402
ax.add_patch(Rectangle((N["human_after_384_first"] - 1, ys[0] - h / 2), N["human_aa"] - N["human_after_384_first"] + 1, h,
                       fc=TAIL, ec=INK, lw=0.5, alpha=0.55))
ax.add_patch(Rectangle((N["rat_tail_first"] - 1, ys[1] - h / 2), N["tail_aa"], h, fc=TAIL, ec=INK, lw=0.5))
ax.add_patch(Rectangle((N["tail_first"] - 1, ys[2] - h / 2), N["tail_aa"], h, fc=TAIL, ec=INK, lw=0.5))
ax.plot([N["tail_first"] - 1, N["human_after_384_first"] - 1], [ys[2] + h / 2, ys[0] - h / 2], color=INK, lw=0.3,
        ls=":")
ax.text(400, ys[0] + 0.32, "Lipid-droplet helices", ha="right", va="bottom", fontsize=5.5)
ax.text(444, ys[0] + 0.75, f"After residue {N['human_pos_of_mouse_384']}", ha="center", va="bottom", fontsize=5.5)
ax.plot([373, 373], [ys[0] + h / 2, ys[0] + 0.32], color=INK, lw=0.3)
ax.plot([444, 444], [ys[0] + h / 2, ys[0] + 0.75], color=INK, lw=0.3)
ax.set_xticks([0, 100, 200, 300, 400])
ax.set_xlabel("Residue")
panel_letter(fig, ax, "B", dx_mm=-26.0, dy_mm=2.0)

# ------------------------------------------------------------------ C: 19 mouse genomes and rat
calls = list(csv.DictReader(open(RES / "strain_calls.tsv"), delimiter="\t"))
order = [c for c in calls if c["call"] == "deleted"] + [c for c in calls if c["call"] == "present"]
ax = mm_axes(fig, 4, 1, 104, 54)
ax.set_xlim(0, 104)
ax.set_ylim(0, 54)
ax.axis("off")
top = 50.5
step = 2.38
ax.text(27, top + 2.2, "Segment", ha="center", va="bottom", fontsize=6)
ax.text(37, top + 2.2, "Identity", ha="center", va="bottom", fontsize=6)
ax.text(45, top + 2.2, "Residues after the junction codon", ha="left", va="bottom", fontsize=6)
for i, c in enumerate(order):
    y = top - i * step
    ax.text(23, y, c["label"].replace(" (SPRET/EiJ)", "").replace(" (CAROLI/EiJ)", "").replace(" (PAHARI/EiJ)", ""),
            ha="right", va="center", fontsize=6, style="italic" if c["group"] == "other Mus" else "normal")
    col = DEL if c["call"] == "deleted" else KEEP
    ax.add_patch(Rectangle((25.4, y - 0.85), 3.2, 1.7, fc=col, ec="none"))
    if c["call"] == "present":
        ax.text(37, y, f"{float(c['segment_identity_pct']):.0f}%", ha="center", va="center", fontsize=6)
        for k, aa in enumerate(c["exon_peptide"]):          # one residue per fixed column
            ax.text(45.6 + k * 1.75, y, aa, ha="center", va="center", fontsize=6)
    else:
        ax.text(37, y, "–", ha="center", va="center", fontsize=6)
        ax.text(45, y, "absent", ha="left", va="center", fontsize=6)
    if i == len([c for c in calls if c["call"] == "deleted"]) - 1:
        ax.plot([1, 103], [y - step / 2, y - step / 2], color=PAL["mid"], lw=0.4)
panel_letter(fig, ax, "C", dx_mm=-1.0, dy_mm=-1.0)

# ------------------------------------------------------------------ D: Mouse Genomes Project strains
mgp = list(csv.DictReader(open(RES / "mgp_genotypes.tsv"), delimiter="\t"))
fix = {"129S5SvEvBrd": "129S5/SvEvBrd", "B10\u00a3RIII": "B10.RIII", "BTBR_T+_Itpr3tf_J": "BTBR T+ Itpr3tf/J",
       "NZB_B1NJ": "NZB/BlNJ"}


def nm(s):
    return fix.get(s, s.replace("_", "/", 1))


dl = sorted((nm(m["strain"]) for m in mgp if m["state"].startswith("C57BL/6J")), key=str.lower)
pr = sorted((nm(m["strain"]) for m in mgp if m["state"] == "segment present"), key=str.lower)
ax = mm_axes(fig, 113, 1, 58, 54)
ax.set_xlim(0, 58)
ax.set_ylim(0, 54)
ax.axis("off")
top = 49.0
st = 2.38
ax.add_patch(Rectangle((0.5, top + 1.8), 2.4, 1.5, fc=DEL, ec="none"))
ax.text(3.6, top + 2.5, f"Deleted ({len(dl)})", ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((20.5, top + 1.8), 2.4, 1.5, fc=KEEP, ec="none"))
ax.text(23.6, top + 2.5, f"Segment present ({len(pr)})", ha="left", va="center", fontsize=6)
for i, s in enumerate(dl):
    ax.text(0.5, top - i * st, s, ha="left", va="center", fontsize=6)
half = (len(pr) + 1) // 2
for i, s in enumerate(pr):
    x = 20.5 if i < half else 39.5
    ax.text(x, top - (i % half) * st, s, ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-3.0, dy_mm=-1.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
site = REPO / "site" / "assets" / "figures" / "pnpla3-b6-exon"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", site / "fig1.png")
