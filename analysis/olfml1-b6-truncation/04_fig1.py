#!/usr/bin/env python3
"""Figure 1: the Olfml1 last-exon frameshift, the proteins it leaves, which genomes and strains carry it, and how
four C57BL/6J coding lesions are annotated.

Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

from matplotlib.patches import Polygon, Rectangle

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
O = json.load(open(RES / "olfml1.json"))
R = json.load(open(RES / "records.json"))
FS, KEEP, DOM, SIG = PAL["magenta"], PAL["blue"], PAL["sage"], PAL["mid"]

fig = new_figure(height_mm=128)


def boxes(ax, x, y, w, h, fc, ec=INK, lw=0.5):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw))


# ------------------------------------------------------------------ A: gene model and the T run
ax = mm_axes(fig, 4, 78, 106, 47)
ax.set_xlim(0, 106)
ax.set_ylim(0, 47)
ax.axis("off")
ax.text(2, 46, f"{gene('Olfml1')} coding exons (exons 1 and 2 not to scale)", ha="left", va="top", fontsize=7)
up = sum(O["b6_coding_block_len"][:2])                # coding bases in exons 1 and 2
long_last = N["long_cds_nt"] - up                     # last-exon coding bases of the 402-residue frame (with stop)
b6_last = 3 * (N["b6_protein_aa"] + 1) - up           # last-exon coding bases of the C57BL/6J frame (with stop)
ins = N["insertion_cds_pos"] - up - 1                 # offset of the extra T in the last exon
x3, w3 = 36.0, 56.0
sc = w3 / long_last


def track(y, label, frame_len, n_aa, extra):
    ax.text(2, y + 6.0, label, ha="left", va="bottom", fontsize=6)
    boxes(ax, 4, y, 7, 4.0, PAL["blue_light"])
    boxes(ax, 18, y, 10, 4.0, PAL["blue_light"])
    ax.plot([11, 18], [y + 2, y + 2], color=INK, lw=0.6)
    ax.plot([28, x3], [y + 2, y + 2], color=INK, lw=0.6)
    boxes(ax, x3, y, frame_len * sc, 4.0, PAL["blue_light"])
    boxes(ax, x3 + frame_len * sc, y + 0.8, x3 + w3 + 6 - (x3 + frame_len * sc), 2.4, PAL["faint"])
    ax.text(x3 + frame_len * sc + 0.4, y + 4.4, "*", ha="left", va="bottom", fontsize=7)
    ax.text(x3 + w3 + 7.5, y + 2, f"{n_aa} aa", ha="left", va="center", fontsize=6)
    for xx, t in ((7.5, "1"), (23, "2"), (x3 + 3, "3")):
        ax.text(xx, y - 1.0, f"Exon {t}" if t != "3" else "Exon 3 (last)", ha="center" if t != "3" else "left",
                va="top", fontsize=5.5)
    if extra:
        xi = x3 + ins * sc
        ax.add_patch(Polygon([(xi - 1.1, y + 6.4), (xi + 1.1, y + 6.4), (xi, y + 4.3)], closed=True, fc=FS, ec="none"))
        ax.text(xi - 1.6, y + 6.6, f"+T, codon {N['insertion_codon']}", ha="right", va="bottom", fontsize=6)


track(31, f"129S1/SvImJ and {N['genomes_intact'] - 1} other genomes", long_last, N["long_protein_aa"], False)
track(16, f"C57BL/6J and {N['genomes_mm_frameshift'] - 1} other genomes", b6_last, N["b6_protein_aa"], True)

# sequence at the site, one letter per fixed column
ctx = O["frameshift"]["context_b6"]
k = ctx.index("T" * N["t_run_b6"])
left, right = ctx[k - 11:k], ctx[k + N["t_run_b6"]: k + N["t_run_b6"] + 11]
step = 1.55
x0 = 22.0
for y, lab, run in ((7.0, "129S1/SvImJ", N["t_run_long"]), (2.0, "C57BL/6J", N["t_run_b6"])):
    ax.text(x0 - 1.5, y, lab, ha="right", va="center", fontsize=6)
    s = left + "T" * run + ("-" if run < N["t_run_b6"] else "") + right
    for i, ch in enumerate(s):
        ax.text(x0 + i * step, y, ch, ha="center", va="center", fontsize=6)
    if run == N["t_run_b6"]:
        xi = x0 + (len(left) + run - 1) * step
        ax.add_patch(Rectangle((xi - 0.75, y - 1.6), 1.5, 3.2, fc=PAL["magenta_light"], ec=FS, lw=0.5, zorder=0))
ax.text(x0 + (len(left) + 3) * step, 10.6, f"T run ({N['t_run_long']} vs {N['t_run_b6']})", ha="center",
        va="bottom", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-3.5)

# ------------------------------------------------------------------ B: proteins
ax = mm_axes(fig, 132, 91, 37, 30)
ax.set_xlim(0, 430)
ax.set_ylim(-0.1, 4.6)
for s in ("left", "right", "top"):
    ax.spines[s].set_visible(False)
ax.set_yticks([])
rows = [("Human", N["human_aa"]), ("Rat", N["rat_aa"]), ("129S1/SvImJ", N["long_protein_aa"]),
        ("C57BL/6J", N["b6_protein_aa"])]
ys = [3.4, 2.4, 1.4, 0.4]
h = 0.44
for (lab, L), y in zip(rows, ys):
    boxes(ax, 0, y - h / 2, L, h, PAL["light"])
    boxes(ax, 0, y - h / 2, N["signal_last"], h, SIG)
    dl = min(L, N["domain_last"]) if L > N["domain_last"] else N["shared_aa"]
    boxes(ax, N["domain_first"] - 1, y - h / 2, dl - N["domain_first"] + 1, h, DOM)
    ax.text(-10, y, lab, ha="right", va="center", fontsize=6)
    ax.text(L + 8, y, f"{L}", ha="left", va="center", fontsize=6)
boxes(ax, N["shared_aa"], ys[3] - h / 2, N["novel_aa"], h, FS)
ax.plot([N["domain_last"], N["domain_last"]], [ys[2] - h / 2, ys[3] + h / 2], color=INK, lw=0.3, ls=":")
ax.plot([N["shared_aa"], N["shared_aa"]], [ys[2] - h / 2, ys[3] + h / 2], color=INK, lw=0.3, ls=":")
ax.text((N["domain_first"] + N["domain_last"]) / 2, ys[0] + 0.38, "Olfactomedin-like domain", ha="center",
        va="bottom", fontsize=5.5)
ax.set_xticks([0, 100, 200, 300, 400])
ax.set_xlabel("Residue")
panel_letter(fig, ax, "B", dx_mm=-22.0, dy_mm=2.0)
# legend for B
lg = mm_axes(fig, 112, 77.0, 58, 3.5)
lg.set_xlim(0, 58)
lg.set_ylim(0, 3.5)
lg.axis("off")
for xx, col, t in ((0, SIG, "Signal peptide"), (19, DOM, "Domain"), (32, FS, "Frameshifted residues")):
    lg.add_patch(Rectangle((xx, 1.0), 2.4, 1.5, fc=col, ec=INK, lw=0.4))
    lg.text(xx + 3.2, 1.75, t, ha="left", va="center", fontsize=5.5)

# ------------------------------------------------------------------ C: 20 genomes
calls = list(csv.DictReader(open(RES / "strain_calls.tsv"), delimiter="\t"))
order = [c for c in calls if c["b6_frameshift"] == "yes"] + [c for c in calls if c["b6_frameshift"] == "no"]
ax = mm_axes(fig, 4, 24, 62, 50)
ax.set_xlim(0, 62)
ax.set_ylim(0, 50)
ax.axis("off")
top = 46.0
st = 2.2
ax.text(31, top + 2.0, "Extra T", ha="center", va="bottom", fontsize=6)
ax.text(42, top + 2.0, "T run", ha="center", va="bottom", fontsize=6)
ax.text(54, top + 2.0, "Protein (aa)", ha="center", va="bottom", fontsize=6)
nfs = sum(1 for c in calls if c["b6_frameshift"] == "yes")
for i, c in enumerate(order):
    y = top - i * st
    lab = c["label"].split(" (")[0]
    ax.text(26, y, lab, ha="right", va="center", fontsize=6, style="italic" if c["group"] == "other Mus" else "normal")
    ax.add_patch(Rectangle((29.4, y - 0.8), 3.2, 1.6, fc=FS if c["b6_frameshift"] == "yes" else KEEP, ec="none"))
    ax.text(42, y, c["t_run"] if c["t_run"] != "None" else "–", ha="center", va="center", fontsize=6)
    ax.text(54, y, c["protein_len"], ha="center", va="center", fontsize=6)
    if i == nfs - 1:
        ax.plot([1, 61], [y - st / 2, y - st / 2], color=PAL["mid"], lw=0.4)
panel_letter(fig, ax, "C", dx_mm=-1.0, dy_mm=-1.5)

# ------------------------------------------------------------------ D: Mouse Genomes Project strains
mgp = list(csv.DictReader(open(RES / "mgp_genotypes.tsv"), delimiter="\t"))
fix = {"129S5SvEvBrd": "129S5/SvEvBrd", "B10\u00a3RIII": "B10.RIII", "BTBR_T+_Itpr3tf_J": "BTBR T+ Itpr3tf/J",
       "NZB_B1NJ": "NZB/BlNJ"}


def nm(s):
    return fix.get(s, s.replace("_", "/", 1))


b6l = sorted((nm(m["strain"]) for m in mgp if m["Olfml1"] == "B6-like"), key=str.lower)
intact = sorted((nm(m["strain"]) for m in mgp if m["Olfml1"].startswith("intact")), key=str.lower)
assert len(b6l) == N["mgp_olfml1_b6like"] and len(intact) == N["mgp_olfml1_intact"]
ax = mm_axes(fig, 72, 24, 99, 50)
ax.set_xlim(0, 99)
ax.set_ylim(0, 50)
ax.axis("off")
top = 43.0
st = 2.2
ax.text(0.5, 48.6, f"Mouse Genomes Project, {N['mgp_strains']} strains", ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((0.5, top + 1.9), 2.4, 1.5, fc=FS, ec="none"))
ax.text(3.6, top + 2.65, f"Extra T, like C57BL/6J ({len(b6l)})", ha="left", va="center", fontsize=6)
ax.add_patch(Rectangle((40.5, top + 1.9), 2.4, 1.5, fc=KEEP, ec="none"))
ax.text(43.6, top + 2.65, f"No extra T ({len(intact)})", ha="left", va="center", fontsize=6)
per = 18
for i, s in enumerate(b6l):
    ax.text(0.5 + (i // per) * 19.5, top - (i % per) * st, s, ha="left", va="center", fontsize=6)
per2 = 18
for i, s in enumerate(intact):
    ax.text(40.5 + (i // per2) * 19.5, top - (i % per2) * st, s, ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "D", dx_mm=-3.0, dy_mm=-1.5)

# ------------------------------------------------------------------ E: four C57BL/6J coding lesions
ax = mm_axes(fig, 4, 1, 167, 19)
ax.set_xlim(0, 167)
ax.set_ylim(0, 19)
ax.axis("off")
cols = [1, 13, 46, 100, 125]
heads = ["Gene", "C57BL/6J lesion", "Effect in C57BL/6J", "Strains like C57BL/6J", "Flagged as defective in"]
yh = 17.0
for x, t in zip(cols, heads):
    ax.text(x, yh, t, ha="left", va="center", fontsize=6)
ax.plot([0.5, 166.5], [yh - 1.6, yh - 1.6], color=PAL["mid"], lw=0.4)
rf = R["refseq"]


def flagged(g):
    """Resources that mark the C57BL/6J lesion of gene g, read from results/records.json."""
    f = []
    if rf[g]["frameshift_note"]:
        f.append("RefSeq note")
    elif rf[g]["polymorphic_pseudogene_attribute"]:
        f.append("RefSeq attribute")
    if R["mgi_type"][g] == "polymorphic pseudogene":
        f.append("MGI")
    if R["ensembl"][g]["biotype"] == "protein_coding_LoF":
        f.append("Ensembl")
    return "none" if not f else "RefSeq attribute only" if f == ["RefSeq attribute"] else ", ".join(f)


def effect(g):
    return "frameshift" if R["mgp_sites"][g][0]["indel_len"] % 3 else "in frame"


lines = [
    ("Olfml1", f"{N['t_run_b6'] - N['t_run_long']}-nt insertion, last coding exon",
     f"{N['b6_protein_aa']} of {N['long_protein_aa']} residues", N["mgp_olfml1_b6like"], flagged("Olfml1")),
    ("Acbd4", f"{N['acbd4_del_bp']}-nt deletion",
     f"{N['acbd4_skipped_exon_nt']}-nt exon skip restores frame, {N['acbd4_b6_aa']} of {N['acbd4_fvb_aa']} residues",
     N["mgp_acbd4_b6like"], flagged("Acbd4")),
    ("Hyi", f"{N['hyi_del_bp']}-nt deletion", effect("Hyi"), N["mgp_hyi_b6like"], flagged("Hyi")),
    ("Abhd1", f"{N['abhd1_ins_bp']}-nt insertion", effect("Abhd1"), N["mgp_abhd1_b6like"], flagged("Abhd1")),
]
for i, (g, les, eff, n, flag) in enumerate(lines):
    y = yh - 4.0 - i * 3.6
    ax.text(cols[0], y, gene(g), ha="left", va="center", fontsize=6)
    ax.text(cols[1], y, les, ha="left", va="center", fontsize=6)
    ax.text(cols[2], y, eff, ha="left", va="center", fontsize=6)
    ax.text(cols[3], y, f"{n} of {N['mgp_strains']}", ha="left", va="center", fontsize=6)
    ax.text(cols[4], y, flag, ha="left", va="center", fontsize=6)
panel_letter(fig, ax, "E", dx_mm=-1.0, dy_mm=-1.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
site = REPO / "site" / "assets" / "figures" / "olfml1-b6-truncation"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(HERE / "figures" / "fig1.png", site / "fig1.png")
