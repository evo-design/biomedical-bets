"""Figure 1: the canid CXCL11 stop, its spread across carnivores, the Dog10K check, and RNA from canine macrophages.

Reads only results/*.tsv and numbers.json. Writes figures/fig1.{pdf,png}.
"""
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle, FancyBboxPatch

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
STOP, KEEP, LOST, OFF = PAL["magenta"], PAL["blue"], PAL["light"], PAL["mid"]

fig = new_figure(height_mm=106)

# ------------------------------------------------------------------ A: gene and protein schematic
ax = mm_axes(fig, 6, 58, 98, 44)
ax.set_xlim(0, 100)
ax.set_ylim(0, 44)
ax.axis("off")
ex = pd.read_csv(RES / "cxcl11_exons_canfam4.tsv", sep="\t")
lens = (ex.end - ex.start + 1).tolist()            # coding lengths of the four exons (canid exon 3 carries the deletion)
scale = 0.17                                        # mm per base for exons; introns drawn at a fixed length
intr = 9.0
x, y0, h = 4.0, 30.0, 5.0
xs = []
for i, L in enumerate(lens):
    w = L * scale
    ax.add_patch(Rectangle((x, y0), w, h, fc=PAL["blue_light"], ec=INK, lw=0.5))
    ax.text(x + w / 2, y0 + h + 1.2, f"Exon {i + 1}", ha="center", va="bottom", fontsize=6)
    xs.append((x, w))
    if i < 3:
        ax.plot([x + w, x + w + intr], [y0 + h / 2] * 2, color=INK, lw=0.6)
    x += w + intr
# codon 41 lies 59 bases into exon 2's coding part (canFam4 coordinates)
c41_in_ex2 = N["dog10k"]["codon41_pos"] - int(ex.start[1])
xc = xs[1][0] + c41_in_ex2 * scale
ax.plot([xc, xc], [y0 - 0.6, y0 + h + 0.6], color=STOP, lw=1.6, solid_capstyle="butt")
ax.annotate("Stop at codon 41 (AAA to TAA)", xy=(xc, y0), xytext=(xc - 1, y0 - 6.5), ha="center", va="top", fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK, shrinkA=0, shrinkB=0.5))
# the 4-nt deletion sits after this cat exon-3 position in the canFam4 projection (per_exon column, e.g. "-4@q56")
LZ = pd.read_csv(RES / "lesions_by_assembly.tsv", sep="\t").set_index("label")
del4_q = int(re.search(r"e3:[^ ]*?-4@q(\d+)", LZ.loc["dog_canFam4", "per_exon"]).group(1))
xd = xs[2][0] + del4_q * scale
ax.plot([xd, xd], [y0 - 0.6, y0 + h + 0.6], color=STOP, lw=1.0, ls=(0, (1.2, 0.8)))
ax.annotate("4-nt deletion", xy=(xd, y0), xytext=(xd + 6, y0 - 6.5), ha="center", va="top", fontsize=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK, shrinkA=0, shrinkB=0.5))
# protein bar (human numbering)
P = N["protein"]
L = P["human_length"]
px0, pw, py, ph = 4.0, 88.0, 6.0, 4.0
u = pw / L
ax.add_patch(Rectangle((px0, py), P["signal_peptide"] * u, ph, fc=PAL["mid2"], ec=INK, lw=0.5))
ax.add_patch(Rectangle((px0 + P["signal_peptide"] * u, py), (40 - P["signal_peptide"]) * u, ph, fc=KEEP, ec=INK, lw=0.5))
ax.add_patch(Rectangle((px0 + 40 * u, py), (L - 40) * u, ph, fc="white", ec=INK, lw=0.5, hatch="//////"))
for c in P["mature_cysteines"]:
    xx = px0 + (c - 0.5) * u
    ax.plot([xx, xx], [py + ph, py + ph + 1.6], color=INK, lw=0.6)
    ax.text(xx, py + ph + 1.9, "C", ha="center", va="bottom", fontsize=5.5)
ax.text(px0 + P["signal_peptide"] * u / 2, py - 1.2, "Signal\npeptide", ha="center", va="top", fontsize=6)
ax.text(px0 + (P["signal_peptide"] + 40) / 2 * u, py - 1.2, f"Kept ({P['mature_residues_kept']})", ha="center", va="top", fontsize=6)
ax.text(px0 + (40 + L) / 2 * u, py - 1.2, f"Lost after the stop ({P['mature_residues_lost']} of {P['mature_length']} mature residues)",
        ha="center", va="top", fontsize=6)
ax.text(px0, py + ph + 6.2, "Protein (human numbering)", ha="left", va="bottom", fontsize=6)
ax.text(4.0, 42.5, f"{gene('CXCL11')} coding exons", ha="left", va="bottom", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-1.0, dy_mm=-1.0)

# ------------------------------------------------------------------ B: carriers by family
fam = ["Canidae", "Ursidae", "Mustelidae", "Phocidae", "Otariidae", "Odobenidae", "Procyonidae", "Ailuridae", "Mephitidae", "Felidae"]
common = {"Canidae": "Dogs, wolves, foxes", "Ursidae": "Bears", "Mustelidae": "Weasels, otters", "Phocidae": "True seals",
          "Otariidae": "Sea lions", "Odobenidae": "Walrus", "Procyonidae": "Raccoon", "Ailuridae": "Red panda",
          "Mephitidae": "Skunk", "Felidae": "Cat"}
bf = N["lesions"]["by_family"]
ax = mm_axes(fig, 141, 56, 28, 44)
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(len(fam) - 0.5, -1.2)
ax.axis("off")
for j, col in enumerate(["stop41", "exon3_del4"]):
    for i, f in enumerate(fam):
        n, k = bf[f]["species"], bf[f][col]
        frac = k / n
        fc = STOP if frac == 1 else (PAL["magenta_light"] if frac > 0 else PAL["faint"])
        ax.add_patch(FancyBboxPatch((j - 0.42, i - 0.38), 0.84, 0.76, boxstyle="round,pad=0,rounding_size=0.12",
                                    fc=fc, ec="none"))
        ax.text(j, i, f"{k}/{n}", ha="center", va="center", fontsize=6)
ax.text(0, -0.75, "Stop at\ncodon 41", ha="center", va="bottom", fontsize=6)
ax.text(1, -0.75, "Exon-3\ndeletion", ha="center", va="bottom", fontsize=6)
for i, f in enumerate(fam):
    ax.text(-0.6, i, f"{common[f]} ({f})", ha="right", va="center", fontsize=6)
ax.plot([-3.5, 1.45], [0.5, 0.5], color=PAL["mid"], lw=0.5, clip_on=False)
ax.plot([-3.5, 1.45], [8.5, 8.5], color=PAL["mid"], lw=0.5, clip_on=False)
panel_letter(fig, ax, "B", dx_mm=-35.0, dy_mm=-1.0)

# ------------------------------------------------------------------ C: Dog10K records across the gene
G = pd.read_csv(RES / "dog10k_gene_records.tsv", sep="\t")
ax = mm_axes(fig, 14, 13, 44, 33)
style_axes(ax)
x0 = int(ex.start[0])
kb = lambda p: (p - x0) / 1000.0  # noqa: E731
for _, e in ex.iterrows():
    ax.add_patch(Rectangle((kb(e.start), 1.2e-5), (e.end - e.start + 1) / 1000, 0.6e-5, fc=PAL["blue_light"], ec=INK, lw=0.4,
                           clip_on=False))
c41 = N["dog10k"]["codon41_pos"]
w = N["dog10k"]["window_bp"]
ax.axvspan(kb(c41 - w), kb(c41 + 2 + w), color=PAL["magenta_light"], lw=0, zorder=0)
snp = G[G.type == "snp"]
ind = G[G.type == "indel"]
ax.scatter(kb(snp.pos), snp.max_alt_af, s=5, color=PAL["ink2"], lw=0, zorder=3, label="SNP")
ax.scatter(kb(ind.pos), ind.max_alt_af, s=6, marker="^", color=PAL["mid"], lw=0, zorder=3, label="Indel")
st = N["dog10k"]["start_pos"]
sp = G[(G.pos >= st) & (G.pos <= st + 2)]
ax.scatter(kb(sp.pos), sp.max_alt_af, s=12, facecolor="none", edgecolor=KEEP, lw=0.8, zorder=4)
ax.set_yscale("log")
ax.set_ylim(1e-5, 1.5)
ax.set_xlim(kb(G.pos.min()) - 0.05, kb(G.pos.max()) + 0.05)
ax.set_xlabel("Position from start codon (kb)")
ax.set_ylabel("Alternate allele frequency")
ax.legend(loc="upper right", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0, ncol=2, columnspacing=0.6)
panel_letter(fig, ax, "C", dx_mm=-12.0)

# ------------------------------------------------------------------ D: RNA expression
Rn = N["rna"]
ax = mm_axes(fig, 76, 13, 28, 33)
style_axes(ax)
vals = [Rn["cxcl10_m0_per_million"], Rn["cxcl10_m1_per_million"], Rn["cxcl11_m0"] / Rn["m0_reads"] * 1e6,
        Rn["cxcl11_m1_per_million"]]
pos = [0, 1, 2.6, 3.6]
cols = [PAL["blue_light"], KEEP, PAL["blue_light"], KEEP]
floor = 0.3
for p_, v, c in zip(pos, vals, cols):
    if v > 0:
        ax.bar(p_, v - floor, bottom=floor, width=0.8, color=c, ec=INK, lw=0.4)
    else:
        ax.text(p_, floor * 1.25, "0", ha="center", va="bottom", fontsize=6)
ax.set_yscale("log")
ax.set_ylim(floor, 3000)
ax.set_xticks(pos)
ax.set_xticklabels(["M0", "M1", "M0", "M1"])
ax.set_xlim(-0.7, 4.3)
ax.text(0.5, 1500, gene("CXCL10"), ha="center", va="center", fontsize=6)
ax.text(3.1, 1500, gene("CXCL11"), ha="center", va="center", fontsize=6)
ax.set_ylabel("Exon reads per million reads")
panel_letter(fig, ax, "D", dx_mm=-12.0)

# ------------------------------------------------------------------ E: fate of reads crossing codon 41
ax = mm_axes(fig, 132, 13, 30, 33)
style_axes(ax)
segs = [(Rn["readthrough_reads"], STOP, "Unspliced, stop kept"),
        (Rn["outframe_or_outside_reads"], OFF, "Stop spliced out,\nframe lost"),
        (Rn["inframe_reads_own_haplotype"], KEEP, "Stop spliced out,\nframe kept")]
if Rn["inframe_reads_unassigned"]:
    segs.append((Rn["inframe_reads_unassigned"], PAL["mid2"], "Stop spliced out,\nexon 3 not read"))
for i, (n, c, lab) in enumerate(segs):
    ax.barh(i, n, height=0.62, color=c, ec=INK, lw=0.4)
    ax.text(n + 8, i, f"{n}", ha="left", va="center", fontsize=6)
ax.set_yticks(range(len(segs)))
ax.set_yticklabels([s_[2] for s_ in segs])
ax.set_ylim(len(segs) - 0.4, -0.6)
ax.set_xlim(0, 450)
ax.set_xticks([0, 200, 400])
ax.set_xlabel("Reads crossing codon 41")
panel_letter(fig, ax, "E", dx_mm=-27.0)

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
