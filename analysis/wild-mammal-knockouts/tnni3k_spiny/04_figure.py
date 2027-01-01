"""Gene order, frameshifts, coding segment recovery, and local stop codons."""
from pathlib import Path
import shutil
import sys

import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from figstyle import PAL, new_figure, mm_axes, gene, audit_text, save
from paths import REPO

R = HERE / "results"
loci = pd.read_table(R / "loci.tsv", index_col="label")
dna = pd.read_table(R / "nucleotide.tsv")
matrix = dna.pivot(index="label", columns="segment", values="recovered")
windows = pd.read_table(R / "windows.tsv")
order = ["Aco_cahirinus", "Aco_dimidiatus", "Aco_kempi", "Aco_minous", "Aco_percivali",
         "Aco_russatus", "Meriones_unguiculatus", "Meriones_psammophilus", "Psammomys_obesus",
         "Pachyuromys_duprasi", "Rhombomys_opimus", "Mus_musculus", "Rattus_norvegicus",
         "Mastomys_coucha", "Arvicanthis_niloticus"]
assert set(order) == set(loci.index[loci.group != "repeat assembly"])
height, width = 108, 171.9
fig = new_figure(height)


def text(x, y, label, **kw):
    fig.text(x/width, y/height, label, va="center", **kw)


def letter(x, y, s):
    text(x, y, s, fontsize=9, fontweight="bold")


def block(ax, x, y, w, h, color):
    ax.add_patch(Rectangle((x, y - h/2), w, h, lw=0, facecolor=PAL[color]))


def key(x, y, color, label):
    fig.add_artist(Rectangle((x/width, (y-1)/height), 2.7/width, 2/height,
                             lw=0, facecolor=PAL[color], transform=fig.transFigure))
    text(x+3.5, y, label, fontsize=6)


def ymm(y):
    """Figure height in mm of a row position in the panel axes (rows span 32 to 96 mm)."""
    return 32 + 64*(15.5 - y)/16


def bracket(top, bottom, label):
    """Group label and bracket to the left of the species names."""
    x = 7.0
    fig.add_artist(Line2D([x/width, x/width], [ymm(top)/height, ymm(bottom)/height],
                          lw=.5, color=PAL["ink"], transform=fig.transFigure))
    text(x - 2.2, (ymm(top) + ymm(bottom))/2, label, ha="center", rotation=90)


def axis(x, w, left, right):
    ax = mm_axes(fig, x, 32, w, 64)
    ax.set_xlim(left, right)
    ax.set_ylim(15.5, -.5)
    ax.set_yticks([])
    for side in ("top", "left", "right"):
        ax.spines[side].set_visible(False)
    return ax


# A. Orient the region in the direction of transcription.
letter(1, 103.5, "A")
key(26, 103.5, "sage", gene("Fpgt"))
key(38, 103.5, "blue", gene("Tnni3k"))
key(53, 103.5, "violet_mid", gene("Erich3"))
bracket(-.35, 5.35, "Spiny mice")
bracket(6.15, 10.85, "Gerbils")
bracket(11.65, 15.35, "Murines")
a = axis(26, 50, -120, 430)
a.set_xticks([-100, 0, 100, 200, 300, 400])
a.set_xlabel("Distance from start of alignment (kb)")
for xpos in (0, 200, 400):
    a.axvline(xpos, color=PAL["light"], lw=.45, zorder=-2)

# B. Show a separate count for each protein query.
letter(79, 103.5, "B")
b = axis(80, 26, 0, 2)
b.axis("off")
for x, label in [(0.5, "Mouse"), (1.5, "Human")]:
    b.text(x, -1.1, label, ha="center", va="center", fontsize=6)

# C. Each square represents a separate nucleotide search.
letter(109, 103.5, "C")
key(116, 103.5, "blue", "Match")
key(130, 103.5, "light", "No match")
c = axis(110, 60, .5, 25.5)
c.set_xticks([1, 5, 10, 15, 20, 25])
c.set_xlabel("Coding segment in mouse")
c.plot([11.55, 11.55, 17.45, 17.45], [-.5, -.86, -.86, -.5],
       color=PAL["ink2"], lw=.5, clip_on=False)
c.text(14.5, -1.05, "12–17", fontsize=6, va="bottom", ha="center")

for i, label in enumerate(order):
    r = loci.loc[label]
    y = i + .5*(i >= 6) + .5*(i >= 11)
    genus, species = r.species.split()
    a.text(-135, y, genus[0]+". "+species, ha="right", va="center", style="italic", fontsize=6)
    lo = r.FPGT_start if r.flanked else 0
    a.hlines(y, lo/1000, r.ERICH3_end/1000, lw=.55, color=PAL["mid"], zorder=-1)
    if r.flanked:
        block(a, lo/1000, y, (r.FPGT_end-lo+1)/1000, .64, "sage")
    block(a, 0, y, r.width/1000, .49, "blue" if r.flanked else "blue_light")
    block(a, r.ERICH3_start/1000, y, (r.ERICH3_end-r.ERICH3_start+1)/1000, .64, "violet_mid")
    for col, ref in enumerate(["mouse", "human"]):
        count = r[ref+"_shifts"]
        color = "faint" if not count else ("magenta_light" if count <= 3 else "mauve")
        value = str(count) if r[ref+"_span"] > .9 else "–"
        block(b, col+.035, y, .93, .86, "light" if value == "–" else color)
        b.text(col+.5, y, value, ha="center", va="center", fontsize=6)
    for j, found in matrix.loc[label].items():
        block(c, j-.445, y, .89, .8, "blue" if found else "light")

# D. Draw the stop and its immediate context in the corresponding mouse frame.
letter(1, 19.5, "D")
key(8, 19.5, "magenta_light", "Stop codon")
examples = [(50, "Aco_cahirinus", "Four spiny mice"), (471, "Aco_percivali", "A. percivali"),
            (555, "Aco_russatus", "A. russatus")]
for k, (split, label, desc) in enumerate(examples):
    group = windows[windows.split_residue == split].set_index("label")
    stop = group.loc[label, "stop"]
    x = 2 + k*57
    text(x, 14.9, f"Projected codon {split + stop}", fontsize=6.5)
    for y, name, row in [(10.2, "Mouse", "Mus_musculus"), (5.1, desc, label)]:
        text(x, y, name, fontsize=6, style="italic" if name.startswith("A.") else "normal")
        codons = group.loc[row, "triplets"].split()[stop-5:stop]
        for j, codon in enumerate(codons):
            center = x + 20 + j*7.2
            color = "magenta_light" if row == label and j == 4 else "faint"
            fig.add_artist(Rectangle(((center-3.4)/width, (y-2.1)/height), 6.8/width, 4.2/height,
                                     lw=0, facecolor=PAL[color], transform=fig.transFigure))
            text(center, y, codon, fontsize=6, ha="center")

# Label panel B at the height of the axis labels of panels A and C.
fig.canvas.draw()
label = a.xaxis.label.get_window_extent(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
fig.text(93/width, (label.y0 + label.y1)/2, "Frameshifts", ha="center", va="center")

audit_text(fig)
save(fig, str(HERE / "figures" / "fig1"))
