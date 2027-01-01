"""Figure 1: NY-ESO-1 is expressed in testis germ cells but almost none of its molecules survive unique-read counting.
Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, HERE, RES, SITE  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.patches import FancyArrow, Patch, Rectangle  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

num = json.load(open(HERE / "numbers.json"))
hpa = num["hpa"]
C_NY, L_NY = PAL["magenta"], PAL["magenta_light"]
C_C2, L_C2 = PAL["blue"], PAL["blue_light"]
C_M4 = PAL["violet_mid"]
GENES = ["CTAG1A", "CTAG1B", "CTAG2", "MAGEA4"]
GCOL = {"CTAG1A": C_NY, "CTAG1B": C_NY, "CTAG2": C_C2, "MAGEA4": C_M4}
fig = new_figure(height_mm=100)


def log_ticks(ax, axis, ticks, labels):
    loc = FixedLocator(ticks)
    if axis == "x":
        ax.xaxis.set_major_locator(loc)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels(labels)
    else:
        ax.yaxis.set_major_locator(loc)
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_yticklabels(labels)


# ------------------------------------------------------------------ A: schematic
axA = mm_axes(fig, 4, 56, 62, 38)
axA.set_xlim(0, 100)
axA.set_ylim(0, 60)
axA.axis("off")
y0 = 18
axA.plot([2, 98], [y0, y0], color=INK, lw=0.6)
genes_pos = [("CTAG1A", 18, 1), ("CTAG1B", 50, -1), ("CTAG2", 82, -1)]
for name, x, strand in genes_pos:
    col = L_NY if name != "CTAG2" else L_C2
    axA.add_patch(Rectangle((x - 9, y0 - 3), 18, 6, color=col, lw=0, zorder=2))
    axA.add_artist(FancyArrow(x - 6 * strand, y0 - 6.5, 12 * strand, 0, width=0.25, head_width=2.2, head_length=2.5,
                              length_includes_head=True, color=INK, lw=0))
    axA.text(x, y0 - 10.5, gene(name), ha="center", va="top", fontsize=6.5)
# a NY-ESO-1 read: two equal hits
axA.add_patch(Rectangle((29, 44), 10, 3, color=C_NY, lw=0))
for x in (18, 50):
    axA.plot([34, x], [44, y0 + 3.5], color=C_NY, lw=0.6, ls=(0, (2, 1.5)))
axA.text(34, 49, "two equal hits: not counted", ha="center", va="bottom", fontsize=6)
# a CTAG2 read: one hit
axA.add_patch(Rectangle((77, 34), 10, 3, color=C_C2, lw=0))
axA.plot([82, 82], [34, y0 + 3.5], color=C_C2, lw=0.6)
axA.text(82, 39, "one hit: counted", ha="center", va="bottom", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=0, dy_mm=-1)

# ------------------------------------------------------------------ B: HPA single-cell, germ clusters
FLOOR = 0.05
axB = mm_axes(fig, 84, 62, 34, 30)
style_axes(axB)
for i, g in enumerate(GENES):
    v = hpa[f"{g}_germ_cluster_max_nCPM"]
    axB.barh(i, max(v, FLOOR), left=0, color=GCOL[g], height=0.6, lw=0)
axB.set_xscale("log")
axB.set_xlim(FLOOR, 400)
log_ticks(axB, "x", [0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
axB.set_yticks(range(len(GENES)))
axB.set_yticklabels([gene(g) for g in GENES])
axB.invert_yaxis()
axB.set_xlabel("HPA single cell, highest\ngerm-cell cluster (nCPM)")
panel_letter(fig, axB, "B", dx_mm=-14, dy_mm=1.5)

# ------------------------------------------------------------------ C: bulk testis
axC = mm_axes(fig, 136, 62, 33, 30)
style_axes(axC)
gt = num["gtex"]
series = [("HPA bulk", [hpa[f"{g}_hpa_bulk_testis_TPM"] for g in GENES], "o", True),
          ("GTEx, unique reads", [gt[g]["gene_median_TPM"] for g in GENES], "s", False),
          ("GTEx, transcript sum", [gt[g]["transcript_sum_TPM"] for g in GENES], "^", True)]
off = [-0.22, 0, 0.22]
for k, (lab, vals, mk, filled) in enumerate(series):
    for i, g in enumerate(GENES):
        axC.scatter(vals[i], i + off[k], marker=mk, s=12, facecolor=GCOL[g] if filled else "white",
                    edgecolor=GCOL[g], lw=0.7, zorder=3)
axC.set_xscale("log")
axC.set_xlim(0.02, 100)
log_ticks(axC, "x", [0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
axC.set_yticks(range(len(GENES)))
axC.set_yticklabels([gene(g) for g in GENES])
axC.invert_yaxis()
axC.set_ylim(len(GENES) - 0.5, -1.6)
axC.set_xlabel("Bulk testis RNA (TPM)")
for k, (lab, _, mk, filled) in enumerate(series):
    axC.scatter([], [], marker=mk, s=10, facecolor=PAL["ink2"] if filled else "white", edgecolor=PAL["ink2"], lw=0.7,
                label=lab)
axC.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.08), fontsize=5.5, ncol=1, handletextpad=0.2,
           labelspacing=0.15, borderaxespad=0)
panel_letter(fig, axC, "C", dx_mm=-14, dy_mm=1.5)

# ------------------------------------------------------------------ D: authors' alignments, molecules
al = num["alignments"]
axD = mm_axes(fig, 22, 11, 50, 34)
style_axes(axD)
rows = [("NY-ESO-1", al["NY-ESO-1"], C_NY, L_NY), ("CTAG2", al["CTAG2"], C_C2, L_C2),
        ("Shared segment", al["shared:CTAG2+NY-ESO-1"], PAL["ink2"], PAL["mid2"])]
for i, (lab, d, dark, light) in enumerate(rows):
    axD.barh(i, d["molecules"], color=light, height=0.6, lw=0)
    axD.barh(i, d["molecules_unique"], color=dark, height=0.6, lw=0)
axD.set_yticks(range(len(rows)))
axD.set_yticklabels(["NY-ESO-1", gene("CTAG2"), "Shared\nsegment"])
axD.invert_yaxis()
axD.set_xlim(0, 4000)
axD.set_xticks([0, 1000, 2000, 3000, 4000])
axD.set_xticklabels(["0", "1,000", "2,000", "3,000", "4,000"])
axD.set_xlabel("Molecules in six testis runs")
axD.legend(handles=[Patch(color=PAL["ink2"], label="unique alignment"), Patch(color=PAL["mid2"], label="multi-mapped")],
           loc="upper right", fontsize=6, bbox_to_anchor=(1.0, 1.04))
panel_letter(fig, axD, "D", dx_mm=-18, dy_mm=1.5)

# ------------------------------------------------------------------ E: per cell class
cells = num["cells"]
CL = ["spermatogonia", "spermatocytes", "round spermatids", "elongating spermatids", "somatic"]
LAB = ["Spermatogonia", "Spermatocytes", "Round spermatids", "Elongating spermatids", "Somatic cells"]
axE = mm_axes(fig, 116, 11, 52, 34)
style_axes(axE)
axE.grid(axis="x", color=PAL["light"], lw=0.4, zorder=0)
axE.set_axisbelow(True)
h = 0.26
for i, c in enumerate(CL):
    d = cells[c]
    axE.barh(i - h, d["NY-ESO-1_any_pct"], height=h, color=L_NY, lw=0)
    axE.barh(i, d["NY-ESO-1_unique_pct"], height=h, color=C_NY, lw=0)
    axE.barh(i + h, d["CTAG2_any_pct"], height=h, color=C_C2, lw=0)
axE.set_yticks(range(len(CL)))
axE.set_yticklabels(LAB)
axE.invert_yaxis()
axE.set_xlim(0, 100)
axE.set_xticks([0, 25, 50, 75, 100])
axE.set_xlabel("Cells with a molecule (%)")
axE.legend(handles=[Patch(color=L_NY, label="NY-ESO-1, all reads"), Patch(color=C_NY, label="NY-ESO-1, unique reads"),
                    Patch(color=C_C2, label=gene("CTAG2"))], loc="lower right", fontsize=6)
panel_letter(fig, axE, "E", dx_mm=-30, dy_mm=1.5)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
