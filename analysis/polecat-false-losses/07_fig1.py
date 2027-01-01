"""Figure 1 for polecat-false-losses: the European polecat assembly's TOGA loss calls against two contiguous Mustela
assemblies (domestic ferret and ermine). Reads results/ and numbers.json only; writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig1"
SITE = REPO / "site" / "assets" / "figures" / "polecat-false-losses" / "fig1.png"
num = json.load(open(HERE / "numbers.json"))
MU = pd.read_csv(RES / "mustelids.tsv", sep="\t")
C_POL, C_FER, C_ERM, C_OTH = PAL["magenta"], PAL["blue"], PAL["dusty"], PAL["mid"]

fig = new_figure(height_mm=112)

# ------------------------------------------------------------------ A: schematic of the comparison
axA = mm_axes(fig, 2, 60, 86, 44)
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
exons = [(0.5, 1.2), (1.9, 2.5), (3.3, 4.1), (4.9, 5.4), (6.2, 7.0)]
axA.text(0.2, 9.9, f"European polecat assembly (linked reads, contig N50 {num['polecat']['contig_n50_mb']:.1f} Mb)", ha="left", va="top")
axA.add_patch(Rectangle((0.2, 7.55), 7.2, 0.32, facecolor=PAL["magenta_light"], edgecolor="none"))
for k, (x0, x1) in enumerate(exons):
    if k >= 2:   # downstream of the deletion the reading frame is shifted
        axA.add_patch(Rectangle((x0, 7.25), x1 - x0, 0.92, facecolor="white", edgecolor=C_POL, lw=0.6))
    else:
        axA.add_patch(Rectangle((x0, 7.25), x1 - x0, 0.92, facecolor=C_POL, edgecolor="none"))
axA.plot([2.2], [8.55], marker="v", ms=3.2, color=INK)
axA.text(2.45, 8.55, "single-base deletion, frameshift", ha="left", va="center", fontsize=6)
axA.text(7.7, 7.71, "called lost", ha="left", va="center")
axA.text(0.2, 5.4, f"Domestic ferret assembly, same species (long reads, contig N50 {num['ferret']['contig_n50_mb']:.1f} Mb)", ha="left", va="top")
axA.add_patch(Rectangle((0.2, 3.35), 7.2, 0.32, facecolor=PAL["blue_light"], edgecolor="none"))
for x0, x1 in exons:
    axA.add_patch(Rectangle((x0, 3.05), x1 - x0, 0.92, facecolor=C_FER, edgecolor="none"))
axA.text(7.7, 3.51, "called intact", ha="left", va="center")
axA.text(0.2, 1.6, "A polecat loss that is intact in the ferret points to an assembly error", ha="left", va="top",
         fontsize=6)
panel_letter(fig, axA, "A", dx_mm=0)

# ------------------------------------------------------------------ B: loss calls of every mustelid assembly vs contig N50
axB = mm_axes(fig, 112, 66, 56, 40)
style_axes(axB)
col = {"HLmusPut1": C_POL, "HLmusFur2": C_FER, "HLmusErm1": C_ERM}
o = MU[~MU.assembly.isin(col)]
axB.scatter(o.n50, o.L, s=9, color=C_OTH, lw=0, zorder=2)
for a, c in col.items():
    x = MU[MU.assembly == a].iloc[0]
    axB.scatter([x.n50], [x.L], s=14, color=c, lw=0, zorder=3)
lab = {"HLmusPut1": ("European polecat", 0.75, 0), "HLmusFur2": ("Domestic ferret", 1.0, 260),
       "HLmusErm1": ("Ermine", 1.0, -230)}
for a, (t, fx, dy) in lab.items():
    x = MU[MU.assembly == a].iloc[0]
    axB.text(x.n50 * fx, x.L + dy, t, ha="right", va="center", fontsize=6)
axB.set_xscale("log")
axB.set_xlim(2e3, 2e8)
axB.set_xticks([1e4, 1e5, 1e6, 1e7, 1e8])
axB.set_xticklabels(["10 kb", "", "1 Mb", "", "100 Mb"])
axB.set_ylim(0, 3800)
axB.set_yticks([0, 1000, 2000, 3000])
axB.set_yticklabels(["0", "1,000", "2,000", "3,000"])
axB.set_xlabel("Contig N50")
axB.set_ylabel("TOGA loss calls")
panel_letter(fig, axB, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: share called intact by the other assembly
axC = mm_axes(fig, 36, 12, 48, 40)
style_axes(axC)
cc = num["concordance"]
rows = [("Polecat losses", "f_pct"), ("Polecat intact genes", "control_pct"), ("Their losses, in polecat", "r_pct")]
yy = np.arange(len(rows))[::-1]
h = 0.36
for y0, (lab_, key) in zip(yy, rows):
    for k, (pair, c, name) in enumerate([("HLmusPut1_vs_HLmusFur2", C_FER, "Ferret"), ("HLmusPut1_vs_HLmusErm1", C_ERM, "Ermine")]):
        v = cc[pair][key]
        yb = y0 + h / 2 - k * h
        axC.barh(yb, v, height=h, color=c, edgecolor="none", label=name if y0 == yy[0] else None)
        axC.text(v + 1.5, yb, f"{v:.1f}", va="center", fontsize=5.5)
axC.set_yticks(yy)
axC.set_yticklabels([r_[0] for r_ in rows])
axC.set_ylim(-0.6, len(rows) - 0.1)
axC.set_xlim(0, 115)
axC.set_xticks([0, 50, 100])
axC.set_xlabel("Called intact in other (%)")
axC.legend(loc="lower right", fontsize=5.5, handlelength=0.8, handletextpad=0.3, borderaxespad=0.0, frameon=False)
panel_letter(fig, axC, "C", dx_mm=-34)

# ------------------------------------------------------------------ D: three methods on the ferret assembly
axD = mm_axes(fig, 112, 12, 56, 40)
style_axes(axD)
al, rs = num["alignment"], num["refseq"]
meth = [("TOGA", cc["HLmusPut1_vs_HLmusFur2"]["f_pct"], cc["HLmusPut1_vs_HLmusFur2"]["control_pct"], None),
        ("Protein\nalignment", al["loss_intact_pct"], al["control_intact_pct"], None),
        ("RefSeq\nannotation", rs["HLmusPut1"]["L"]["intact_pct"], rs["HLmusPut1"]["I"]["intact_pct"],
         rs["HLmusFur2"]["L"]["intact_pct"])]
x = np.arange(len(meth))
axD.bar(x, [m[1] for m in meth], width=0.6, color=C_POL, edgecolor="none", zorder=2)
for k, m in enumerate(meth):
    axD.plot([k - 0.36, k + 0.36], [m[2]] * 2, color=INK, lw=0.9, zorder=3)
    if m[3] is not None:
        axD.plot([k - 0.36, k + 0.36], [m[3]] * 2, color=C_FER, lw=1.4, zorder=3)
    axD.text(k, m[1] / 2, f"{m[1]:.1f}", ha="center", va="center", fontsize=5.5, zorder=4)
axD.set_xticks(x)
axD.set_xticklabels([m[0] for m in meth], fontsize=5.5)
axD.set_ylim(0, 100)
axD.set_yticks([0, 50, 100])
axD.set_ylabel("Polecat losses intact in ferret (%)")
panel_letter(fig, axD, "D", dx_mm=-11)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
