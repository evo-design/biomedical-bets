"""Figure 2 for polecat-false-losses: the single-base deletion excess, the family-relative loss flag across all TOGA
assemblies, and the polecat's place in GISMO's input. Reads results/ and numbers.json only; writes figures/fig2.{pdf,png}
and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import NullLocator

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "figures" / "fig2"
SITE = REPO / "site" / "assets" / "figures" / "polecat-false-losses" / "fig2.png"
num = json.load(open(HERE / "numbers.json"))
A = pd.read_csv(RES / "assemblies.tsv", sep="\t")
M = pd.read_csv(RES / "mutation_types.tsv", sep="\t").set_index("assembly")
F = pd.read_csv(RES / "flag_list.tsv", sep="\t")
C_POL, C_FER, C_ERM, C_OTH = PAL["magenta"], PAL["blue"], PAL["dusty"], PAL["mid"]

fig = new_figure(height_mm=62)

# ------------------------------------------------------------------ A: inactivating-mutation types in three Mustela
axA = mm_axes(fig, 24, 12, 30, 44)
style_axes(axA)
types = [("FS_DEL_1bp", "1-bp deletion"), ("FS_DEL_2bp", "2-bp deletion"), ("FS_INS", "Insertion"), ("STOP", "Stop"),
         ("SSM", "Splice site")]
asm = [("HLmusPut1", C_POL, "European polecat"), ("HLmusFur2", C_FER, "Domestic ferret"), ("HLmusErm1", C_ERM, "Ermine")]
yy = np.arange(len(types))[::-1]
hh = 0.27
for j, (a, c, name) in enumerate(asm):
    axA.barh(yy + (1 - j) * hh, [M.at[a, t] / 1e3 for t, _ in types], height=hh, color=c, edgecolor="none", label=name)
axA.set_yticks(yy)
axA.set_yticklabels([t[1] for t in types])
axA.set_ylim(-0.6, len(types) - 0.4)
axA.set_xlim(0, 90)
axA.set_xticks([0, 40, 80])
axA.set_xlabel("Inactivating mutations (thousands)")
axA.legend(loc="lower right", fontsize=5.5, handlelength=0.8, handletextpad=0.3, borderaxespad=0.0, frameon=False)
panel_letter(fig, axA, "A", dx_mm=-22)

# ------------------------------------------------------------------ B: family-relative loss inflation vs contig N50
axB = mm_axes(fig, 72, 12, 48, 44)
style_axes(axB)
p = A.dropna(subset=["n50", "infl_all"])
flag = set(F.loc[F.baseline == "all", "assembly"])
isf = p.assembly.isin(flag)
axB.axvline(1e6, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axB.axhline(1.5, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=0)
axB.scatter(p[~isf].n50, p[~isf].infl_all, s=3, color=C_OTH, lw=0, alpha=0.8, zorder=2)
axB.scatter(p[isf].n50, p[isf].infl_all, s=7, color=PAL["violet"], lw=0, zorder=3)
pc = p[p.assembly == "HLmusPut1"].iloc[0]
axB.scatter([pc.n50], [pc.infl_all], s=14, color=C_POL, lw=0, zorder=4)
axB.text(pc.n50 * 0.75, pc.infl_all, "European polecat", ha="right", va="center", fontsize=6)
axB.set_xscale("log")
axB.set_yscale("log")
axB.set_xlim(7e2, 3e8)   # the shortest contig N50 is about 1 kb
axB.set_ylim(0.3, 8)
axB.set_xticks([1e4, 1e5, 1e6, 1e7, 1e8])
axB.set_xticklabels(["10 kb", "100 kb", "1 Mb", "10 Mb", "100 Mb"])
axB.set_yticks([0.5, 1, 2, 4])
axB.set_yticklabels(["0.5", "1", "2", "4"])
axB.yaxis.set_minor_locator(NullLocator())
axB.set_xlabel("Contig N50")
axB.set_ylabel("Loss calls / family median")
panel_letter(fig, axB, "B", dx_mm=-11)

# ------------------------------------------------------------------ C: lost genes per Mustela species in GISMO's input
axC = mm_axes(fig, 141, 12, 24, 44)
style_axes(axC)
g = num["gismo"]
rows = [("European\npolecat", g["polecat"]["lost"], C_POL), ("Domestic\nferret", g["ferret"]["lost"], C_FER),
        ("Ermine", g["ermine"]["lost"], C_ERM)]
yy = np.arange(len(rows))[::-1]
axC.barh(yy, [r_[1] for r_ in rows], height=0.6, color=[r_[2] for r_ in rows], edgecolor="none")
for y0, (_, v, _c) in zip(yy, rows):
    axC.text(v + 60, y0, f"{v:,}", va="center", fontsize=5.5)
axC.set_yticks(yy)
axC.set_yticklabels([r_[0] for r_ in rows])
axC.set_xlim(0, 3800)
axC.set_xticks([0, 1500, 3000])
axC.set_xticklabels(["0", "1,500", "3,000"])
axC.set_xlabel("Lost genes (GISMO input)")
panel_letter(fig, axC, "C", dx_mm=-15)

audit_text(fig)
save(fig, str(OUT))
SITE.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(OUT) + ".png", SITE)
print("wrote", OUT)
