#!/usr/bin/env python3
"""Figure 1 of tp53-h214q.

(A) Residue at human p53 position 214 across NCBI TP53 orthologs, by clade.
(B) p53 residues 209-219 in selected species, with the codon at 214 from raw genomic DNA for human and four mustelids.
(C) Loss-of-function scores of every substitution at residue 214 in four assays, rescaled (0, median synonymous
    variant or full activity; 1, median nonsense variant or no activity).
(D) Tumors with a mutation at residue 214 in cancerhotspots v2, by amino acid.
(E) ClinVar germline classifications of NM_000546.6:c.642T>G (p.His214Gln).
Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies the PNG to site/assets/figures/tp53-h214q/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "tp53-h214q"
N = json.loads((HERE / "numbers.json").read_text())
MAG, MAGL, BLUE, VIO, GREY, DARK, LIGHT = (PAL["magenta"], PAL["magenta_light"], PAL["blue_dark"], PAL["violet"],
                                           PAL["mid"], PAL["ink2"], PAL["light"])
rd = lambda f: pd.read_csv(RES / f, sep="\t")

fig = new_figure(height_mm=112)
TOP, H = 64, 40

# (A) clade bars
CL = [("Chondrichthyes", "Sharks and rays"), ("Actinopterygii", "Ray-finned fishes"), ("Amphibia", "Amphibians"),
      ("Testudines", "Turtles"), ("Crocodylia", "Crocodilians"), ("Lepidosauria", "Lizards and snakes"),
      ("Aves", "Birds"), ("Monotremata", "Monotremes"), ("Marsupialia", "Marsupials"),
      ("Eutheria", "Other placental mammals"), ("Mustelidae", "Mustelids")]
ct = rd("clade_res214.tsv").set_index("clade")
ax = mm_axes(fig, 31, TOP, 30, H)
style_axes(ax)
for i, (c, lab) in enumerate(CL):
    y = len(CL) - 1 - i
    r = ct.loc[c]
    q, h, n = r.get("Q", 0) / r.n, r.get("H", 0) / r.n, r.n
    ax.barh(y, q, color=MAG, height=0.7, lw=0)
    ax.barh(y, h, left=q, color=GREY, height=0.7, lw=0)
    ax.barh(y, 1 - q - h, left=q + h, color=LIGHT, height=0.7, lw=0)
    ax.text(1.04, y, f"{int(r.get('Q', 0))} of {int(n)}", ha="left", va="center", fontsize=5.5)
ax.set_yticks(range(len(CL)))
ax.set_yticklabels([lab for _, lab in CL][::-1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 1)
ax.set_ylim(-0.6, len(CL) - 0.4)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50", "100"])
ax.set_xlabel("Orthologs (%)")
ax.text(1.04, len(CL) - 0.2, "Gln", ha="left", va="bottom", fontsize=5.5)
lg = [(MAG, "Gln (Q)"), (GREY, "His (H)"), (LIGHT, "Other")]
for j, (c, t) in enumerate(lg):
    ax.add_patch(Rectangle((0.02 + 0.33 * j, len(CL) + 0.15), 0.07, 0.5, color=c, lw=0, clip_on=False,
                           transform=ax.transData))
    ax.text(0.11 + 0.33 * j, len(CL) + 0.4, t, ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "A", dx_mm=-29)

# (B) residues 209-219
o = rd("orthologs_res214.tsv").set_index("taxname")
mc = rd("mustelid_codon214.tsv").set_index("segment")
SP = [("Homo sapiens", "Human", "human"), ("Mustela putorius furo", "Ferret", "ferret"),
      ("Meles meles", "European badger", "badger"), ("Lutra lutra", "Eurasian otter", "lutra"),
      ("Enhydra lutris kenyoni", "Sea otter", "seaotter"), ("Zalophus californianus", "California sea lion", None),
      ("Canis lupus familiaris", "Dog", None), ("Monodelphis domestica", "Gray short-tailed opossum", None),
      ("Sarcophilus harrisii", "Tasmanian devil", None), ("Tachyglossus aculeatus", "Short-beaked echidna", None),
      ("Chrysemys picta bellii", "Painted turtle", None), ("Gallus gallus", "Chicken", None),
      ("Carcharodon carcharias", "Great white shark", None)]
ax = mm_axes(fig, 106, TOP, 44, H)
ax.axis("off")
nr = len(SP)
ax.set_xlim(-0.6, 13.6)
ax.set_ylim(-0.7, nr + 0.9)
hw = o.loc["Homo sapiens", "window209_219"]
for i, (tx, lab, seg) in enumerate(SP):
    y = nr - 1 - i
    w = o.loc[tx, "window209_219"]
    ax.text(-0.9, y, lab, ha="right", va="center", fontsize=5.5)
    for k, aa in enumerate(w):
        if k == 5:
            ax.add_patch(Rectangle((k - 0.45, y - 0.42), 0.9, 0.84, color=MAGL if aa == "Q" else LIGHT, lw=0))
        elif i > 0 and aa != hw[k]:
            ax.add_patch(Rectangle((k - 0.45, y - 0.42), 0.9, 0.84, color=PAL["faint"], lw=0))
        ax.text(k, y, aa, ha="center", va="center", fontsize=5.5)
    if seg is not None:
        ax.text(12.2, y, mc.loc[seg, "codon"], ha="left", va="center", fontsize=5.5)
for k, p in ((0, "209"), (5, "214"), (10, "219")):
    ax.text(k, nr + 0.1, p, ha="center", va="bottom", fontsize=5.5)
ax.text(12.2, nr + 0.1, "Codon", ha="left", va="bottom", fontsize=5.5)
panel_letter(fig, ax, "B", dx_mm=-25)

# (C) rescaled loss-of-function scores at residue 214
m = rd("mavedb_res214.tsv")
fk = rd("funk_codon214.tsv")
fk = fk[~fk.alt.isin(["=", "*"])]
rowsC = [("Edited endogenous gene", fk, "change"),
         ("Expressed, nutlin-3", m[m.urn == "00000068-b-1"], None),
         ("Expressed, etoposide", m[m.urn == "00000068-c-1"], None),
         ("Yeast transactivation", m[m.urn == "00001234-0-1"], None)]
ax = mm_axes(fig, 36, 10, 52, 38)
style_axes(ax)
rng = np.random.default_rng(5)  # vertical jitter only
for i, (lab, d, ch) in enumerate(rowsC):
    y = len(rowsC) - 1 - i
    for _, r in d.sort_values("alt").iterrows():
        if r.alt == "Q":
            q_main = (ch is None) or (r.change == "c.642T>G")
            c, s, z = (MAG, 16, 5) if q_main else (VIO, 12, 4)
        elif r.alt == "R":
            c, s, z = BLUE, 12, 4
        else:
            c, s, z = GREY, 6, 3
        ax.scatter(r.scaled, y + (rng.uniform(-0.18, 0.18) if z == 3 else 0), s=s, c=c, lw=0, zorder=z)
for xv in (0, 1):
    ax.plot([xv, xv], [-0.6, len(rowsC) - 0.55], color=DARK, lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_yticks(range(len(rowsC)))
ax.set_yticklabels([r[0] for r in rowsC][::-1])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, len(rowsC) - 0.1)
ax.set_xlim(-0.45, 1.25)
ax.set_xticks([0, 0.5, 1])
ax.set_xlabel("Loss of function (0, like wild type; 1, null)")
for j, (c, t) in enumerate(((MAG, "H214Q"), (BLUE, "H214R"), (GREY, "Other substitutions"))):
    ax.scatter([-0.38 + 0.44 * j], [len(rowsC) - 0.25], s=10, c=c, lw=0, clip_on=False)
    ax.text(-0.34 + 0.44 * j, len(rowsC) - 0.25, t, ha="left", va="center", fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-34)

# (D) tumors with a mutation at residue 214
hs = rd("hotspots_214.tsv")
ax = mm_axes(fig, 112, 10, 20, 34)
style_axes(ax)
y = np.arange(len(hs))[::-1]
ax.barh(y, hs.n, color=[MAG if a == "Q" else (BLUE if a == "R" else GREY) for a in hs.alt], height=0.7, lw=0)
for yy, n in zip(y, hs.n):
    ax.text(n + 1, yy, str(n), ha="left", va="center", fontsize=5.5)
ax.set_yticks(y)
ax.set_yticklabels([f"H214{a}" for a in hs.alt])
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 42)
ax.set_xticks([0, 20, 40])
ax.set_xlabel("Tumors")
panel_letter(fig, ax, "D", dx_mm=-12)

# (E) ClinVar classifications
ax = mm_axes(fig, 145, 10, 10, 34)
style_axes(ax)
lb, vus = N["clinvar_n_likely_benign"], N["clinvar_n_vus"]
ax.bar(0, lb, color=PAL["sage"], width=0.7, lw=0)
ax.bar(0, vus, bottom=lb, color=LIGHT, width=0.7, lw=0)
ax.text(0.45, lb / 2, f"Likely benign, {lb}", ha="left", va="center", fontsize=5.5)
ax.text(0.45, lb + vus / 2, f"Uncertain, {vus}", ha="left", va="center", fontsize=5.5)
ax.set_xlim(-0.5, 0.5)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_ylim(0, 14)
ax.set_yticks([0, 5, 10])
ax.set_ylabel("ClinVar submissions")
panel_letter(fig, ax, "E", dx_mm=-10)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")
print("figure written")
