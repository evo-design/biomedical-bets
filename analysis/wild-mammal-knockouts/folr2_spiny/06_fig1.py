"""Figure 1: FOLR2 and ITGAX reading frames across spiny mice, gerbils, and murines, and TOGA FOLR2 calls in Muroidea.

Inputs : results/loci.tsv, results/toga_focal.tsv, numbers.json
Outputs: figures/fig1.{pdf,png}
"""
import json
import shutil
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import FIG, HERE, RES, assemblies

sys.path.insert(0, str(HERE.parents[2] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
loci = pd.read_csv(RES / "loci.tsv", sep="\t")
loci = loci[loci["query"].str.startswith("m_")].set_index(["genome", "gene"])
ASM = assemblies()
LAB = {a["label"]: a["species"] for a in ASM}
COL_LOST, COL_OK, COL_NA = PAL["red"], PAL["sage_light"], "white"
TOL = 2


def short(sp):
    g, s = sp.split()
    return f"{g[0]}. {s}"


def italicize(labels):
    for t in labels:
        t.set_fontstyle("italic")


def pos(cell):
    if pd.isna(cell) or cell == "":
        return []
    return [int(float(x)) for x in str(cell).split(",")]


def cell(g, gn):
    if (g, gn) not in loci.index or not bool(loci.loc[(g, gn), "found"]):
        return "na", ""
    r = loci.loc[(g, gn)]
    k = int(r["n_fs"]) + int(r["n_stop"])
    if k == 0 and r["qcov"] >= 0.95:
        return "ok", ""
    if k == 0:
        return "part", ""  # no lesions, but the best alignment covers < 95% of the mouse protein (as in 05_numbers.py)
    return "lost", str(k)


fig = new_figure(112)

# ---- A: status grid ----
genes = ["FOLR2", "FOLR1", "ITGAX", "ITGAM"]
rows = [a["label"] for a in ASM]
group = {a["label"]: a["group"] for a in ASM}
axA = mm_axes(fig, 25, 15, 34, 89)
cw, ch = 1.0, 1.0
ypos, y = {}, 0.0
prev = None
for r in rows:
    if prev is not None and group[r] != prev:
        y += 0.6
    ypos[r] = y
    y += ch
    prev = group[r]
for r in rows:
    for j, gn in enumerate(genes):
        st, txt = cell(r, gn)
        fc = {"lost": COL_LOST, "ok": COL_OK, "part": COL_OK, "na": COL_NA}[st]
        axA.add_patch(Rectangle((j * cw + 0.06, ypos[r] + 0.06), cw - 0.12, ch - 0.12, fc=fc, lw=0.4,
                                ec={"na": PAL["mid"], "part": PAL["sage"]}.get(st, "none"), hatch="////" if st == "part" else None))
        if st == "lost":
            axA.text(j * cw + cw / 2, ypos[r] + ch / 2, txt, ha="center", va="center", fontsize=6, color=INK)
        if st == "na":
            axA.text(j * cw + cw / 2, ypos[r] + ch / 2, "nr", ha="center", va="center", fontsize=5, color=INK)
axA.set_xlim(0, len(genes) * cw)
axA.set_ylim(y, 0)
axA.set_xticks([j + 0.5 for j in range(len(genes))])
axA.set_xticklabels([gene(g) for g in genes], rotation=0, fontsize=6)
axA.xaxis.tick_top()
axA.set_yticks([ypos[r] + 0.5 for r in rows])
axA.set_yticklabels([short(LAB[r]) for r in rows], fontsize=6)
italicize(axA.get_yticklabels())
axA.tick_params(length=0)
for s in axA.spines.values():
    s.set_visible(False)
for gname, label in [("spiny mouse", "Spiny mice"), ("gerbil", "Gerbils"), ("murine", "Murines")]:
    ys = [ypos[r] for r in rows if group[r] == gname]
    x = -2.55
    axA.plot([x, x], [min(ys) + 0.1, max(ys) + 0.9], color=INK, lw=0.5, clip_on=False)
    axA.text(x - 0.15, (min(ys) + max(ys) + 1) / 2, label, rotation=90, ha="right", va="center", fontsize=6)
# legend (own axes below the grid, in mm)
axL = mm_axes(fig, 2, 1, 70, 9)
axL.set_xlim(0, 70)
axL.set_ylim(0, 9)
axL.axis("off")
for k, (fc, lab) in enumerate([(COL_OK, "Intact"), (COL_LOST, "Frameshifts or stops (n)"), (COL_NA, "Not resolved (nr)"),
                                (COL_OK, "No lesions, <95% aligned")]):
    yy = 6.0 if k in (0, 1) else 1.5
    xx = [2, 24, 2, 24][k]
    axL.add_patch(Rectangle((xx, yy), 3, 2.4, fc=fc, ec={2: PAL["mid"], 3: PAL["sage"]}.get(k, "none"), lw=0.4,
                            hatch="////" if k == 3 else None))
    axL.text(xx + 4, yy + 1.2, lab, va="center", ha="left", fontsize=6)
panel_letter(fig, axA, "A", dx_mm=-22, dy_mm=4)


def lesion_map(ax, gn, genomes, qlen, bands, band_rows=None, labels=None, ticks=None):
    style_axes(ax)
    ax.spines["left"].set_visible(False)
    for lo, hi in bands:
        w = max(hi - lo + 2 * TOL + 1, qlen * 0.014)
        x0 = (lo + hi) / 2 - w / 2
        if band_rows is None:
            ax.axvspan(x0, x0 + w, color=PAL["violet_light"], lw=0, zorder=0)
        else:
            for i in band_rows:
                ax.add_patch(Rectangle((x0, i - 0.45), w, 0.9, fc=PAL["violet_light"], ec="none", zorder=0))
    for i, g in enumerate(genomes):
        if (g, gn) not in loci.index or not bool(loci.loc[(g, gn), "found"]):
            ax.text(qlen / 2, i, "locus not resolved in this assembly", ha="center", va="center", fontsize=5.5, color=INK)
            continue
        r = loci.loc[(g, gn)]
        ax.plot([r["qstart"], r["qend"]], [i, i], color=PAL["mid"], lw=2.2, solid_capstyle="butt", zorder=1)
        for p in pos(r["fs_pos"]):
            ax.plot([p, p], [i - 0.33, i + 0.33], color=COL_LOST, lw=1.0, zorder=3)
        st = pos(r["stop_pos"])
        if st:
            ax.scatter(st, [i] * len(st), marker="v", s=9, color=INK, lw=0, zorder=4)
    ax.set_ylim(len(genomes) - 0.4, -0.6)
    ax.set_xlim(0, qlen + 1)
    ax.set_yticks(range(len(genomes)))
    ax.set_yticklabels(labels or [short(LAB[g]) for g in genomes], fontsize=6)
    italicize(ax.get_yticklabels())
    ax.tick_params(axis="y", length=0)
    if ticks is not None:
        ax.set_xticks(ticks)


# ---- B: FOLR2 lesion map ----
acomys = [a["label"] for a in ASM if a["group"] == "spiny mouse"]
fol_rows = acomys + ["Mastomys_coucha", "Arvicanthis_niloticus"]
from importlib import import_module  # noqa: E402
nm = import_module("05_numbers")
fs6 = {g: pos(loci.loc[(g, "FOLR2"), "fs_pos"]) for g in acomys}
sites = [s for s in nm.clusters(fs6) if len(s["members"]) >= len(acomys) - 1]
assert [s["center"] for s in sites] == sorted(N["folr2_fs_sites_all_acomys_pos"] + N["folr2_fs_sites_five_acomys_pos"])
axB = mm_axes(fig, 98, 77, 70, 27)
LF2 = N["folr2_mouse_len"]
lesion_map(axB, "FOLR2", fol_rows, LF2, [(s["lo"], s["hi"]) for s in sites], ticks=[1, 50, 100, 150, 200, LF2])
axB.set_xlabel(f"Mouse FRβ residue ({gene('Folr2')} query)", fontsize=6, labelpad=2)
axB.axhline(len(acomys) - 0.5, color=PAL["mid"], lw=0.4, ls=(0, (2, 2)))
panel_letter(fig, axB, "B", dx_mm=-25, dy_mm=2)

# ---- C: ITGAX lesion map ----
fsx = {g: pos(loci.loc[(g, "ITGAX"), "fs_pos"]) for g in acomys if (g, "ITGAX") in loci.index and bool(loci.loc[(g, "ITGAX"), "found"])}
xs = [s for s in nm.clusters(fsx) if len(s["members"]) >= 2]
assert len(xs) == N["itgax_shared_fs_sites"]
share_rows = [i for i, g in enumerate(acomys) if g in N["itgax_shared_fs_species"]]
axC = mm_axes(fig, 98, 42, 70, 22)
LX = N["itgax_mouse_len"]
lesion_map(axC, "ITGAX", acomys, LX, [(s["lo"], s["hi"]) for s in xs], band_rows=share_rows, ticks=[1, 300, 600, 900, LX])
axC.set_xlabel(f"Mouse CD11c residue ({gene('Itgax')} query)", fontsize=6, labelpad=2)
panel_letter(fig, axC, "C", dx_mm=-25, dy_mm=2)

# ---- D: TOGA FOLR2 calls by subfamily (one assembly per species, highest contig N50) ----
t = pd.read_csv(RES / "toga_focal.tsv", sep="\t")
t = t[t["gene"] == "FOLR2"].sort_values("contig_n50", ascending=False).drop_duplicates("species")
cat = {"L": "Lost", "UL": "Uncertain loss", "I": "Intact", "PI": "Intact"}
t["cat"] = t["status"].map(cat).fillna("Missing or partial")
order = t.groupby("subfamily").size().sort_values(ascending=True).index.tolist()
order = [s for s in order if s != "Deomyinae"] + ["Deomyinae"]
cats = [("Lost", COL_LOST), ("Uncertain loss", PAL["peach"]), ("Intact", COL_OK), ("Missing or partial", PAL["light"])]
murinae = t[t["subfamily"] == "Murinae"]
assert int(murinae["status"].isin(["L", "UL"]).sum()) == N["toga_murinae_folr2_L_or_UL"] and len(murinae) == N["toga_murinae_species"]
axD = mm_axes(fig, 98, 7, 70, 24)
style_axes(axD)
for i, sf in enumerate(order):
    left = 0
    sub = t[t["subfamily"] == sf]
    for c, col in cats:
        k = int((sub["cat"] == c).sum())
        if k:
            axD.barh(i, k, left=left, color=col, height=0.7, lw=0)
            left += k
axD.set_yticks(range(len(order)))
axD.set_yticklabels([("Deomyinae (spiny mice)" if s == "Deomyinae" else s) for s in order], fontsize=6)
axD.set_xlabel(f"Species ({gene('FOLR2')} call by TOGA, human reference)", fontsize=6, labelpad=2)
axD.tick_params(axis="y", length=0)
axD.set_xlim(0, max(t.groupby("subfamily").size()) + 0.5)
hx = [axD.barh([0], [0], color=col, label=c)[0] for c, col in cats]
axD.legend(handles=hx, labels=[c for c, _ in cats], frameon=False, fontsize=5.5, loc="lower right", handlelength=0.9,
           handletextpad=0.4, borderaxespad=0.1)
panel_letter(fig, axD, "D", dx_mm=-25, dy_mm=1)

audit_text(fig)
out = str(FIG / "fig1")
save(fig, out)
print("wrote", out + ".png")
