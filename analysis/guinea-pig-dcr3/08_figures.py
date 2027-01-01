"""Figures 1 and 2 of guinea-pig-dcr3 (reads results/ and numbers.json only)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle, Arc, Polygon

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, style_axes, save, audit_text, gene  # noqa: E402
from common import ASM, ASM_INFO, FIG, GENES, RES  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
C = pd.read_csv(RES / "calls.tsv", sep="\t")
IV = pd.read_csv(RES / "tnfrsf6b_interval.tsv", sep="\t").set_index("asm")
AN = pd.read_csv(RES / "anchors.tsv", sep="\t")
COV = pd.read_csv(RES / "rna_coverage.tsv", sep="\t")
RJ = pd.read_csv(RES / "rna_junctions.tsv", sep="\t")
REG = pd.read_csv(RES / "rna_regions.tsv", sep="\t").set_index("gene")
TS = pd.read_csv(RES / "toga_species.tsv", sep="\t")
SITE = HERE.parents[1] / "site/assets/figures/guinea-pig-dcr3"
FIG.mkdir(exist_ok=True)
SITE.mkdir(parents=True, exist_ok=True)

GROUPS = ["Hystricomorpha", "Dipodidae and Spalacidae", "Sciuridae", "Other Sciuromorpha",
          "Castorimorpha and Anomaluromorpha", "Muridae, Cricetidae, and Nesomyidae"]
GLABEL = {"Hystricomorpha": "Guinea pigs and relatives", "Dipodidae and Spalacidae": "Jerboas, blind mole-rats",
          "Sciuridae": "Squirrels, marmots", "Other Sciuromorpha": "Dormice, mountain beaver",
          "Castorimorpha and Anomaluromorpha": "Beavers and allies",
          "Muridae, Cricetidae, and Nesomyidae": "Mice, rats, hamsters, voles"}
CL = {"intact": PAL["blue"], "disrupted": PAL["magenta_light"], "partial": PAL["blue_light"], "absent": PAL["faint"]}


def exons(r):
    """CDS segments (1-based inclusive) of a model from its start, end, and introns."""
    s, e = int(r.start) + 1, int(r.end)
    if not isinstance(r.introns, str) or not r.introns:
        return [(s, e)]
    ints = sorted(tuple(map(int, x.split("-"))) for x in r.introns.split(";"))
    out, cur = [], s
    for a, b in ints:
        out.append((cur, a - 1))
        cur = b + 1
    out.append((cur, e))
    return out


# =============================================================================================== figure 1
fig = new_figure(112)

# A. schematic: DcR3 as a decoy for TL1A, present in humans and guinea pigs, absent in mice and rats
ax = mm_axes(fig, 4, 60, 62, 46)
ax.set_xlim(0, 62); ax.set_ylim(0, 46); ax.axis("off")
for x0, title, has in [(2, "Human, guinea pig", True), (33, "Mouse, rat", False)]:
    ax.text(x0 + 13, 44, title, ha="center", va="top", fontsize=7)
    ax.add_patch(Rectangle((x0, 4), 26, 3, fc=PAL["light"], ec="none"))               # cell membrane
    ax.text(x0 + 13, 1.6, "Cell with DR3", ha="center", va="center", fontsize=6)
    # DR3 receptor
    ax.add_patch(Rectangle((x0 + 5, 7), 2.2, 10, fc=PAL["violet_mid"], ec=INK, lw=0.4))
    ax.text(x0 + 6.1, 19.2, "DR3", ha="center", va="bottom", fontsize=6)
    # TL1A bound to DR3
    ax.add_patch(Circle((x0 + 6.1, 25.5), 2.6, fc=PAL["peach"], ec=INK, lw=0.4))
    ax.text(x0 + 6.1, 29.2, "TL1A", ha="center", va="bottom", fontsize=6)
    # free TL1A
    ax.add_patch(Circle((x0 + 19, 25.5), 2.6, fc=PAL["peach"], ec=INK, lw=0.4))
    if has:
        ax.add_patch(FancyBboxPatch((x0 + 17.6, 14.5), 2.8, 7.5, boxstyle="round,pad=0.2", fc=PAL["blue"], ec=INK, lw=0.4))
        ax.text(x0 + 19, 12.3, "DcR3 (decoy)", ha="center", va="top", fontsize=6)
        ax.text(x0 + 19, 29.2, "TL1A", ha="center", va="bottom", fontsize=6)
    else:
        ax.text(x0 + 19, 29.2, "TL1A", ha="center", va="bottom", fontsize=6)
        ax.text(x0 + 19, 15.5, "No DcR3", ha="center", va="center", fontsize=6)
ax.text(31, 36.5, "Can a drug block TL1A on DR3 and spare DcR3?", ha="center", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-3)

# B. the RTEL1-ARFRP1 interval in nine rodents
LOC = ["cavpor4", "chilan", "hetgla", "jacjac", "ictri", "cascan", "mesaur", "rn8", "mm39"]
LNAME = {"cavpor4": "Guinea pig", "chilan": "Chinchilla", "hetgla": "Naked mole-rat", "jacjac": "Jerboa",
         "ictri": "Ground squirrel", "cascan": "Beaver", "mesaur": "Golden hamster", "rn8": "Rat", "mm39": "Mouse"}
ax = mm_axes(fig, 98, 64, 62, 40)
style_axes(ax)
for i, a in enumerate(LOC):
    y = len(LOC) - 1 - i
    iv = IV.loc[a]
    s, e = int(iv.start), int(iv.end)
    ar = AN[(AN.asm == a) & (AN.anchor == "ARFRP1")].iloc[0]
    flip = not (int(ar.end) <= s + 1)            # ARFRP1 drawn on the left in every row
    tx = (lambda p: (e - p) / 1000) if flip else (lambda p: (p - s) / 1000)
    L = (e - s) / 1000
    ax.plot([-1.0, L + 1.0], [y, y], color=INK, lw=0.5, zorder=1)
    ax.add_patch(Rectangle((-1.0, y - 0.28), 1.0, 0.56, fc=PAL["mid2"], ec=INK, lw=0.4, zorder=2))
    ax.add_patch(Rectangle((L, y - 0.28), 1.0, 0.56, fc=PAL["mid2"], ec=INK, lw=0.4, zorder=2))
    r = C[(C.asm == a) & (C.gene == "TNFRSF6B")].iloc[0]
    if r.status != "absent":
        for x1, x2 in exons(r):
            u, v = sorted([tx(x1 - 1), tx(x2)])
            ax.add_patch(Rectangle((u, y - 0.3), v - u, 0.6, fc=PAL["blue"], ec=INK, lw=0.4, zorder=3))
    ax.text(L + 1.25, y, f"{L:.1f} kb", va="center", ha="left", fontsize=6)
ax.set_yticks(range(len(LOC))); ax.set_yticklabels([LNAME[a] for a in LOC][::-1])
ax.set_xlim(-1.2, 6.0); ax.set_ylim(-0.7, len(LOC) - 0.3)
ax.set_xticks([0, 1, 2, 3, 4]); ax.set_xlabel(f"Distance from the end of {gene('ARFRP1')} (kb)")
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
ax.text(-0.5, len(LOC) - 0.35, gene("ARFRP1"), ha="center", va="bottom", fontsize=6)
ax.text(1.8, len(LOC) - 0.35, gene("TNFRSF6B"), ha="center", va="bottom", fontsize=6)
ax.text(4.2, len(LOC) - 0.35, gene("RTEL1"), ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "B", dx_mm=-24, dy_mm=1.5)

# C. guinea pig colon RNA-seq coverage over TNFRSF6B and its neighbors
ax = mm_axes(fig, 14, 12, 82, 36)
style_axes(ax)
w0 = int(REG.loc["window", "start"]) + 1
x = (COV.pos - w0) / 1000
ax.fill_between(x, 0, COV.depth, step="mid", color=PAL["blue_light"], lw=0)
ax.plot(x, COV.depth, color=PAL["blue"], lw=0.4, drawstyle="steps-mid")
ymax = float(COV.depth.max())
ax.set_ylim(-0.62 * ymax, 1.35 * ymax)
ax.set_xlim(0, (COV.pos.max() - w0) / 1000)
ax.spines["left"].set_bounds(0, ymax); ax.set_yticks([0, 10 * round(ymax / 20), 10 * round(ymax / 10)] if ymax > 20 else [0, int(ymax)])
ax.set_ylabel("Read depth"); ax.set_xlabel("Position (kb)")
yb = -0.2 * ymax
ax.plot(ax.get_xlim(), [yb, yb], color=INK, lw=0.5)
for g, fc in [("ARFRP1", PAL["mid2"]), ("RTEL1", PAL["mid2"])]:
    s, e = int(REG.loc[g, "start"]) + 1, int(REG.loc[g, "end"])
    u, v = max((s - w0) / 1000, 0), min((e - w0) / 1000, ax.get_xlim()[1])
    ax.add_patch(Rectangle((u, yb - 0.07 * ymax), v - u, 0.14 * ymax, fc=fc, ec=INK, lw=0.4, zorder=3))
    ax.text((u + v) / 2, yb - 0.11 * ymax, gene(g) + " (part)", ha="center", va="top", fontsize=6)
r = C[(C.asm == "cavpor4") & (C.gene == "TNFRSF6B")].iloc[0]
for x1, x2 in exons(r):
    ax.add_patch(Rectangle(((x1 - w0) / 1000, yb - 0.08 * ymax), (x2 - x1 + 1) / 1000, 0.16 * ymax, fc=PAL["blue"],
                           ec=INK, lw=0.4, zorder=4))
ex = exons(r)
ax.text((ex[0][0] + ex[-1][1]) / 2 / 1000 - w0 / 1000, yb - 0.11 * ymax, gene("TNFRSF6B"), ha="center", va="top", fontsize=6)
for _, j in RJ.iterrows():
    a, b = (j.start - 1 - w0) / 1000, (j.end + 1 - w0) / 1000
    h = 0.25 * ymax
    ax.add_patch(Arc(((a + b) / 2, 1.02 * ymax), b - a, 2 * h, theta1=0, theta2=180, color=PAL["magenta"], lw=0.8))
    ax.text((a + b) / 2, 1.02 * ymax + h + 0.02 * ymax, f"{int(j.reads)}", ha="center", va="bottom", fontsize=6)
panel_letter(fig, ax, "C", dx_mm=-10, dy_mm=1.5)

# D. TOGA class of TNFRSF6B by rodent group
ax = mm_axes(fig, 132, 12, 32, 36)
style_axes(ax)
KEYS = [("I", "Intact", PAL["blue"]), ("PI", "Partly intact", PAL["blue_light"]),
        ("UL", "Uncertain loss", PAL["mid2"]), ("L", "Lost", PAL["magenta_light"]), ("M", "Missing", PAL["faint"])]
for i, grp in enumerate(GROUPS):
    d = TS[TS.group == grp]
    y = len(GROUPS) - 1 - i
    left = 0
    for k, lab, col in KEYS:
        n = int((d.TNFRSF6B == k).sum()) if k != "M" else int(d.TNFRSF6B.isin(["M", "PM", "PG", "NA"]).sum())
        if n:
            ax.barh(y, n, left=left, height=0.66, color=col, ec=INK, lw=0.4)
        left += n
    ax.text(left + 0.8, y, f"{int((d.TNFRSF6B == 'I').sum())}/{len(d)}", va="center", fontsize=6)
ax.set_yticks(range(len(GROUPS))); ax.set_yticklabels([GLABEL[g] for g in GROUPS][::-1])
ax.set_xlabel("Species"); ax.set_xlim(0, 60); ax.set_xticks([0, 20, 40])
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
hs = [Rectangle((0, 0), 1, 1, fc=c, ec=INK, lw=0.4) for _, _, c in KEYS]
ax.legend(hs, [l for _, l, _ in KEYS], loc="upper right", bbox_to_anchor=(1.12, 0.9), fontsize=6, handlelength=0.8)
panel_letter(fig, ax, "D", dx_mm=-32, dy_mm=1.5)

audit_text(fig)
save(fig, str(FIG / "fig1"))

# =============================================================================================== figure 2
fig = new_figure(78)
COLS = GENES + ["TNFRSF11B", "MCHR1"]
order = ["Hystricomorpha", "Dipodidae", "Castoridae", "Sciuridae", "Muroidea"]
CLN = {"Hystricomorpha": "Guinea pigs\nand relatives", "Dipodidae": "Jerboa", "Castoridae": "Beaver",
       "Sciuridae": "Squirrels,\nmarmots", "Muroidea": "Mice, rats,\nhamsters"}
ys, clab, y = {}, [], 0.0
for cl in order:
    members = [a for a in ASM if ASM_INFO[a]["clade"] == cl]
    clab.append((cl, y, y + len(members) - 1))
    for a in members:
        ys[a] = y
        y += 1
    y += 0.4
ytop = y - 0.4
cw = 6.0                                     # cell width (mm)
ax = mm_axes(fig, 38, 4, cw * len(COLS), 3.0 * (ytop + 0.0))
ax.set_xlim(-0.5, len(COLS) - 0.5); ax.set_ylim(ytop - 0.5, -0.5)
for a, yy in ys.items():
    for j, g in enumerate(COLS):
        r = C[(C.asm == a) & (C.gene == g)].iloc[0]
        ax.add_patch(Rectangle((j - 0.46, yy - 0.42), 0.92, 0.84, fc=CL[r.status], ec="none"))
        if r.status != "absent":
            ax.text(j, yy, f"{100 * r.identity:.0f}", ha="center", va="center", fontsize=6)
ax.set_yticks(list(ys.values()))
ax.set_yticklabels([ASM_INFO[a]["common"][0].upper() + ASM_INFO[a]["common"][1:] for a in ys])
ax.set_xticks(range(len(COLS))); ax.set_xticklabels([gene(g) for g in COLS], rotation=45, ha="left")
ax.xaxis.tick_top()
for sp in ax.spines.values():
    sp.set_visible(False)
ax.tick_params(length=0)
ax.plot([len(GENES) - 0.5] * 2, [-0.5, ytop - 0.5], color=INK, lw=0.5)
for cl, a0, a1 in clab:
    ax.plot([len(COLS) - 0.3] * 2, [a0 - 0.35, a1 + 0.35], color=INK, lw=0.5, clip_on=False)
    ax.text(len(COLS) - 0.1, (a0 + a1) / 2, CLN[cl], va="center", ha="left", fontsize=6, clip_on=False,
            linespacing=1.0)
CLABEL = {"intact": "Intact", "disrupted": "Frameshift or stop", "partial": "Partial", "absent": "No ortholog model"}
shown = [k for k in CL if (C[C.gene.isin(COLS)].status == k).any()]   # legend lists only the classes drawn in (A)
hs = [Rectangle((0, 0), 1, 1, fc=CL[k], ec=INK, lw=0.3) for k in shown]
fig.legend(hs, [CLABEL[k] for k in shown], loc="lower left",
           bbox_to_anchor=(100 / 171.9, 0.10), fontsize=6, handlelength=0.8, ncol=2, columnspacing=1.0)
panel_letter(fig, ax, "A", dx_mm=-36, dy_mm=9)

# B. TOGA: share of species with an intact call, by group and gene
TG = GENES + ["MCHR1"]
ax = mm_axes(fig, 129, 62 - 5.2 * len(GROUPS), 6.6 * len(TG), 5.2 * len(GROUPS))
for i, grp in enumerate(GROUPS):
    d = TS[TS.group == grp]
    for j, g in enumerate(TG):
        n = int((d[g] == "I").sum())
        f = n / len(d)
        if f > 0:
            ax.add_patch(Rectangle((j - 0.46, i - 0.42), 0.92, 0.84, fc=PAL["blue"], alpha=0.15 + 0.85 * f, ec="none"))
        else:
            ax.add_patch(Rectangle((j - 0.46, i - 0.42), 0.92, 0.84, fc=PAL["faint"], ec="none"))
        ax.text(j, i, f"{n}/{len(d)}", ha="center", va="center", fontsize=6)
ax.set_xlim(-0.5, len(TG) - 0.5); ax.set_ylim(len(GROUPS) - 0.5, -0.5)
ax.set_yticks(range(len(GROUPS))); ax.set_yticklabels([GLABEL[g] for g in GROUPS])
ax.set_xticks(range(len(TG))); ax.set_xticklabels([gene(g) for g in TG], rotation=45, ha="left")
ax.xaxis.tick_top()
for sp in ax.spines.values():
    sp.set_visible(False)
ax.tick_params(length=0)
ax.plot([len(GENES) - 0.5] * 2, [-0.5, len(GROUPS) - 0.5], color=INK, lw=0.5)
panel_letter(fig, ax, "B", dx_mm=-33, dy_mm=9)

audit_text(fig)
save(fig, str(FIG / "fig2"))
for f in ["fig1.png", "fig2.png"]:
    shutil.copyfile(FIG / f, SITE / f)
