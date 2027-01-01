"""Figure 1: spiny mice carry two intact CST7 copies, one at each side of an Acomys-specific junction (reads results/)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, save, audit_text, gene  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
g = pd.read_csv(RES / "cst7_by_genome.tsv", sep="\t", keep_default_na=False)
c = pd.read_csv(RES / "cst7_copies.tsv", sep="\t", keep_default_na=False)
t = pd.read_csv(RES / "toga_cst7.tsv", sep="\t", keep_default_na=False)

C_ANC, C_NEW, C_UNP, C_GENE = PAL["blue"], PAL["magenta"], PAL["magenta_light"], PAL["mid"]
fig = new_figure(height_mm=104)

# ---------------- A: gene order
ax = mm_axes(fig, 8, 64, 160, 36)
ax.set_xlim(0, 200)
ax.set_ylim(0, 40)
ax.axis("off")


def box(x, y, w, label, color):
    ax.add_patch(FancyBboxPatch((x, y - 2.6), w, 5.2, boxstyle="round,pad=0,rounding_size=0.8", fc=color, ec=INK, lw=0.4))
    ax.text(x + w / 2, y - 4.2, gene(label), ha="center", va="top", fontsize=6)


def brk(x, y):
    for dx in (-0.8, 0.8):
        ax.plot([x + dx - 0.8, x + dx + 0.8], [y - 2.2, y + 2.2], color=INK, lw=0.5)


y1, y2 = 31, 10
ax.text(0, y1 + 5.5, "Mouse", ha="left", va="bottom", fontsize=7)
ax.plot([4, 116], [y1, y1], color=INK, lw=0.6)
ax.plot([140, 160], [y1, y1], color=INK, lw=0.6)
brk(128, y1)
for x, name, col in ((6, "Syndig1", C_GENE), (24, "Cst7", C_ANC), (40, "Apmap", C_GENE), (56, "Acss1", C_GENE),
                     (72, "Vsx1", C_GENE), (144, "Mapre1", C_GENE)):
    box(x, y1, 13, name, col)
ax.annotate("", xy=(69, y1 + 4), xytext=(144, y1 + 4), arrowprops=dict(arrowstyle="<->", lw=0.4, color=INK,
                                                                        shrinkA=0, shrinkB=0))
ax.text(106, y1 + 4.8, f"{N['junction_mb_mouse']:.1f} Mb", ha="center", va="bottom", fontsize=6)

ax.text(0, y2 + 5.5, "Golden spiny mouse (" + r"$\it{Acomys\ russatus}$" + ")", ha="left", va="bottom", fontsize=7)
# chromosome order, drawn from the end of NC_067140.1 (left) to its start (right) so that the ancestral Cst7 lines up
# with mouse: Apmap, the ancestral Cst7, and Syndig1 near the end; Mapre1, the new Cst7, Acss1, and Vsx1 near the start
ax.plot([4, 60], [y2, y2], color=INK, lw=0.6)
ax.plot([84, 196], [y2, y2], color=INK, lw=0.6)
brk(72, y2)
ax.text(72, y2 - 4.2, f"about {N['russatus_mapre1_to_syndig1_mb']:.0f} Mb", ha="center", va="top", fontsize=6)
for x, name, col in ((6, "Apmap", C_GENE), (24, "Cst7", C_ANC), (40, "Syndig1", C_GENE), (100, "Mapre1", C_GENE),
                     (120, "Cst7", C_NEW), (140, "Acss1", C_GENE), (160, "Vsx1", C_GENE)):
    box(x, y2, 13, name, col)
ax.annotate("", xy=(113, y2 + 4), xytext=(140, y2 + 4), arrowprops=dict(arrowstyle="<->", lw=0.4, color=INK,
                                                                         shrinkA=0, shrinkB=0))
ax.text(126.5, y2 + 4.8, f"{N['junction_kb_acomys']['Aco_russatus']:.0f} kb", ha="center", va="bottom", fontsize=6)
ax.text(126.5, y2 - 7.2, "new site", ha="center", va="top", fontsize=6)
ax.text(30.5, y2 - 7.2, "ancestral site", ha="center", va="top", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-6, dy_mm=-1)

# ---------------- B: intact CST7 copies per raw assembly, by site
NAMES = {"Aco_russatus": "Acomys russatus", "Aco_minous": "Acomys minous", "Aco_cahirinus": "Acomys cahirinus (1)",
         "Aco_cahirinus_2": "Acomys cahirinus (2)", "Aco_dimidiatus": "Acomys dimidiatus",
         "Aco_kempi": "Acomys kempi (newer)", "Aco_kempi_old": "Acomys kempi (older)",
         "Aco_percivali": "Acomys percivali"}
rows = list(g.genome)
ny = len(rows) + 1
ypos = {}
k = 0
for name in rows:
    if name == "Meriones_unguiculatus":
        k += 1
    ypos[name] = k
    k += 1
axb = mm_axes(fig, 36, 8, 30, 50)
for name in rows:
    y = ypos[name]
    cs = c[(c.genome == name)].sort_values("site")
    x = 0
    for r in cs.itertuples():
        col = {"ancestral": C_ANC, "new": C_NEW}.get(r.site, C_UNP)
        if r.intact:
            axb.scatter(x + 1, y, s=14, color=col, ec=INK, lw=0.3, zorder=3)
        else:
            axb.scatter(x + 1, y, s=14, facecolor="white", ec=INK, lw=0.4, zorder=3)
        x += 1
    lab = NAMES.get(name, name.replace("_", " "))
    axb.text(-0.4, y, lab, ha="right", va="center", fontsize=5.5, style="italic")
    gb = g.set_index("genome").loc[name, "acss1_mapre1_gap_bases"]
    if name == "Pachyuromys_duprasi":
        axb.text(x + 0.6, y, "fragmented assembly", ha="left", va="center", fontsize=5.5)
    if name in ("Aco_kempi_old", "Aco_percivali"):
        axb.text(x + 0.6, y, "gap at new site" if name == "Aco_percivali" else "new site unassembled",
                 ha="left", va="center", fontsize=5.5)
axb.set_xlim(-0.2, 3.2)
axb.set_ylim(ny - 0.5, -0.7)
axb.axis("off")
axb.text(1.5, -1.3, f"{gene('Cst7')} copies", ha="center", va="bottom", fontsize=6)
handles = [Line2D([], [], marker="o", ls="", ms=3.5, mfc=C_ANC, mec=INK, mew=0.3),
           Line2D([], [], marker="o", ls="", ms=3.5, mfc=C_NEW, mec=INK, mew=0.3),
           Line2D([], [], marker="o", ls="", ms=3.5, mfc=C_UNP, mec=INK, mew=0.3),
           Line2D([], [], marker="o", ls="", ms=3.5, mfc="white", mec=INK, mew=0.4)]
fig.legend(handles, ["intact, ancestral site", "intact, new site", "intact, other scaffold", "partial"],
           loc="lower left", bbox_to_anchor=(72 / 171.9, 8 / 104), fontsize=5.5, ncol=1)
panel_letter(fig, axb, "B", dx_mm=-30, dy_mm=3)

# ---------------- C: Acss1 to Mapre1 distance
axc = mm_axes(fig, 104, 30, 26, 28)
gg = g[g.acss1_mapre1_kb != ""].copy()
gg["kb"] = gg.acss1_mapre1_kb.astype(float)
gg["aco"] = gg.group == "spiny mouse"
# spread the points of each group sideways in order of distance, so that near-equal values stay visible
gg = gg.sort_values(["aco", "kb"], kind="mergesort")
gg["dx"] = gg.groupby("aco").kb.transform(lambda v: np.linspace(-0.27, 0.27, len(v)) if len(v) > 1 else 0.0)
for i, r in enumerate(gg.itertuples()):
    gap = int(r.acss1_mapre1_gap_bases or 0) > 0
    axc.scatter((0 if r.aco else 1) + r.dx, r.kb / 1000, s=10, color=C_NEW if r.aco else C_GENE,
                ec=INK, lw=0.3, zorder=3, marker="D" if gap else "o")
axc.set_yscale("log")
axc.set_xlim(-0.6, 1.6)
axc.set_xticks([0, 1])
axc.set_xticklabels(["Spiny\nmice", "Other\nmuroids"])
axc.set_ylim(0.02, 5)
axc.set_yticks([0.03, 0.1, 0.3, 1, 3])
axc.set_yticklabels(["0.03", "0.1", "0.3", "1", "3"])
axc.set_ylabel(f"{gene('Acss1')} to {gene('Mapre1')} (Mb)")
panel_letter(fig, axc, "C", dx_mm=-12, dy_mm=2)

# ---------------- D: TOGA intact CST7 loci per assembly
axd = mm_axes(fig, 142, 30, 26, 28)
aco, oth = t[t.acomys == 1], t[t.acomys == 0]
for j, (s, col, dx) in enumerate(((aco, C_NEW, -0.18), (oth, C_GENE, 0.18))):
    for v in (0, 1, 2):
        axd.bar(v + dx, (s.cst7_intact_loci == v).sum(), width=0.34, color=col, ec=INK, lw=0.3)
axd.set_xticks([0, 1, 2])
axd.set_xlabel(f"Intact {gene('CST7')} loci")
axd.set_ylim(0, 72)
axd.set_ylabel("Assemblies")
axd.legend([Rectangle((0, 0), 1, 1, fc=C_NEW, ec=INK, lw=0.3), Rectangle((0, 0), 1, 1, fc=C_GENE, ec=INK, lw=0.3)],
           [f"spiny mice ({len(aco)})", f"other muroids ({len(oth)})"], loc="upper left", fontsize=5.5)
panel_letter(fig, axd, "D", dx_mm=-10, dy_mm=2)

audit_text(fig)
out = HERE / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = HERE.parents[1] / "site" / "assets" / "figures" / "spiny-mouse-cst7"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(out / "fig1.png", site / "fig1.png")
print("fig1 written")
