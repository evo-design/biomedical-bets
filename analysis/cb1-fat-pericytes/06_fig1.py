"""Figure 1: CNR1 RNA by cell type in human and mouse white fat (Emont et al. 2022, authors' labels).

Reads results/emont_units.tsv, results/emont_groups.tsv and numbers.json. Writes figures/fig1.{pdf,png} and the site copy.
"""

import shutil

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from common import FIG, MIN_NUCLEI, RES, SITE, A
from figstyle import PAL, INK, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes

U = pd.read_csv(RES / "emont_units.tsv", sep="\t")
V = pd.read_csv(RES / "emont_groups.tsv", sep="\t")


COL = {"adipocyte": PAL["peach"], "ASPC": PAL["sage"], "endothelial": PAL["blue"], "pericyte": PAL["violet"],
       "SMC": PAL["violet_mid"], "macrophage": PAL["dusty"]}
CELLS = ["adipocyte", "ASPC", "endothelial", "pericyte", "SMC", "macrophage"]
CLAB = {"adipocyte": "Adipocyte", "ASPC": "ASPC", "endothelial": "Endothelial", "pericyte": "Pericyte", "SMC": "Smooth muscle",
        "macrophage": "Macrophage"}
LINTHRESH = 1.0


def symlog(ax, top=1000):
    ax.set_yscale("symlog", linthresh=LINTHRESH, linscale=0.6)
    ax.set_ylim(-0.15, top)
    t = [v for v in [0, 1, 10, 100, 1000] if v <= top]
    ax.set_yticks(t)
    ax.set_yticklabels([f"{v:,}" for v in t])
    ax.yaxis.set_minor_locator(matplotlib_ticker.NullLocator())


import matplotlib.ticker as matplotlib_ticker  # noqa: E402

fig = new_figure(height_mm=104)

# ------------------------------------------------------------------ A: schematic
ax = mm_axes(fig, 2, 56, 46, 42)
ax.set_xlim(0, 46); ax.set_ylim(0, 42); ax.axis("off")
rng = np.random.default_rng(3)


def tissue(ax, x0, title, human):
    ax.text(x0 + 10, 40, title, ha="center", va="top", fontsize=7)
    # adipocytes
    for cx, cy in [(x0 + 4.5, 29), (x0 + 15.5, 29), (x0 + 4.5, 9), (x0 + 15.5, 9)]:
        ax.add_patch(mpatches.Circle((cx, cy), 5.6, fc=PAL["faint"], ec=PAL["peach"], lw=0.8))
        ax.add_patch(mpatches.Ellipse((cx + 3.6, cy - 2.6), 1.8, 1.1, fc=PAL["peach"], ec="none"))
        if not human:
            for _ in range(4):
                a, r = rng.uniform(0, 2 * np.pi), rng.uniform(0.5, 4.2)
                ax.add_patch(mpatches.Circle((cx + r * np.cos(a), cy + r * np.sin(a)), 0.45, fc=PAL["magenta"], ec="none"))
    # a small vessel between the adipocytes, with endothelial nuclei and a pericyte
    ax.add_patch(mpatches.FancyBboxPatch((x0 + 0.3, 17.6), 19.4, 2.8, boxstyle="round,pad=0,rounding_size=1.4",
                                         fc=PAL["blue_light"], ec=PAL["blue"], lw=0.6))
    for ex in [x0 + 4, x0 + 13]:
        ax.add_patch(mpatches.Ellipse((ex, 19), 2.6, 0.9, fc=PAL["blue"], ec="none"))
    ax.add_patch(mpatches.Ellipse((x0 + 9, 21.0), 4.2, 1.2, fc=PAL["violet"], ec="none"))
    if human:
        for px, py in [(x0 + 7.6, 21.9), (x0 + 9.0, 22.1), (x0 + 10.4, 21.9), (x0 + 8.3, 22.7), (x0 + 9.8, 22.7)]:
            ax.add_patch(mpatches.Circle((px, py), 0.45, fc=PAL["magenta"], ec="none"))
        for px, py in [(x0 + 4.0, 17.4), (x0 + 13.6, 17.3)]:
            ax.add_patch(mpatches.Circle((px, py), 0.45, fc=PAL["magenta"], ec="none"))


tissue(ax, 1.2, "Human", True)
tissue(ax, 24.8, "Mouse", False)
ax.add_patch(mpatches.Circle((2.2, 1.2), 0.45, fc=PAL["magenta"], ec="none"))
ax.text(3.2, 1.2, f"{gene('CNR1')} RNA", va="center", fontsize=6)
ax.add_patch(mpatches.Ellipse((19.5, 1.2), 2.6, 0.9, fc=PAL["violet"], ec="none"))
ax.text(21.2, 1.2, "Pericyte", va="center", fontsize=6)
ax.add_patch(mpatches.Ellipse((32.0, 1.2), 2.6, 0.9, fc=PAL["blue"], ec="none"))
ax.text(33.7, 1.2, "Endothelium", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-2)


# ------------------------------------------------------------------ B, C: CNR1 by cell type, donor units
def units_panel(x, y, w, h, sp, depots, letter, ylabel=True):
    ax = mm_axes(fig, x, y, w, h)
    style_axes(ax)
    for i, c in enumerate(CELLS):
        for j, d in enumerate(depots):
            v = U[(U.species == sp) & (U.depot == d) & (U.cell == c) & (U.n_nuclei >= MIN_NUCLEI)].cpm.to_numpy()
            if len(v) == 0:
                continue
            xs = i + (j - 0.5) * 0.36 + np.linspace(-0.08, 0.08, len(v))
            ax.scatter(xs, np.sort(v), s=5, lw=0.5, zorder=3,
                       fc=COL[c] if j == 0 else "white", ec=COL[c])
            m = np.median(v)
            ax.plot([i + (j - 0.5) * 0.36 - 0.14, i + (j - 0.5) * 0.36 + 0.14], [m, m], color=INK, lw=0.8, zorder=4)
    symlog(ax)
    ax.set_xlim(-0.6, len(CELLS) - 0.4)
    ax.set_xticks(range(len(CELLS)))
    ax.set_xticklabels([CLAB[c] for c in CELLS], rotation=35, ha="right", rotation_mode="anchor")
    if ylabel:
        ax.set_ylabel(f"{gene('CNR1')} CPM per donor unit")
    ax.text(0.02, 1.0, "Human" if sp == "Hs" else "Mouse", transform=ax.transAxes, ha="left", va="top", fontsize=7)
    # depot legend, below the species label, clear of the data
    lx, ly = 0.04, 0.85
    ax.scatter([lx], [ly], transform=ax.transAxes, s=6, fc=PAL["mid"], ec=PAL["mid"], lw=0.5, clip_on=False)
    ax.text(lx + 0.035, ly, depots[0], transform=ax.transAxes, va="center", fontsize=6)
    ax.scatter([lx + 0.19], [ly], transform=ax.transAxes, s=6, fc="white", ec=PAL["ink2"], lw=0.5, clip_on=False)
    ax.text(lx + 0.225, ly, depots[1], transform=ax.transAxes, va="center", fontsize=6)
    panel_letter(fig, ax, letter)
    return ax


units_panel(62, 66, 48, 32, "Hs", ["SAT", "VAT"], "B")
units_panel(121, 66, 48, 32, "Mm", ["ING", "PG"], "C", ylabel=False)


# ------------------------------------------------------------------ D: paired adipocyte vs endothelial per donor
def pairs(ax, sp, depot, title, ylabel):
    style_axes(ax)
    x = U[(U.species == sp) & (U.depot == depot) & (U.n_nuclei >= MIN_NUCLEI)]
    p = x.pivot_table(index="donor", columns="cell", values="cpm")[["adipocyte", "endothelial"]].dropna()
    for _, r in p.iterrows():
        ax.plot([0, 1], [r.adipocyte, r.endothelial], color=PAL["mid"], lw=0.5, zorder=2)
    ax.scatter(np.zeros(len(p)), p.adipocyte, s=5, fc=COL["adipocyte"], ec="none", zorder=3)
    ax.scatter(np.ones(len(p)), p.endothelial, s=5, fc=COL["endothelial"], ec="none", zorder=3)
    symlog(ax, top=200)
    ax.set_xlim(-0.35, 1.35)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Adip.", "Endo."])
    ax.set_title(title, fontsize=6, pad=2)
    if ylabel:
        ax.set_ylabel(f"{gene('CNR1')} CPM")
    else:
        ax.set_yticklabels([])


xs = [12, 30, 48, 66]
for k, (sp, d, t) in enumerate([("Hs", "SAT", "Human SAT"), ("Hs", "VAT", "Human VAT"), ("Mm", "ING", "Mouse ING"),
                                 ("Mm", "PG", "Mouse PG")]):
    ax = mm_axes(fig, xs[k], 13, 14, 32)
    pairs(ax, sp, d, t, ylabel=(k == 0))
    if k == 0:
        panel_letter(fig, ax, "D")

# ------------------------------------------------------------------ E: detection by vascular subtype, human vs mouse
ax = mm_axes(fig, 120, 13, 49, 32)
style_axes(ax)
G = ["adipocyte", "arteriolar endothelium", "venular endothelium", "stalk endothelium", "pericyte", "smooth muscle"]
GL = ["Adipocyte", "Arteriolar endothelium", "Venular endothelium", "Stalk endothelium", "Pericyte", "Smooth muscle"]
GC = [COL["adipocyte"], COL["endothelial"], COL["endothelial"], COL["endothelial"], COL["pericyte"], COL["SMC"]]
for i, g in enumerate(G):
    for j, sp in enumerate(["Hs", "Mm"]):
        r = V[(V.species == sp) & (V.depot == "all") & (V.group == g)].iloc[0]
        yy = len(G) - 1 - i + (0.18 if j == 0 else -0.18)
        ax.barh(yy, 100 * r.detection, height=0.34, color=GC[i] if j == 0 else "white", ec=GC[i], lw=0.6)
ax.set_yticks(range(len(G)))
ax.set_yticklabels(GL[::-1])
ax.set_xlim(0, 35)
ax.set_xlabel(f"Nuclei with {gene('CNR1')} RNA (%)")
ax.add_patch(mpatches.Rectangle((0.6, 0.12), 0.05, 0.06, transform=ax.transAxes, fc=PAL["mid"], ec=PAL["ink2"], lw=0.5))
ax.text(0.68, 0.15, "Human", transform=ax.transAxes, va="center", fontsize=6)
ax.add_patch(mpatches.Rectangle((0.6, 0.03), 0.05, 0.06, transform=ax.transAxes, fc="white", ec=PAL["ink2"], lw=0.5))
ax.text(0.68, 0.06, "Mouse", transform=ax.transAxes, va="center", fontsize=6)
panel_letter(fig, ax, "E", dx_mm=-30)

audit_text(fig)
save(fig, str(FIG / "fig1"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
