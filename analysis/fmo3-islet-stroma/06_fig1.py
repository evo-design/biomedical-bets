"""Figure 1 from results/ and numbers.json (no network, no randomness)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "fmo3-islet-stroma"
N = json.load(open(A / "numbers.json"))
STEL, BETA, OTHER = PAL["magenta"], PAL["blue"], PAL["mid"]
LT = 0.1  # symlog linear threshold (CPM)


def symlog(ax, top):
    ax.set_yscale("symlog", linthresh=LT, linscale=0.6)
    ax.set_ylim(-0.02, top)
    ticks = [0, 0.1, 1, 10, 100]
    ax.set_yticks([t for t in ticks if t <= top])
    ax.set_yticklabels([("0" if t == 0 else f"{t:g}") for t in ticks if t <= top])
    ax.yaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())


def schematic(ax):
    ax.set_xlim(0, 60)
    ax.set_ylim(0, 40)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.add_patch(Ellipse((24, 21), 40, 30, fc=PAL["faint"], ec=PAL["mid"], lw=0.5))
    rng = np.random.default_rng(3)
    pts = []
    for _ in range(400):
        x, y = rng.uniform(6, 42), rng.uniform(8, 34)
        if ((x - 24) / 17) ** 2 + ((y - 21) / 12) ** 2 < 1 and all((x - a) ** 2 + (y - b) ** 2 > 14 for a, b in pts):
            pts.append((x, y))
    for k, (x, y) in enumerate(pts):
        col = PAL["blue_light"] if k % 5 else PAL["violet_light"]
        ax.add_patch(Circle((x, y), 1.75, fc=col, ec=PAL["blue"] if k % 5 else PAL["violet_mid"], lw=0.4))
    # a capillary with stellate (fibroblast-like) cells along it
    t = np.linspace(0, 1, 50)
    cx, cy = 6 + 36 * t, 6 + 30 * t + 3 * np.sin(6 * t)
    ax.plot(cx, cy, color=PAL["peach"], lw=2.2, solid_capstyle="round", zorder=3)
    for tt in [0.2, 0.55, 0.85]:
        i = int(tt * 49)
        x, y = cx[i] + 2.2, cy[i] - 1.2
        ax.add_patch(Ellipse((x, y), 6.5, 1.8, angle=48, fc=PAL["magenta_light"], ec=STEL, lw=0.5, zorder=4))
        for dx, dy in [(-0.8, -0.6), (0.4, 0.3), (1.2, 1.0)]:
            ax.add_patch(Circle((x + dx, y + dy), 0.35, fc=STEL, ec="none", zorder=5))
    beta = [p for k, p in enumerate(pts) if k % 5]
    bx, by = max(beta, key=lambda p: p[0] + 0.3 * p[1])
    i = int(0.85 * 49)
    sx, sy = cx[i] + 2.2, cy[i] - 1.2
    i = int(0.05 * 49)
    kx, ky = cx[i], cy[i]
    ax.text(50, 19, "Beta cells", ha="left", va="center", fontsize=6)
    ax.plot([bx + 1.6, 49.3], [by, 19], color=INK, lw=0.4)
    ax.text(50, 33, "Stellate cells", ha="left", va="center", fontsize=6)
    ax.text(50, 29.4, "with " + gene("FMO3") + " RNA", ha="left", va="center", fontsize=6)
    ax.plot([sx + 2.5, 49.3], [sy + 1.5, 32], color=INK, lw=0.4)
    ax.text(50, 7, "Capillary", ha="left", va="center", fontsize=6)
    ax.plot([kx + 1.0, 49.3], [ky, 7], color=INK, lw=0.4)


def fig1():
    fig = new_figure(104)
    # A: schematic
    ax = mm_axes(fig, 2, 56, 56, 40)
    schematic(ax)
    panel_letter(fig, ax, "A", dx_mm=0, dy_mm=0)

    # B: 48-donor atlas, pooled FMO3 CPM by cell type (bars) with HPAP (open circles)
    ax = mm_axes(fig, 80, 60, 38, 36)
    style_axes(ax)
    order = ["stellate", "delta", "immune", "endothelial", "acinar", "ductal", "gamma", "alpha", "beta"]
    names = {"stellate": "Stellate", "delta": "Delta", "immune": "Immune", "endothelial": "Endothelial",
             "acinar": "Acinar", "ductal": "Ductal", "gamma": "PP (gamma)", "alpha": "Alpha", "beta": "Beta"}
    y = np.arange(len(order))[::-1]
    v48 = [N["islet48"][c]["FMO3_cpm"] for c in order]
    vh = [N["hpap"].get(c, {}).get("FMO3_cpm", np.nan) for c in order]
    cols = [STEL if c == "stellate" else (BETA if c == "beta" else OTHER) for c in order]
    ax.barh(y, v48, color=cols, height=0.7, lw=0)
    ax.scatter(vh, y, s=9, facecolor="white", edgecolor=INK, lw=0.5, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([names[c] for c in order])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 4.2)
    ax.set_xlabel(gene("FMO3") + " counts per million")
    panel_letter(fig, ax, "B", dx_mm=-19, dy_mm=1)

    # C: per-donor stellate vs beta, both atlases (slope plot, symlog)
    ax = mm_axes(fig, 135, 60, 33, 36)
    style_axes(ax)
    dp = pd.read_csv(R / "donor_pairs.tsv", sep="\t")
    for k, (ds, g) in enumerate(dp.groupby("dataset", sort=False)):
        x0 = 0 if ds == "islet48" else 2.4
        jit = np.linspace(-0.25, 0.25, len(g))
        for j, (_, r) in enumerate(g.sort_values("stellate_FMO3_cpm").iterrows()):
            ax.plot([x0 + jit[j] * 0.3, x0 + 1 + jit[j] * 0.3], [r.beta_FMO3_cpm, r.stellate_FMO3_cpm], color=PAL["light"],
                    lw=0.4, zorder=1)
        ax.scatter(x0 + jit * 0.3, g.sort_values("stellate_FMO3_cpm").beta_FMO3_cpm, s=4, color=BETA, lw=0, zorder=2)
        ax.scatter(x0 + 1 + jit * 0.3, g.sort_values("stellate_FMO3_cpm").stellate_FMO3_cpm, s=4, color=STEL, lw=0, zorder=2)
    symlog(ax, 100)  # HPAP stellate maximum is 66 CPM
    ax.set_xticks([0, 1, 2.4, 3.4])
    ax.set_xticklabels(["Beta", "Stellate", "Beta", "Stellate"], rotation=90)
    ax.set_xlim(-0.5, 3.9)
    ax.text(0.5, 1.0, "48 donors", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6)
    ax.text(2.9, 1.0, "HPAP", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6)
    ax.set_ylabel(gene("FMO3") + " counts per million")
    panel_letter(fig, ax, "C", dx_mm=-11, dy_mm=1)

    # D: six islet datasets, mean per-cell CPM in stellate and beta cells
    ax = mm_axes(fig, 13, 12, 50, 32)
    style_axes(ax)
    rep = N["replication"]
    labs = [("islet48", "48 donors"), ("hpap", "HPAP"), ("segerstolpe", "Segerstolpe"), ("muraro", "Muraro"),
            ("enge", "Enge"), ("lawlor", "Lawlor")]
    cell = pd.read_csv(R / "celltypes.tsv", sep="\t").set_index(["dataset", "cell_type"])
    for i, (k, lab) in enumerate(labs):
        if k in rep:
            s, b = rep[k]["stellate_FMO3_meancpm"], rep[k]["beta_FMO3_meancpm"]
        else:
            s, b = cell.loc[(k, "stellate"), "FMO3_meancpm"], cell.loc[(k, "beta"), "FMO3_meancpm"]
        ax.bar(i - 0.19, b, width=0.36, color=BETA, lw=0)
        ax.bar(i + 0.19, s, width=0.36, color=STEL, lw=0)
    symlog(ax, 40)
    ax.set_xticks(range(len(labs)))
    ax.set_xticklabels([l for _, l in labs], rotation=40, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(labs) - 0.4)
    ax.set_ylabel("Mean per cell (CPM)")
    ax.bar([0], [0], color=BETA, label="Beta")
    ax.bar([0], [0], color=STEL, label="Stellate")
    ax.legend(loc="upper left", fontsize=6, ncol=2, bbox_to_anchor=(0.0, 1.08))
    panel_letter(fig, ax, "D", dx_mm=-12, dy_mm=1)

    # E: whole-pancreas nuclei, per donor
    ax = mm_axes(fig, 80, 12, 30, 32)
    style_axes(ax)
    td = pd.read_csv(R / "tosti_donors.tsv", sep="\t").sort_values("stellate_cpm")
    jit = np.linspace(-0.12, 0.12, len(td))
    for j, (_, r) in enumerate(td.iterrows()):
        ax.plot([0 + jit[j], 1 + jit[j]], [r.beta_cpm, r.stellate_cpm], color=PAL["light"], lw=0.5, zorder=1)
    ax.scatter(jit, td.beta_cpm, s=8, color=BETA, lw=0, zorder=2)
    ax.scatter(1 + jit, td.stellate_cpm, s=8, color=STEL, lw=0, zorder=2)
    symlog(ax, 60)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Beta", "Activated\nstellate"])
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylabel("Counts per million")
    panel_letter(fig, ax, "E", dx_mm=-12, dy_mm=1)

    # F: FMO1 and FMO3 in beta and stellate cells, human vs mouse (pooled CPM)
    ax = mm_axes(fig, 127, 12, 41, 32)
    style_axes(ax)
    groups = [("Human\nbeta", N["islet48"]["beta"]), ("Human\nstellate", N["islet48"]["stellate"]),
              ("Mouse\nbeta", N["tms_mouse"]["beta"]), ("Mouse\nstellate", N["tms_mouse"]["stellate"])]
    for i, (lab, d) in enumerate(groups):
        ax.bar(i - 0.19, d["FMO3_cpm"], width=0.36, color=PAL["ink2"], lw=0)
        ax.bar(i + 0.19, d["FMO1_cpm"], width=0.36, color=PAL["mid"], lw=0)
    symlog(ax, 400)
    ax.set_xticks(range(4))
    ax.set_xticklabels([g for g, _ in groups])
    ax.set_xlim(-0.6, 3.6)
    ax.set_ylabel("Counts per million")
    ax.bar([0], [0], color=PAL["ink2"], label="FMO3")
    ax.bar([0], [0], color=PAL["mid"], label="FMO1")
    h, l = ax.get_legend_handles_labels()
    ax.legend(h, [gene("FMO3"), gene("FMO1")], loc="upper left", fontsize=6, ncol=2, bbox_to_anchor=(0.0, 1.08))
    panel_letter(fig, ax, "F", dx_mm=-12, dy_mm=1)

    audit_text(fig)
    save(fig, str(F / "fig1"))


fig1()
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(F / "fig1.png", SITE / "fig1.png")
print("wrote fig1")
