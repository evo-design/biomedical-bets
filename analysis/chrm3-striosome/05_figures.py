"""Figures 1 and 2 from results/ and numbers.json (no network, no randomness)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import NullFormatter

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "chrm3-striosome"
N = json.load(open(A / "numbers.json"))
COHORTS = [("GSE225158", "GSE225158"), ("GSE327450_caudate", "GSE327450\ncaudate"), ("SEAAD10X", "SEA-AD\ncaudate")]
COL = {("D1", "matrix"): PAL["blue"], ("D1", "striosome"): PAL["magenta"],
       ("D2", "matrix"): PAL["blue_light"], ("D2", "striosome"): PAL["magenta_light"]}


def slopes(ax, x0, m, s, color_up=PAL["ink2"]):
    for a, b in zip(m, s):
        ax.plot([x0, x0 + 1], [a, b], color=PAL["mid"], lw=0.4, zorder=1)
    ax.scatter(np.full(len(m), x0), m, s=5, color=COL[("D1", "matrix")], lw=0, zorder=2)
    ax.scatter(np.full(len(s), x0 + 1), s, s=5, color=COL[("D1", "striosome")], lw=0, zorder=2)


def fig1():
    fig = new_figure(60)
    g = pd.read_csv(R / "cohort_groups.tsv", sep="\t")
    # ---------------------------------------------------------------- A: CPM by class and compartment
    ax = mm_axes(fig, 14, 10, 50, 44)
    style_axes(ax, grid=True)
    w = 0.2
    keys = [("D1", "matrix"), ("D1", "striosome"), ("D2", "matrix"), ("D2", "striosome")]
    for j, k in enumerate(keys):
        v = [g[(g.cohort == c) & (g.cls == k[0]) & (g.comp == k[1])].cpm.iloc[0] for c, _ in COHORTS]
        ax.bar(np.arange(3) + (j - 1.5) * w, v, width=w, color=COL[k], lw=0, label=f"{k[0]} {k[1]}")
    ax.set_yscale("log")
    ax.set_ylim(3, 4000)
    ax.set_yticks([10, 100, 1000])
    ax.set_yticklabels(["10", "100", "1,000"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xticks(range(3))
    ax.set_xticklabels([c[1] for c in COHORTS])
    ax.set_ylabel(gene("CHRM3") + " counts per million")
    ax.legend(loc="upper left", ncol=2, bbox_to_anchor=(0.0, 1.04), columnspacing=0.8, handlelength=1.0)
    ax.tick_params(axis="x", length=0)
    panel_letter(fig, ax, "A", dx_mm=-11)

    # ---------------------------------------------------------------- B: per-donor detection, D1 matrix vs striosome
    ax = mm_axes(fig, 80, 10, 46, 44)
    style_axes(ax, grid=True)
    d = pd.read_csv(R / "cohort_donors.tsv", sep="\t")
    for i, (c, lab) in enumerate(COHORTS):
        t = d[d.cohort == c]
        slopes(ax, 2.6 * i, 100 * t.det_M.to_numpy(), 100 * t.det_S.to_numpy())
    ax.set_xticks([0.5, 3.1, 5.7])
    ax.set_xticklabels([c[1] for c in COHORTS])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.5, 6.7)
    ax.set_ylim(0, 100)
    ax.set_ylabel("D1 nuclei with " + gene("CHRM3") + " (%)")
    ax.scatter([], [], s=6, color=COL[("D1", "matrix")], label="matrix")
    ax.scatter([], [], s=6, color=COL[("D1", "striosome")], label="striosome")
    ax.legend(loc="upper left", ncol=2, bbox_to_anchor=(0.0, 1.04), columnspacing=0.8, handletextpad=0.1)
    panel_letter(fig, ax, "B", dx_mm=-11)

    # ---------------------------------------------------------------- C: marker-defined compartments (no CHRM3 used)
    ax = mm_axes(fig, 140, 10, 28, 44)
    style_axes(ax, grid=True)
    mr = N["marker_rule"]
    x = np.arange(2)
    for j, (k, c, lab) in enumerate([("pct_matrix_like", COL[("D1", "matrix")], "matrix-like"),
                                     ("pct_strio_like", COL[("D1", "striosome")], "striosome-like")]):
        ax.bar(x + (j - 0.5) * 0.36, [mr[d][k] for d in ["GSE293075", "SEAAD10X"]], width=0.36, color=c, lw=0, label=lab)
    ax.set_xticks(x)
    ax.set_xticklabels(["GSE293075", "SEA-AD\ncaudate"])
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 100)
    ax.set_ylabel("D1 nuclei with " + gene("CHRM3") + " (%)")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.06), handlelength=1.0)
    panel_letter(fig, ax, "C", dx_mm=-11)
    audit_text(fig)
    save(fig, str(F / "fig1"))


def fig2():
    fig = new_figure(64)
    # ---------------------------------------------------------------- A: one section, territory and CHRM3+ D1 cells
    e = pd.read_csv(R / "xenium_section_example.tsv", sep="\t")
    ax = mm_axes(fig, 2, 2, 60, 52)
    ax.set_aspect("equal")
    ax.axis("off")
    base = e[e.cls != "other"]
    for sel, c in [(base.terr.isna(), PAL["light"]), (base.terr == 0, PAL["blue_light"]), (base.terr == 1, PAL["magenta"])]:
        b = base[sel]
        ax.scatter(b.x_um, b.y_um, s=0.5, color=c, lw=0, rasterized=True)
    pos = e[(e.cls == "D1") & (e.CHRM3 > 0)]
    ax.scatter(pos.x_um, pos.y_um, s=1.2, color=INK, lw=0, rasterized=True)
    x0, y0 = base.x_um.min(), base.y_um.min()
    ax.plot([x0, x0 + 1000], [y0 - 150, y0 - 150], color=INK, lw=0.8, solid_capstyle="butt")
    ax.text(x0 + 500, y0 - 250, "1 mm", ha="center", va="top", fontsize=6)
    for c, lab in [(PAL["magenta"], "striosome territory"), (PAL["blue_light"], "matrix territory"),
                   (INK, "D1 cell with " + gene("CHRM3"))]:
        ax.scatter([], [], s=8, color=c, label=lab)
    ax.legend(loc="lower right", bbox_to_anchor=(1.18, 0.0), handletextpad=0.1, borderaxespad=0.1)
    panel_letter(fig, ax, "A", dx_mm=2, dy_mm=4)

    # ---------------------------------------------------------------- B: per donor, D1 cells by territory
    ax = mm_axes(fig, 80, 13, 24, 44)
    style_axes(ax, grid=True)
    dn = pd.read_csv(R / "xenium_donors.tsv", sep="\t")
    slopes(ax, 0, 100 * dn.chrm3_m.to_numpy(), 100 * dn.chrm3_s.to_numpy())
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["matrix", "striosome"])
    ax.set_xlim(-0.4, 1.4)
    ax.set_ylim(0, 40)
    ax.set_ylabel("D1 cells with " + gene("CHRM3") + " (%)")
    ax.set_xlabel("Territory")
    panel_letter(fig, ax, "B", dx_mm=-11)

    # ---------------------------------------------------------------- C: territory ratio for CHRM3 and controls
    ax = mm_axes(fig, 122, 13, 20, 44)
    style_axes(ax, grid=True)
    xs = N["xenium"]
    items = [("D1_CHRM3", "D1 " + gene("CHRM3"), PAL["blue"]), ("D1_PDYN", "D1 " + gene("PDYN"), PAL["mid"]),
             ("D1_PDE10A", "D1 " + gene("PDE10A"), PAL["mid"]), ("D2_CHRM3", "D2 " + gene("CHRM3"), PAL["blue_light"])]
    yy = np.arange(len(items))[::-1]
    ax.barh(yy, [np.log2(xs[k]["ratio"]) for k, _, _ in items], color=[c for _, _, c in items], height=0.62, lw=0)
    ax.axvline(0, color=INK, lw=0.5)
    for y_, (k, _, _) in zip(yy, items):
        r = xs[k]["ratio"]
        ax.text(max(np.log2(r), 0) + 0.08, y_, f"{r:.2f}", va="center", ha="left", fontsize=6)
    ax.set_yticks(yy)
    ax.set_yticklabels([lab for _, lab, _ in items])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-1.5, 2)
    ax.set_xticks([-1, 0, 1, 2])
    ax.set_xticklabels(["0.5", "1", "2", "4"])
    ax.set_xlabel("Matrix / striosome\ndetection ratio")
    panel_letter(fig, ax, "C", dx_mm=-17)

    # ---------------------------------------------------------------- D: depth quintiles
    ax = mm_axes(fig, 152, 13, 17, 44)
    style_axes(ax, grid=True)
    q = pd.read_csv(R / "xenium_quintiles.tsv", sep="\t")
    ax.plot(q.quintile, 100 * q.matrix, color=COL[("D1", "matrix")], marker="o", ms=2.5, lw=0.8, label="matrix")
    ax.plot(q.quintile, 100 * q.striosome, color=COL[("D1", "striosome")], marker="o", ms=2.5, lw=0.8, label="striosome")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.04), handlelength=1.0, handletextpad=0.3)
    ax.set_xticks([1, 3, 5])
    ax.set_xlim(0.6, 5.4)
    ax.set_ylim(0, 25)
    ax.set_xlabel("Depth quintile")
    ax.set_ylabel("D1 cells with " + gene("CHRM3") + " (%)")
    panel_letter(fig, ax, "D", dx_mm=-10)
    audit_text(fig)
    save(fig, str(F / "fig2"))


if __name__ == "__main__":
    F.mkdir(exist_ok=True)
    SITE.mkdir(parents=True, exist_ok=True)
    fig1()
    fig2()
    for n in ["fig1.png", "fig2.png"]:
        shutil.copyfile(F / n, SITE / n)
