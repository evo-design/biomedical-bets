"""Figures 1 and 2 from results/ and numbers.json (no randomness)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "lrrn3-thymic-emigrants"
N = json.load(open(A / "numbers.json"))
CCOL = {"onek1k": PAL["blue"], "aida": PAL["magenta"]}
CLAB = {"onek1k": "OneK1K", "aida": "AIDA"}
GENERIC = ["CCR7", "SELL", "LEF1", "TCF7"]


def cellmark(ax, x, y, r, fc, n_dots):
    ax.add_patch(Circle((x, y), r, fc=fc, ec=PAL["ink2"], lw=0.5))
    ang = np.linspace(0, 2 * np.pi, n_dots, endpoint=False) + 0.4
    for a in ang:
        ax.scatter(x + 0.55 * r * np.cos(a), y + 0.55 * r * np.sin(a), s=2.2, color=PAL["violet"], lw=0, zorder=3)


def arrow(ax, x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=PAL["ink2"]))


def fig1():
    fig = new_figure(64)
    y0, h = 14, 40
    # ------------------------------------------------------------ A: schematic
    ax = mm_axes(fig, 1, 4, 34, 56)
    ax.set_xlim(0, 34)
    ax.set_ylim(0, 56)
    ax.axis("off")
    ax.add_patch(Ellipse((7, 45), 11, 8, fc=PAL["sage_light"], ec=PAL["ink2"], lw=0.5))
    ax.text(7, 45, "Thymus", ha="center", va="center", fontsize=5.5)
    cellmark(ax, 7, 30, 3.2, PAL["violet_light"], 6)
    arrow(ax, 7, 40.5, 7, 33.8)
    ax.text(12, 30, "Recent emigrant\nCD31, " + gene("SOX4") + ", " + gene("TOX") + "\n" + gene("LRRN3") + " higher",
            va="center", fontsize=5.5)
    cellmark(ax, 7, 14, 3.2, PAL["faint"], 2)
    arrow(ax, 7, 26.2, 7, 17.8)
    ax.text(12, 14, "Mature naive\nCD4 T cell", va="center", fontsize=5.5)
    ax.text(1, 3.5, "Thymic output falls with age", fontsize=5.5)
    panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-2)

    # ------------------------------------------------------------ B: co-detection against detection-matched genes
    hb, gap = 17, 6
    for k, c in enumerate(["aida", "onek1k"]):
        axb = mm_axes(fig, 44, y0 + k * (hb + gap), 30, hb)
        style_axes(axb)
        T = pd.read_csv(R / f"{c}_matched_genes.tsv.gz", sep="\t")
        bins = np.linspace(-0.6, 0.8, 57)
        axb.hist(T.logor.clip(-0.6, 0.8), bins=bins, color=PAL["mid2"], lw=0)
        lv = N[c]["logor_rte5"]
        axb.axvline(lv, color=CCOL[c], lw=1.0)
        ymax = axb.get_ylim()[1]
        axb.text(lv + 0.03, ymax * 0.82, gene("LRRN3"), fontsize=5.5, va="center")
        for gname in GENERIC:
            axb.plot([N[c]["ref"][gname]] * 2, [0, ymax * 0.18], color=PAL["ink2"], lw=0.6)
        axb.set_xlim(-0.6, 0.8)
        axb.set_ylim(0, ymax)
        axb.set_yticks([])
        axb.spines["left"].set_visible(False)
        axb.text(-0.58, ymax * 0.82, CLAB[c], fontsize=5.5, va="center")
        if k == 0:
            axb.set_xlabel("Co-detection with RTE markers\n(log odds ratio)")
        else:
            axb.set_xticklabels([])
            panel_letter(fig, axb, "B", dx_mm=-4)

    # ------------------------------------------------------------ C: CD31 protein (Hao 2021)
    axc = mm_axes(fig, 92, y0, 20, h)
    style_axes(axc)
    hg = N["hao"]["cd31"]["genes"]
    order = ["LRRN3"] + GENERIC
    vals = [N["hao"]["cd31"]["logor"]] + [hg[g] for g in GENERIC]
    for i, (gname, v) in enumerate(zip(order, vals)):
        y = len(order) - 1 - i
        axc.scatter([v], [y], s=14 if i == 0 else 9, color=PAL["violet"] if i == 0 else PAL["ink2"], lw=0, zorder=3)
    hd = pd.read_csv(R / "hao_donors.tsv", sep="\t")
    dv = np.sort(hd[hd.marker == "cd31"].logor.values)
    axc.scatter(dv, len(order) - 1 + np.linspace(-0.22, 0.22, len(dv)), s=3, color=PAL["violet_mid"], lw=0, zorder=2)
    axc.plot([N["hao"]["cd31"]["lo"], N["hao"]["cd31"]["hi"]], [len(order) - 1] * 2, color=PAL["violet"], lw=0.9)
    axc.axvline(0, color=INK, lw=0.4, ls=(0, (2, 2)))
    axc.set_yticks(range(len(order))[::-1], [gene(g) for g in order])
    axc.set_ylim(-0.6, len(order) - 0.4)
    axc.set_xlabel("CD31 protein high vs low\n(log odds ratio)")
    panel_letter(fig, axc, "C", dx_mm=-11)

    # ------------------------------------------------------------ D: sorted CD31+ vs CD31- naive CD4 (GSE72400)
    axd = mm_axes(fig, 120, y0, 25, h)
    style_axes(axd)
    p = pd.read_csv(R / "gse72400_pairs.tsv", sep="\t")
    genes = ["LRRN3", "SOX4", "PTK7", "CR2"] + GENERIC
    for i, gname in enumerate(genes):
        for grp, dx, col in [("HC", -0.17, PAL["violet"]), ("Tx", 0.17, PAL["peach"])]:
            v = p[(p.group == grp) & (p.gene == gname)].log2fc.values
            axd.scatter(i + dx + np.linspace(-0.05, 0.05, len(v)), v, s=4, color=col, lw=0, zorder=3)
            axd.plot([i + dx - 0.12, i + dx + 0.12], [v.mean()] * 2, color=INK, lw=0.7, zorder=4)
    axd.axhline(0, color=INK, lw=0.4, ls=(0, (2, 2)))
    axd.set_xticks(range(len(genes)), [gene(g) for g in genes], rotation=60, ha="right", rotation_mode="anchor",
                   fontsize=5.5)
    axd.set_xlim(-0.6, len(genes) - 0.4)
    axd.set_ylabel("Sorted CD31+ vs CD31− (log2)")
    axd.scatter([3.4], [2.3], s=5, color=PAL["violet"], lw=0)
    axd.text(3.7, 2.3, "Healthy", fontsize=5.5, va="center")
    axd.scatter([3.4], [2.05], s=5, color=PAL["peach"], lw=0)
    axd.text(3.7, 2.05, "Thymectomized", fontsize=5.5, va="center")
    panel_letter(fig, axd, "D", dx_mm=-10)

    # ------------------------------------------------------------ E: cord blood vs adults (GSE157007)
    axe = mm_axes(fig, 159, y0, 12, h)
    style_axes(axe)
    g = pd.read_csv(R / "gse157007_samples.tsv", sep="\t")
    gcol = {"Cord": PAL["sage"], "Young": PAL["blue"], "Old": PAL["violet"], "Frail": PAL["magenta"]}
    for i, grp in enumerate(["Cord", "Young", "Old", "Frail"]):
        v = np.sort(g[g.group == grp].per10k.values)
        axe.scatter(i + np.linspace(-0.15, 0.15, len(v)) if len(v) > 1 else [i], v, s=6, color=gcol[grp], lw=0,
                    zorder=3)
        axe.plot([i - 0.28, i + 0.28], [v.mean()] * 2, color=INK, lw=0.7)
    axe.set_yscale("log")
    axe.set_yticks([0.01, 0.1, 1], ["0.01", "0.1", "1"])
    axe.minorticks_off()
    axe.set_xticks(range(4), ["Cord", "Young", "Old", "Frail"], rotation=45, ha="right", rotation_mode="anchor")
    axe.set_xlim(-0.6, 3.6)
    axe.set_ylabel(gene("LRRN3") + " per 10,000 counts")
    panel_letter(fig, axe, "E", dx_mm=-10)
    audit_text(fig)
    save(fig, str(F / "fig1"))


def fig2():
    fig = new_figure(58)
    y0, h = 14, 38
    # ------------------------------------------------------------ A, B: per-donor naive CD4 LRRN3 vs age and RTE content
    don = {c: pd.read_csv(R / f"{c}_donors.tsv", sep="\t") for c in ["onek1k", "aida"]}
    axa = mm_axes(fig, 12, y0, 30, h)
    style_axes(axa)
    for c in ["onek1k", "aida"]:
        d = don[c]
        axa.scatter(d.age, d.y_naive, s=1.5, color=CCOL[c], lw=0, alpha=0.5, rasterized=True)
        b = np.polyfit(d.age, d.y_naive, 1)
        xx = np.array([d.age.min(), d.age.max()])
        axa.plot(xx, np.polyval(b, xx), color=CCOL[c], lw=0.9)
    axa.set_xlabel("Donor age (years)")
    axa.set_ylabel(gene("LRRN3") + " in naive CD4 cells\n(log2 CPM + 1)")
    axa.text(0.98, 0.98, "OneK1K", transform=axa.transAxes, ha="right", va="top", fontsize=5.5)
    axa.text(0.98, 0.90, "AIDA", transform=axa.transAxes, ha="right", va="top", fontsize=5.5)
    axa.scatter([0.70], [0.965], s=5, color=CCOL["onek1k"], transform=axa.transAxes, lw=0, clip_on=False)
    axa.scatter([0.75], [0.885], s=5, color=CCOL["aida"], transform=axa.transAxes, lw=0, clip_on=False)
    panel_letter(fig, axa, "A", dx_mm=-11)

    axb = mm_axes(fig, 56, y0, 30, h)
    style_axes(axb)
    for c in ["onek1k", "aida"]:
        d = don[c]
        axb.scatter(100 * d.rte_frac, d.y_naive, s=1.5, color=CCOL[c], lw=0, alpha=0.5, rasterized=True)
        b = np.polyfit(100 * d.rte_frac, d.y_naive, 1)
        xx = 100 * np.array([d.rte_frac.min(), d.rte_frac.max()])
        axb.plot(xx, np.polyval(b, xx), color=CCOL[c], lw=0.9)
    axb.set_xlabel("Marker-positive naive CD4 cells (%)")
    axb.set_ylabel(gene("LRRN3") + " in naive CD4 cells\n(log2 CPM + 1)")
    panel_letter(fig, axb, "B", dx_mm=-11)

    # ------------------------------------------------------------ C: donor RTE content, t statistics
    axc = mm_axes(fig, 100, y0, 30, h)
    style_axes(axc)
    models = [("t_rte_naive", "Naive CD4,\nall cells"), ("t_rte_naive_rteneg", "Naive CD4,\nmarker-negative"),
              ("t_rte_pbmc", "Whole PBMC")]
    for i, (k, _) in enumerate(models):
        for j, c in enumerate(["onek1k", "aida"]):
            axc.bar(i + (j - 0.5) * 0.36, N[c][k], width=0.34, color=CCOL[c], lw=0)
    axc.axhline(1.96, color=INK, lw=0.4, ls=(0, (2, 2)))
    axc.axhline(0, color=INK, lw=0.4)
    axc.set_xticks(range(len(models)), [m[1] for m in models], rotation=45, ha="right", rotation_mode="anchor",
                   fontsize=5.5)
    axc.set_xlim(-0.6, len(models) - 0.4)
    axc.set_ylabel("Donor marker-positive share, t")
    panel_letter(fig, axc, "C", dx_mm=-10)

    # ------------------------------------------------------------ D: the age decline that RTE content leaves
    axd = mm_axes(fig, 142, y0, 28, h)
    style_axes(axd)
    rows = [("age_t", "All naive\nCD4 cells"), ("age_t_rteneg", "Marker-negative\ncells"),
            ("t_age_naive_with_rte", "Adjusted for\nmarker share")]
    for i, (k, _) in enumerate(rows):
        for j, c in enumerate(["onek1k", "aida"]):
            axd.bar(i + (j - 0.5) * 0.36, N[c][k], width=0.34, color=CCOL[c], lw=0)
    axd.axhline(-1.96, color=INK, lw=0.4, ls=(0, (2, 2)))
    axd.axhline(0, color=INK, lw=0.4)
    axd.set_xticks(range(len(rows)), [r[1] for r in rows], rotation=45, ha="right", rotation_mode="anchor",
                   fontsize=5.5)
    axd.set_xlim(-0.6, len(rows) - 0.4)
    axd.set_ylabel("Age, t")
    panel_letter(fig, axd, "D", dx_mm=-10)
    audit_text(fig)
    save(fig, str(F / "fig2"))


if __name__ == "__main__":
    F.mkdir(exist_ok=True)
    fig1()
    fig2()
    SITE.mkdir(parents=True, exist_ok=True)
    for k in ["fig1", "fig2"]:
        shutil.copy(F / f"{k}.png", SITE / f"{k}.png")
    print("figures written")
