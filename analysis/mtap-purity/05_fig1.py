#!/usr/bin/env python3
"""Figure 1: in MTAP-deleted tumours, leftover MTAP RNA tracks benign-cell content. Reads results/ and numbers.json."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import FIG, HERE, RES, SITE  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
S = json.load(open(RES / "stats.json"))
DEL, NEU, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]


def schematic(ax):
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    rng = np.random.default_rng(3)
    for x0, frac_benign, label in [(2, 0.15, "High purity"), (52, 0.6, "Low purity")]:
        ax.add_patch(FancyBboxPatch((x0, 34), 44, 56, boxstyle="round,pad=0,rounding_size=4", fc=PAL["faint"], ec=PAL["mid"], lw=0.5))
        pts = []
        while len(pts) < 26:
            p = rng.uniform([x0 + 5, 38], [x0 + 39, 86])
            if all(np.hypot(*(p - q)) > 6.6 for q in pts):
                pts.append(p)
        nb = int(round(frac_benign * len(pts)))
        for i, p in enumerate(pts):
            if i < nb:
                ax.add_patch(Circle(p, 2.2, fc=NEU, ec="none"))
            else:
                ax.add_patch(Circle(p, 3.0, fc="white", ec=DEL, lw=0.6))
        ax.text(x0 + 22, 93, label, ha="center", va="bottom", fontsize=6)
        # bulk MTAP RNA bar
        ax.add_patch(FancyBboxPatch((x0 + 4, 18), 36, 6, boxstyle="square,pad=0", fc="white", ec=PAL["mid"], lw=0.4))
        ax.add_patch(FancyBboxPatch((x0 + 4, 18), 36 * (0.06 + 0.55 * frac_benign), 6, boxstyle="square,pad=0", fc=NEU, ec="none"))
    ax.text(50, 9, f"Bulk {gene('MTAP')} RNA in a deleted tumor", ha="center", va="center", fontsize=6)
    ax.add_patch(Circle((6, 1.5), 2.6, fc="white", ec=DEL, lw=0.6))
    ax.text(10, 1.5, "Cancer cell, both copies lost", va="center", fontsize=5.5)
    ax.add_patch(Circle((62, 1.5), 1.9, fc=NEU, ec="none"))
    ax.text(65, 1.5, "Benign cell", va="center", fontsize=5.5)


def forest(ax):
    H, L = S["headline"], S["leukocyte"]
    rows = [("MTAP", H["MTAP"], DEL), ("MTAP, without GBM", H["MTAP_without_GBM"], DEL),
            ("MTAP, ABSOLUTE called", H["MTAP_called_only"], DEL), ("MTAP, purity ≥ 0.5", H["MTAP_purity_ge_0.5"], DEL),
            ("CDKN2A", H["CDKN2A"], PAL["violet"]), ("RPLP0", H["RPLP0"], GREY),
            ("MTAP", L["MTAP"], DEL), ("MTAP, without GBM", L["MTAP_without_GBM"], DEL), ("RPLP0", L["RPLP0"], GREY)]
    ys = [9, 8, 7, 6, 5, 4, 2, 1, 0]
    for (lab, f, c), y in zip(rows, ys):
        ax.plot([f["lo"], f["hi"]], [y, y], color=c, lw=0.9, solid_capstyle="butt")
        ax.plot(f["interaction"], y, "o", ms=3, color=c, mec="none")
    ax.axvline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
    ax.set_yticks(ys)
    labs = []
    for lab, _, _ in rows:
        g = lab.split(",")[0]
        rest = lab[len(g):]
        labs.append(gene(g) + rest)
    ax.set_yticklabels(labs)
    ax.set_ylim(-0.7, 10.7)
    ax.set_xlim(-0.55, 0.55)
    ax.set_xticks([-0.4, -0.2, 0, 0.2, 0.4])
    ax.set_xlabel("Deleted minus neutral slope\n(log2 RNA per 10 points)")
    ax.text(0.53, 10.1, "Purity", ha="right", va="center", fontsize=6)
    ax.text(0.53, 3.1, "Leukocyte fraction", ha="right", va="center", fontsize=6)
    ax.axhline(3.6, color=PAL["light"], lw=0.5)
    ax.tick_params(axis="y", length=0)


def per_type(ax):
    pt = pd.read_csv(RES / "per_type_interaction.tsv", sep="\t").sort_values("interaction", ascending=False).reset_index(drop=True)
    for i, r_ in pt.iterrows():
        c = DEL if r_["n_del"] >= 20 else GREY
        ax.plot([max(r_["lo"], -1.6), min(r_["hi"], 1.0)], [i, i], color=c, lw=0.7, solid_capstyle="butt")
        ax.plot(min(max(r_["interaction"], -1.6), 1.0), i, "o", ms=2.4, color=c, mec="none")
        ax.text(1.12, i, f"{int(r_['n_del'])}", va="center", ha="right", fontsize=5)
    ax.axvline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
    ax.axvline(N["mtap"], color=DEL, lw=0.5, alpha=0.6)
    ax.set_yticks(range(len(pt)))
    ax.set_yticklabels(pt["type"], fontsize=5)
    ax.set_ylim(-0.8, len(pt) - 0.2)
    ax.set_xlim(-1.6, 1.15)
    ax.set_xticks([-1.5, -1, -0.5, 0, 0.5, 1])
    ax.set_xlabel(f"{gene('MTAP')} slope difference\nper cancer type")
    ax.text(1.12, len(pt) - 0.1, "n", ha="right", va="bottom", fontsize=5)
    ax.tick_params(axis="y", length=0)


def scan(ax):
    g = pd.read_csv(RES / "gene_scan_annotated.tsv", sep="\t")
    ctrl = g[g["location"].notna() & ~g["chr9p"]]
    bins = np.arange(-0.4, 0.401, 0.01)
    ax.hist(ctrl["interaction"].clip(-0.4, 0.4), bins=bins, color=PAL["mid2"], ec="none")
    ax.set_yscale("log")
    ax.set_ylim(0.7, 20000)
    gi = g.set_index("gene")["interaction"]
    for name, c, ytxt in [("MTAP", DEL, 1200), ("CDKN2A", PAL["violet"], 300), ("RPLP0", PAL["ink2"], 5000)]:
        v = gi[name]
        ax.plot([v, v], [0.7, ytxt * 0.7], color=c, lw=0.9)
        ax.text(v, ytxt, gene(name), ha="center", va="bottom", fontsize=5.5)
    ax.set_xlim(-0.4, 0.4)
    ax.set_xlabel("Deleted minus neutral slope\n(log2 RNA per 10 points)")
    ax.set_ylabel("Genes outside 9p")


def mixture(ax):
    h = pd.read_csv(RES / "residual_hd_tumours.tsv", sep="\t")
    nt = 1 - h["purity"]
    ax.scatter(nt, h["frac"].clip(upper=1.2), s=3, color=DEL, alpha=0.45, lw=0)
    f = S["absolute"]["fit_all"]
    x = np.linspace(0, 1, 50)
    ax.plot(x, f["intercept"] + f["slope"] * x, color=PAL["ink"], lw=0.8)
    by = pd.read_csv(RES / "residual_by_purity.tsv", sep="\t")
    centres = {"<=0.4": 0.7, "0.4-0.6": 0.5, "0.6-0.8": 0.3, ">0.8": 0.1}
    for _, r_ in by.iterrows():
        cx = centres[r_["bin"]]
        ax.plot([cx, cx], [r_["q25"], r_["q75"]], color=PAL["blue_dark"], lw=1.2, solid_capstyle="butt")
        ax.plot(cx, r_["median"], "s", ms=3, color=PAL["blue_dark"], mec="none")
    ax.set_xlim(0, 0.95)
    ax.set_ylim(-0.02, 0.9)
    ax.set_xlabel("Non-tumor fraction (1 − ABSOLUTE purity)")
    ax.set_ylabel(f"Residual {gene('MTAP')} RNA\n(fraction of copy-neutral median)")


def markers(ax):
    mk = pd.read_csv(RES / "marker_correlations.tsv", sep="\t")
    a = mk[mk["subset"] == "without_GBM"]
    order = ["AIF1", "CD68", "CD163", "PTPRC", "COL1A1", "COL1A2", "DCN", "PECAM1", "VWF"]
    gb = mk[(mk["subset"] == "GBM") & (mk["marker"] == "AIF1")].set_index("class")
    ys = list(range(len(order) + 1, 1, -1))
    for g_, y in zip(order, ys):
        for cls, c, dy in [("del", DEL, 0.17), ("neu", NEU, -0.17)]:
            r_ = a[(a["marker"] == g_) & (a["class"] == cls)].iloc[0]
            ax.plot([r_["lo"], r_["hi"]], [y + dy, y + dy], color=c, lw=0.8, solid_capstyle="butt")
            ax.plot(r_["r"], y + dy, "o", ms=2.6, color=c, mec="none")
    for cls, c, dy in [("del", DEL, 0.17), ("neu", NEU, -0.17)]:
        r_ = gb.loc[cls]
        ax.plot([r_["lo"], r_["hi"]], [0 + dy, 0 + dy], color=c, lw=0.8, solid_capstyle="butt")
        ax.plot(r_["r"], 0 + dy, "o", ms=2.6, color=c, mec="none")
    ax.axhline(1.0, color=PAL["light"], lw=0.5)
    ax.axvline(0, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
    ax.set_yticks(ys + [0])
    ax.set_yticklabels([gene(g_) for g_ in order] + [gene("AIF1") + ", GBM"])
    ax.set_ylim(-0.6, len(order) + 2.4)
    ax.set_xlim(-0.75, 0.8)
    ax.set_xticks([-0.5, 0, 0.5])
    ax.set_xlabel(f"Within-type correlation with {gene('MTAP')}")
    ax.tick_params(axis="y", length=0)
    ax.plot([0.26], [len(order) + 1.9], "o", ms=2.6, color=DEL, mec="none")
    ax.text(0.31, len(order) + 1.9, "Deleted", va="center", fontsize=5.5)
    ax.plot([-0.70], [len(order) + 1.9], "o", ms=2.6, color=NEU, mec="none")
    ax.text(-0.65, len(order) + 1.9, "Neutral", va="center", fontsize=5.5)


def main():
    fig = new_figure(height_mm=112)
    axA = mm_axes(fig, 3, 62, 50, 46)
    axB = mm_axes(fig, 84, 66, 30, 41)
    axC = mm_axes(fig, 129, 66, 37, 41)
    axD = mm_axes(fig, 14, 12, 40, 38)
    axE = mm_axes(fig, 72, 12, 40, 38)
    axF = mm_axes(fig, 130, 12, 37, 38)
    schematic(axA)
    for ax, fn in [(axB, forest), (axC, per_type), (axD, scan), (axE, mixture), (axF, markers)]:
        style_axes(ax)
        fn(ax)
    panel_letter(fig, axA, "A", dx_mm=-2)
    panel_letter(fig, axB, "B", dx_mm=-36)
    panel_letter(fig, axC, "C", dx_mm=-10)
    panel_letter(fig, axD, "D", dx_mm=-12)
    panel_letter(fig, axE, "E", dx_mm=-14)
    panel_letter(fig, axF, "F", dx_mm=-14)
    audit_text(fig)
    FIG.mkdir(exist_ok=True)
    save(fig, str(FIG / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(FIG / "fig1.png", SITE / "fig1.png")


if __name__ == "__main__":
    main()
