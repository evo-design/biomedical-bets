"""Figure 1 from results/ and numbers.json (no network; the only randomness is a seeded jitter)."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "prkcb-human-beta"
N = json.load(open(A / "numbers.json"))
HUM, MOU, ALT = PAL["blue"], PAL["magenta"], PAL["mid"]


def symlog(ax, top, lt=0.1, axis="y"):
    ticks = [t for t in [0, 0.1, 1, 10, 100, 1000] if t <= top and (t == 0 or t >= lt)]
    if axis == "y":
        ax.set_yscale("symlog", linthresh=lt, linscale=0.5)
        ax.set_ylim(-0.02 * lt * 10, top)
        ax.set_yticks(ticks)
        ax.set_yticklabels(["0" if t == 0 else f"{t:g}" for t in ticks])
        ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    else:
        ax.set_xscale("symlog", linthresh=lt, linscale=0.5)
        ax.set_xlim(-0.02 * lt * 10, top)
        ax.set_xticks(ticks)
        ax.set_xticklabels(["0" if t == 0 else f"{t:g}" for t in ticks])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def box(ax, x, y, text, fc, ec, ls="-", w=13.0, h=5.0):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc, ec=ec,
                                lw=0.6, ls=ls, zorder=3))
    ax.text(x, y, text, ha="center", va="center", fontsize=6.5, zorder=4)


def arrow(ax, x0, y0, x1, y1, ls="-", head="-|>", color=INK):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=head, mutation_scale=6, lw=0.6, color=color, ls=ls,
                                 shrinkA=0, shrinkB=0, zorder=2))


def schematic(ax):
    ax.set_xlim(0, 60)
    ax.set_ylim(0, 52)
    ax.axis("off")
    for cx, cy, label, has_b in [(30, 39.5, "Mouse beta cell", True), (30, 13.5, "Human beta cell", False)]:
        ax.add_patch(FancyBboxPatch((4, cy - 11), 52, 22, boxstyle="round,pad=0,rounding_size=8",
                                    fc=PAL["blue_light"] if not has_b else PAL["magenta_light"], ec="none", alpha=0.45, zorder=1))
        ax.text(6, cy + 8.2, label, ha="left", va="center", fontsize=6.5)
        if has_b:
            box(ax, 17, cy - 1, "PKCβ", PAL["magenta_light"], MOU)
        else:
            box(ax, 17, cy - 1, "PKCβ", "white", PAL["mid"], ls=(0, (2, 1.5)))
            ax.text(17, cy - 6.8, "RNA near zero", ha="center", va="center", fontsize=6)
            ax.text(17, cy + 4.7, "PKCα, δ, ε", ha="center", va="center", fontsize=6)
        box(ax, 44, cy - 1, "TXNIP", "white", INK)
        arrow(ax, 23.8, cy - 1, 37.2, cy - 1, ls="-" if has_b else (0, (2, 1.5)), color=INK if has_b else PAL["ink2"])
        ax.text(30.5, cy + 1.4, "raises" if has_b else "?", ha="center", va="bottom", fontsize=6)
    # the PKCbeta-selective inhibitor acts on the mouse pathway
    ax.text(17, 30.6, "Ruboxistaurin", ha="center", va="center", fontsize=6)
    arrow(ax, 17, 32.2, 17, 35.4, head="-[", color=INK)


def main():
    fig = new_figure(118)
    # ---------------------------------------------------------------- A schematic
    axA = mm_axes(fig, 4, 63, 50, 50)
    schematic(axA)
    panel_letter(fig, axA, "A", dx_mm=-3.0, dy_mm=0.5)

    # ---------------------------------------------------------------- B detection across datasets
    s = pd.read_csv(R / "summary_beta.tsv", sep="\t")
    s["group"] = s["group"].fillna("")
    order = [("mouse", "Tabula Muris", ""), ("mouse", "Mouse islet atlas", ""), ("mouse", "Baron (mouse)", ""),
             ("human", "Baron (human)", ""), ("human", "HPAP", "no diabetes"), ("human", "48-donor atlas", "no diabetes"),
             ("human", "48-donor atlas", "prediabetes"), ("human", "48-donor atlas", "type 2 diabetes"),
             ("human", "Xin 2016", "no diabetes"), ("human", "Xin 2016", "type 2 diabetes"),
             ("human", "Lawlor 2017", "no diabetes"), ("human", "Lawlor 2017", "type 2 diabetes")]
    names = {"Tabula Muris": "Tabula Muris", "Mouse islet atlas": "Mouse islet atlas", "Baron (mouse)": "Baron, mouse",
             "Baron (human)": "Baron, human", "HPAP": "HPAP", "48-donor atlas": "48 donors", "Xin 2016": "Xin",
             "Lawlor 2017": "Lawlor"}
    dz = {"": "", "no diabetes": "", "prediabetes": ", prediabetes", "type 2 diabetes": ", T2D"}
    axB = mm_axes(fig, 86, 66, 30, 47)
    style_axes(axB)
    ys = np.arange(len(order))[::-1]
    for y, key in zip(ys, order):
        r = s[(s.species == key[0]) & (s.dataset == key[1]) & (s.group == key[2])].iloc[0]
        col = MOU if key[0] == "mouse" else HUM
        axB.plot([0, 100], [y, y], color=PAL["faint"], lw=0.5, zorder=0)
        axB.scatter(100 * r.PRKCA_frac, y, s=13, facecolor="white", edgecolor=PAL["ink2"], lw=0.6, zorder=3)
        axB.scatter(100 * r.PRKCB_frac, y, s=15, color=col, zorder=4, lw=0)
    axB.set_yticks(ys)
    axB.set_yticklabels([names[k[1]] + dz[k[2]] for k in order])
    axB.set_ylim(-0.7, len(order) - 0.3)
    axB.set_xlim(-3, 100)
    axB.set_xticks([0, 25, 50, 75, 100])
    axB.set_xlabel("Beta cells with the RNA (%)")
    axB.axhline(len(order) - 3.5, color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
    axB.scatter([], [], s=15, color=MOU, label=f"{gene('Prkcb')}, mouse")
    axB.scatter([], [], s=15, color=HUM, label=f"{gene('PRKCB')}, human")
    axB.scatter([], [], s=13, facecolor="white", edgecolor=PAL["ink2"], lw=0.6, label=f"{gene('PRKCA')}")
    axB.legend(loc="upper left", bbox_to_anchor=(1.0, 1.02), frameon=False)
    panel_letter(fig, axB, "B", dx_mm=-26.0, dy_mm=0.5)

    # ---------------------------------------------------------------- C sorted cells
    sb = pd.read_csv(R / "sorted_bulk.tsv", sep="\t")
    sb = sb[sb.cell_type == "beta"]
    axC = mm_axes(fig, 145, 72, 25, 41)
    style_axes(axC)
    cats = [("GSE67543", "PRKCB", HUM), ("GSE67543", "PRKCA", ALT), ("GSE80673", "PRKCB", MOU), ("GSE80673", "PRKCA", ALT)]
    rng = np.random.default_rng(1)
    for i, (ds, g, col) in enumerate(cats):
        v = sb[(sb.dataset == ds) & (sb.gene == g)].sort_values("sample").value.to_numpy()
        axC.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=9, color=col, lw=0, zorder=3)
        axC.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color=INK, lw=0.7, zorder=4)
    symlog(axC, 60)
    axC.set_xticks(range(4))
    axC.set_xticklabels([gene("PRKCB"), gene("PRKCA"), gene("Prkcb"), gene("Prkca")], rotation=90)
    axC.set_xlim(-0.6, 3.6)
    axC.set_ylabel("Sorted beta cells (TPM or RPKM)")
    axC.text(0.5, -0.29, "Human", transform=matplotlib.transforms.blended_transform_factory(axC.transData, axC.transAxes),
             ha="center", va="top", fontsize=6.5)
    axC.text(2.5, -0.29, "Mouse", transform=matplotlib.transforms.blended_transform_factory(axC.transData, axC.transAxes),
             ha="center", va="top", fontsize=6.5)
    panel_letter(fig, axC, "C", dx_mm=-10.0, dy_mm=0.5)

    # ---------------------------------------------------------------- D human positive control (Baron cell types)
    bt = pd.read_csv(R / "summary_baron_human_types.tsv", sep="\t")
    bt = bt[bt.cells >= 25].sort_values("PRKCB_cpm", ascending=True)
    pretty = {"mast": "Mast", "macrophage": "Macrophage", "quiescent_stellate": "Quiescent stellate",
              "endothelial": "Endothelial", "ductal": "Ductal", "activated_stellate": "Activated stellate",
              "delta": "Delta", "alpha": "Alpha", "beta": "Beta", "acinar": "Acinar", "gamma": "Gamma (PP)"}
    axD = mm_axes(fig, 22, 12, 30, 38)
    style_axes(axD)
    y = np.arange(len(bt))
    # human immune cells (positive control) in dark blue; magenta stays reserved for mouse
    cols = [PAL["blue_dark"] if c in ("mast", "macrophage") else (HUM if c == "beta" else ALT) for c in bt.cell_type]
    axD.barh(y, bt.PRKCB_cpm, color=cols, height=0.7, zorder=3)
    axD.set_yticks(y)
    axD.set_yticklabels([pretty.get(c, c) for c in bt.cell_type])
    symlog(axD, 1000, axis="x")
    mb = N["baron"]["mouse"]["beta"]["PRKCB_cpm"]
    axD.axvline(mb, color=MOU, lw=0.6, ls=(0, (2, 2)), zorder=2)
    axD.set_xlabel(f"{gene('PRKCB')} counts per million")
    axD.set_ylim(-0.6, len(bt) - 0.4)
    panel_letter(fig, axD, "D", dx_mm=-20.0, dy_mm=0.5)

    # ---------------------------------------------------------------- E cytokine pairs
    cy = pd.read_csv(R / "cytokine_pairs.tsv", sep="\t")
    cy = cy[cy.study == "GSE310965"]
    axE = mm_axes(fig, 72, 12, 32, 38)
    style_axes(axE)
    genes = ["IRF1", "TXNIP", "PRKCB", "PRKCA"]
    rng = np.random.default_rng(2)
    for i, g in enumerate(genes):
        v = cy[cy.gene == g].sort_values("donor")["diff"].to_numpy()
        col = {"IRF1": ALT, "TXNIP": PAL["violet"], "PRKCB": HUM, "PRKCA": ALT}[g]
        axE.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=7, color=col, lw=0, zorder=3)
        axE.plot([i - 0.27, i + 0.27], [np.median(v)] * 2, color=INK, lw=0.7, zorder=4)
    axE.axhline(0, color=PAL["mid"], lw=0.5, zorder=1)
    axE.set_xticks(range(len(genes)))
    axE.set_xticklabels([gene(g) for g in genes], rotation=90)
    axE.set_xlim(-0.6, len(genes) - 0.4)
    axE.set_ylabel("Change with cytokines (log2 scale)")
    panel_letter(fig, axE, "E", dx_mm=-10.0, dy_mm=0.5)

    # ---------------------------------------------------------------- F ortholog background
    o = pd.read_csv(R / "baron_ortholog_beta.tsv", sep="\t")
    axF = mm_axes(fig, 127, 12, 40, 38)
    style_axes(axF)
    axF.scatter(np.log10(o.m + 1), np.log10(o.h + 1), s=1.2, color=PAL["mid2"], lw=0, rasterized=True, zorder=2)
    for g, col in [("PRKCB", MOU), ("PRKCA", PAL["ink2"])]:
        r = o[o.human == g].iloc[0]
        axF.scatter(np.log10(r.m + 1), np.log10(r.h + 1), s=14, color=col, lw=0, zorder=4)
        axF.annotate(gene(g), (np.log10(r.m + 1), np.log10(r.h + 1)), xytext=(4, 2 if g == "PRKCB" else 4),
                     textcoords="offset points", fontsize=6.5, va="bottom")
    axF.axvline(np.log10(11), color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
    axF.axhline(np.log10(1.5), color=PAL["mid"], lw=0.5, ls=(0, (2, 2)))
    ticks = [0, 1, 10, 100, 1000, 10000, 100000]
    tlab = ["0", "1", "10", "100", "1,000", "$10^4$", "$10^5$"]
    axF.set_xticks(np.log10(np.array(ticks) + 1))
    axF.set_xticklabels(tlab)
    axF.set_yticks(np.log10(np.array(ticks) + 1))
    axF.set_yticklabels(tlab)
    # axis limit covers every ortholog (the largest, IAPP, is about 48,000 CPM in mouse)
    lim = np.log10(max(o.m.max(), o.h.max(), 100000) * 1.15 + 1)
    axF.set_xlim(-0.05, lim)
    axF.set_ylim(-0.05, lim)
    axF.set_xlabel("Mouse beta cells (CPM)")
    axF.set_ylabel("Human beta cells (CPM)")
    panel_letter(fig, axF, "F", dx_mm=-11.0, dy_mm=0.5)

    audit_text(fig)
    F.mkdir(exist_ok=True)
    save(fig, str(F / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(F / "fig1.png", SITE / "fig1.png")


if __name__ == "__main__":
    main()
