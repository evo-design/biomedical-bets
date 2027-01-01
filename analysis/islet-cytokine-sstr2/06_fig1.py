"""Figure 1 from results/ and numbers.json (no network; the only randomness is a seeded jitter)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "islet-cytokine-sstr2"
N = json.load(open(A / "numbers.json"))
ALPHA, BETA, DELTA = PAL["violet"], PAL["blue"], PAL["sage"]
COL = {"GPR119": ALPHA, "ARX": PAL["violet_mid"], "GCG": PAL["violet_mid"], "SSTR2": BETA, "INS": PAL["blue_light"]}
RNG = np.random.default_rng(3)


def strips(ax, groups, colors, width=0.16, s=6):
    """groups: list of arrays; one jittered strip per group with a median bar."""
    for i, (v, c) in enumerate(zip(groups, colors)):
        v = np.asarray(v, float)
        ax.scatter(i + RNG.uniform(-width, width, len(v)), v, s=s, color=c, lw=0, zorder=3)
        ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=0.9, zorder=4)
    ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    style_axes(ax)


def grouped(ax, blocks, colors, s=6, gap=0.7):
    """blocks: list of (group label, [(tick label, values), ...]); strips with group labels under the tick labels."""
    x0 = 0.0
    for (glabel, items), cols in zip(blocks, colors):
        xs = []
        for (tl, v), c in zip(items, cols):
            v = np.asarray(v, float)
            ax.scatter(x0 + RNG.uniform(-0.16, 0.16, len(v)), v, s=s, color=c, lw=0, zorder=3)
            ax.plot([x0 - 0.28, x0 + 0.28], [np.median(v)] * 2, color=INK, lw=0.9, zorder=4)
            xs.append((x0, tl))
            x0 += 1
        mid = np.mean([x for x, _ in xs])
        ax.text(mid, -0.13, glabel, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
        ax.plot([xs[0][0] - 0.3, xs[-1][0] + 0.3], [-0.115, -0.115], transform=ax.get_xaxis_transform(),
                color=INK, lw=0.5, clip_on=False)
        x0 += gap
    ticks = []
    for _, items in blocks:
        ticks += [tl for tl, _ in items]
    pos = []
    x0 = 0.0
    for _, items in blocks:
        for _ in items:
            pos.append(x0)
            x0 += 1
        x0 += gap
    ax.set_xticks(pos)
    ax.set_xticklabels(ticks)
    ax.axhline(0, color=PAL["ink2"], lw=0.5, zorder=1)
    ax.set_xlim(-0.6, pos[-1] + 0.6)
    style_axes(ax)


def panel_a(axes):
    bp = pd.read_csv(R / "bulk_pairs.tsv", sep="\t")
    genes = ["GPR119", "ARX", "GCG", "SSTR2", "INS"]
    for ax, ds, title in [(axes[0], "GSE310965", "18 h, 20 donors"), (axes[1], "GSE251911", "24 h, 19 donors")]:
        x = bp[bp.dataset == ds]
        strips(ax, [x[x.gene == g].change for g in genes], [COL[g] for g in genes])
        ax.set_xticks(range(len(genes)))
        ax.set_xticklabels([gene(g) for g in genes], rotation=90)
        ax.set_ylim(-2.2, 2.2)
        ax.set_yticks([-2, -1, 0, 1, 2])
        ax.set_title(title, fontsize=6.5, pad=3)
    axes[0].set_ylabel("Change with cytokines, log2")
    axes[1].set_yticklabels([])


def panel_b(ax):
    bp = pd.read_csv(R / "bulk_pairs.tsv", sep="\t")
    w = bp.pivot_table(index=["dataset", "pair"], columns="gene", values="change")
    a, b = w.loc["GSE310965"], w.loc["GSE251911"]
    blocks = [(f"{gene('GPR119')} − {gene('GCG')}", [("18 h", a.GPR119 - a.GCG), ("24 h", b.GPR119 - b.GCG)]),
              (f"{gene('GPR119')} − {gene('ARX')}", [("18 h", a.GPR119 - a.ARX), ("24 h", b.GPR119 - b.ARX)]),
              (f"{gene('SSTR2')} − {gene('INS')}", [("18 h", a.SSTR2 - a.INS), ("24 h", b.SSTR2 - b.INS)])]
    grouped(ax, blocks, [[ALPHA, ALPHA], [ALPHA, ALPHA], [BETA, BETA]])
    ax.set_ylim(-2.2, 2.2)
    ax.set_yticks([-2, -1, 0, 1, 2])
    ax.set_ylabel("Difference of changes, log2")
    ax.set_title("Receptor change relative to cell-type markers", fontsize=6.5, pad=3)


def panel_c(ax):
    con = pd.read_csv(R / "sc_contrasts.tsv", sep="\t")
    blocks, colors = [], []
    for ds, cn, glabel in [("GSE218316", "IL1b+IFNg vs Untreated", "24–72 h, 5 libraries"),
                           ("GSE251730", "18h_IL1b+IFNg vs Untreated", "18 h, 3 preparations")]:
        items = []
        for ct in ["alpha", "beta", "delta"]:
            x = con[(con.dataset == ds) & (con.contrast == cn) & (con.celltype == ct)]
            items.append((ct, x.SSTR2_l2fc.values))
        blocks.append((glabel, items))
        colors.append([ALPHA, BETA, DELTA])
    grouped(ax, blocks, colors, s=9)
    ax.set_ylim(-1.0, 2.0)
    ax.set_yticks([-1, 0, 1, 2])
    ax.set_ylabel(f"{gene('SSTR2')} change, log2")
    ax.set_title("Single cells, by type", fontsize=6.5, pad=3)


def panel_d(ax):
    d = pd.read_csv(R / "npod_donor_changes.tsv", sep="\t")
    genes = ["PTPRC", "STAT1", "SSTR2", "GPR119"]
    strips(ax, [d[d.gene == g].change for g in genes], [PAL["ink2"], PAL["ink2"], BETA, ALPHA], s=8)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels([gene(g) for g in genes], rotation=90)
    ax.set_ylim(-1.5, 2.5)
    ax.set_yticks([-1, 0, 1, 2])
    ax.set_ylabel("Infiltrated minus other islets, log2")
    ax.set_title(f"nPOD islets, {N['npod']['SSTR2']['donors']} donors", fontsize=6.5, pad=3)


def panel_e(ax):
    h = pd.read_csv(R / "hpap_groups.tsv", sep="\t")
    h = h[h.ct == "alpha"]
    order = [("Control", "None"), ("AAB", "AAb+"), ("T1D", "T1D")]
    groups = [(h[h.status == s].SSTR2 / h[h.status == s].umi * 1e6).values for s, _ in order]
    strips(ax, groups, [ALPHA] * 3, s=8)
    ax.set_xticks(range(3))
    ax.set_xticklabels([lab for _, lab in order])
    ax.set_ylim(0, 200)
    ax.set_yticks([0, 50, 100, 150, 200])
    ax.set_ylabel(f"Alpha-cell {gene('SSTR2')}, CPM")
    ax.set_title("HPAP donors", fontsize=6.5, pad=3)


def main():
    fig = new_figure(112)
    axA1 = mm_axes(fig, 14, 62, 26, 42)
    axA2 = mm_axes(fig, 44, 62, 26, 42)
    panel_a([axA1, axA2])
    panel_letter(fig, axA1, "A", dx_mm=-12.0, dy_mm=2.0)
    axB = mm_axes(fig, 96, 62, 72, 42)
    panel_b(axB)
    panel_letter(fig, axB, "B", dx_mm=-13.0, dy_mm=2.0)
    axC = mm_axes(fig, 14, 13, 46, 34)
    panel_c(axC)
    panel_letter(fig, axC, "C", dx_mm=-12.0, dy_mm=2.0)
    axD = mm_axes(fig, 82, 13, 34, 34)
    panel_d(axD)
    panel_letter(fig, axD, "D", dx_mm=-14.0, dy_mm=2.0)
    axE = mm_axes(fig, 140, 13, 28, 34)
    panel_e(axE)
    panel_letter(fig, axE, "E", dx_mm=-14.0, dy_mm=2.0)
    audit_text(fig)
    F.mkdir(exist_ok=True)
    save(fig, str(F / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(F / "fig1.png", SITE / "fig1.png")
    print("wrote", F / "fig1.png")


if __name__ == "__main__":
    main()
