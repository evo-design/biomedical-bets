"""Figure 1 from results/ and numbers.json (no network; the only randomness is a seeded jitter)."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "kv7-openers-insulin"
N = json.load(open(A / "numbers.json"))
HUM, MOU = PAL["blue"], PAL["magenta"]
BLEND = matplotlib.transforms.blended_transform_factory


def box(ax, x, y, lines, fc, ec, ls="-", w=12.5, h=8.0):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc, ec=ec,
                                lw=0.6, ls=ls, zorder=3))
    ax.text(x, y, lines, ha="center", va="center", fontsize=6, zorder=4, linespacing=1.3)


def arrow(ax, x0, y0, x1, y1, color=INK):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=color,
                                 shrinkA=0, shrinkB=0, zorder=2))


def schematic(ax):
    ax.set_xlim(0, 60)
    ax.set_ylim(0, 60)
    ax.axis("off")
    rows = [(37, "Human islet", PAL["blue_light"], [("Beta cell\n" + gene("KCNQ2"), True, HUM),
                                                   ("Alpha cell\nlow", False, HUM)]),
            (12, "Mouse islet", PAL["magenta_light"], [("Beta cell\nlow", False, MOU),
                                                       ("Alpha cell\n" + gene("Kcnq2"), True, MOU),
                                                       ("Neuron\nM-current", True, PAL["ink2"])])]
    for cy, label, bg, cells in rows:
        ax.add_patch(FancyBboxPatch((2, cy - 10.5), 56, 21, boxstyle="round,pad=0,rounding_size=7", fc=bg, ec="none",
                                    alpha=0.45, zorder=1))
        ax.text(55, cy + 7.3, label, ha="right", va="center", fontsize=6.5)
        for i, (txt, hi, col) in enumerate(cells):
            x = 13 + 17 * i
            if hi:
                box(ax, x, cy - 2, txt, "white" if col == PAL["ink2"] else bg, col)
            else:
                box(ax, x, cy - 2, txt, "white", PAL["mid"], ls=(0, (2, 1.5)))
    # a Kv7 opener acting directly on human beta cells
    ax.text(13, 57.5, "Kv7 opener", ha="center", va="center", fontsize=6.5)
    arrow(ax, 13, 55.6, 13, 40.6)
    ax.text(14.6, 49.5, "less firing,\nless insulin?", ha="left", va="center", fontsize=6, linespacing=1.3)


def jitter_strip(ax, i, v, col, rng, s=9, w=0.17):
    ax.scatter(i + rng.uniform(-w, w, len(v)), v, s=s, color=col, lw=0, zorder=3)
    ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color=INK, lw=0.7, zorder=4)


def logy(ax, lo, hi, ticks):
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{t:g}" for t in ticks])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def main():
    fig = new_figure(114)
    sb = pd.read_csv(R / "sorted_bulk.tsv", sep="\t")

    # ---------------------------------------------------------------- A schematic
    axA = mm_axes(fig, 2, 59, 50, 50)
    schematic(axA)
    panel_letter(fig, axA, "A", dx_mm=-1.0, dy_mm=0.0)

    # ---------------------------------------------------------------- B sorted alpha and beta cells, both species
    rng = np.random.default_rng(1)
    axB1 = mm_axes(fig, 68, 72, 15, 38)
    axB2 = mm_axes(fig, 96, 72, 21, 38)
    for ax, ds, cts, col, unit, g in [(axB1, "GSE67543", ["alpha", "beta"], HUM, "TPM", "KCNQ2"),
                                      (axB2, "GSE80673", ["alpha", "beta", "delta"], MOU, "RPKM", "Kcnq2")]:
        style_axes(ax)
        for i, ct in enumerate(cts):
            v = sb[(sb.dataset == ds) & (sb.gene == "KCNQ2") & (sb.cell_type == ct)].sort_values("sample").value.to_numpy()
            jitter_strip(ax, i, v, col, rng)
        logy(ax, 0.08, 120, [0.1, 1, 10, 100])
        ax.set_xticks(range(len(cts)))
        ax.set_xticklabels(cts)
        ax.set_xlim(-0.6, len(cts) - 0.4)
        ax.set_ylabel(f"{gene(g)} ({unit})")
        ax.text(0.5, -0.17, "Human" if ds == "GSE67543" else "Mouse", transform=ax.transAxes, ha="center", va="top",
                fontsize=6.5)
    panel_letter(fig, axB1, "B", dx_mm=-11.0, dy_mm=0.0)

    # ---------------------------------------------------------------- C Kv7 subunits in sorted beta cells
    axC = mm_axes(fig, 135, 72, 34, 38)
    style_axes(axC)
    kv7 = ["KCNQ1", "KCNQ2", "KCNQ3", "KCNQ4", "KCNQ5"]
    rng = np.random.default_rng(2)
    for i, g in enumerate(kv7):
        for ds, col, dx in [("GSE67543", HUM, -0.19), ("GSE80673", MOU, 0.19)]:
            v = sb[(sb.dataset == ds) & (sb.gene == g) & (sb.cell_type == "beta")].sort_values("sample").value.to_numpy()
            axC.scatter(i + dx + rng.uniform(-0.08, 0.08, len(v)), v, s=6, color=col, lw=0, zorder=3)
            axC.plot([i + dx - 0.14, i + dx + 0.14], [np.median(v)] * 2, color=INK, lw=0.7, zorder=4)
    axC.set_yscale("symlog", linthresh=0.1, linscale=0.5)
    axC.set_ylim(-0.01, 120)
    ticks = [0, 0.1, 1, 10, 100]
    axC.set_yticks(ticks)
    axC.set_yticklabels([f"{t:g}" for t in ticks])
    axC.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axC.set_xticks(range(len(kv7)))
    axC.set_xticklabels([gene(g) for g in kv7], rotation=90)
    axC.set_xlim(-0.6, len(kv7) - 0.4)
    axC.set_ylabel("Sorted beta cells (TPM or RPKM)")
    axC.scatter([], [], s=9, color=HUM, label="Human (TPM)")
    axC.scatter([], [], s=9, color=MOU, label="Mouse (RPKM)")
    axC.legend(loc="upper right", bbox_to_anchor=(1.04, 1.06), frameon=False)
    panel_letter(fig, axC, "C", dx_mm=-11.0, dy_mm=0.0)

    # ---------------------------------------------------------------- D per-donor beta-to-alpha ratio
    dr = pd.read_csv(R / "summary_donors.tsv", sep="\t")
    pl = pd.read_csv(R / "summary_pooled.tsv", sep="\t")
    pl["group"] = pl["group"].fillna("")
    rows = [("Baron 2016", "Baron", "human", "human", "", HUM, N["baron"]["human"]["donors"]),
            ("HPAP, no diabetes", "HPAP", "Control", "human", "Control", HUM, N["hpap"]["Control"]["per_donor"]),
            ("HPAP, autoantibodies", "HPAP", "AAB", "human", "AAB", HUM, N["hpap"]["AAB"]["per_donor"]),
            ("HPAP, type 1 diabetes", "HPAP", "T1D", "human", "T1D", HUM, N["hpap"]["T1D"]["per_donor"]),
            ("Baron 2016", "Baron", "mouse", "mouse", "", MOU, N["baron"]["mouse"]["donors"]),
            ("Mouse islet atlas", "Mouse islet atlas", "mouse", "mouse", "", MOU, N["mouse_atlas"]["per_library"])]
    axD = mm_axes(fig, 33, 12, 50, 39)
    style_axes(axD)
    ys = [7.0, 6.0, 5.0, 4.0, 1.5, 0.5]
    for y, (label, ds, grp, sp, pgrp, col, tl) in zip(ys, rows):
        d = dr[(dr.dataset == ds) & (dr.group == grp) & dr.qualifies]
        axD.scatter(d.log2_beta_over_alpha, np.full(len(d), y) + np.random.default_rng(3).uniform(-0.16, 0.16, len(d)),
                    s=5, color=PAL["mid"], lw=0, zorder=2)
        p = pl[(pl.species == sp) & (pl.dataset == ds) & (pl.group == pgrp)].set_index("cell_type").KCNQ2_cpm
        axD.scatter(np.log2((p["beta"] + 1) / (p["alpha"] + 1)), y, s=22, color=col, lw=0, zorder=4)
        axD.text(1.04, y, f"{tl['beta_gt_alpha_cpm']}/{tl['qualifying']}", transform=BLEND(axD.transAxes, axD.transData),
                 ha="left", va="center", fontsize=6)
    axD.text(1.04, 8.15, "beta >\nalpha", transform=BLEND(axD.transAxes, axD.transData), ha="left", va="center",
             fontsize=6, linespacing=1.2)
    axD.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
    axD.set_yticks(ys)
    axD.set_yticklabels([r[0] for r in rows])
    axD.set_ylim(-0.2, 8.6)
    axD.set_xlim(-4.5, 6.2)
    axD.set_xticks([-4, -2, 0, 2, 4, 6])
    axD.set_xlabel(f"{gene('KCNQ2')} RNA, log2 beta / alpha")
    axD.text(0.02, 7.9, "Human", transform=BLEND(axD.transAxes, axD.transData), ha="left", va="center", fontsize=6.5)
    axD.text(0.02, 2.4, "Mouse", transform=BLEND(axD.transAxes, axD.transData), ha="left", va="center", fontsize=6.5)
    panel_letter(fig, axD, "D", dx_mm=-31.0, dy_mm=0.0)

    # ---------------------------------------------------------------- E 48-donor study, beta cells by disease
    t2 = pd.read_csv(R / "summary_t2d48_donors.tsv", sep="\t")
    axE = mm_axes(fig, 108, 12, 20, 39)
    style_axes(axE)
    rng = np.random.default_rng(4)
    for i, dz in enumerate(["normal", "prediabetes", "t2d"]):
        s = t2[t2.disease == dz].sort_values("donor_id")
        jitter_strip(axE, i, s.KCNQ2_cpm.to_numpy(), HUM, rng, s=7)
        v = s.KCNQ3_cpm.to_numpy()
        axE.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=7, facecolor="white", edgecolor=PAL["ink2"], lw=0.5,
                    zorder=3)
    axE.set_ylim(-1.5, 40)
    axE.set_xticks(range(3))
    axE.set_xticklabels(["None", "Pre", "T2D"])
    axE.set_xlim(-0.6, 2.6)
    axE.set_ylabel("Beta-cell RNA per donor (CPM)")
    axE.scatter([], [], s=9, color=HUM, label=gene("KCNQ2"))
    axE.scatter([], [], s=9, facecolor="white", edgecolor=PAL["ink2"], lw=0.5, label=gene("KCNQ3"))
    axE.legend(loc="upper left", bbox_to_anchor=(0.0, 1.06), frameon=False)
    panel_letter(fig, axE, "E", dx_mm=-11.0, dy_mm=0.0)

    # ---------------------------------------------------------------- F ortholog background in sorted cells
    o = pd.read_csv(R / "sorted_orthologs.tsv.gz", sep="\t")
    e = o[o.expressed]
    sep_h = e.h_beta_gt_alpha | e.h_alpha_gt_beta
    sep_m = e.m_beta_gt_alpha | e.m_alpha_gt_beta
    rev = (e.h_beta_gt_alpha & e.m_alpha_gt_beta) | (e.h_alpha_gt_beta & e.m_beta_gt_alpha)
    axF = mm_axes(fig, 143, 12, 25, 39)
    style_axes(axF)
    x, y = e.human_log2_beta_over_alpha, e.mouse_log2_beta_over_alpha
    axF.scatter(x[~(sep_h & sep_m)], y[~(sep_h & sep_m)], s=1.0, color=PAL["light"], lw=0, rasterized=True, zorder=1)
    axF.scatter(x[sep_h & sep_m & ~rev], y[sep_h & sep_m & ~rev], s=2.5, color=PAL["mid"], lw=0, zorder=2)
    axF.scatter(x[rev], y[rev], s=2.5, color=PAL["ink2"], lw=0, zorder=3)
    k = e[e.human == "KCNQ2"].iloc[0]
    axF.scatter(k.human_log2_beta_over_alpha, k.mouse_log2_beta_over_alpha, s=16, color=PAL["violet"], lw=0, zorder=4)
    axF.annotate(gene("KCNQ2"), (k.human_log2_beta_over_alpha, k.mouse_log2_beta_over_alpha), xytext=(1, -4),
                 textcoords="offset points", fontsize=6.5, ha="left", va="top")
    axF.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
    axF.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
    lim = 10
    axF.set_xlim(-lim, lim)
    axF.set_ylim(-lim, lim)
    axF.set_xticks([-8, 0, 8])
    axF.set_yticks([-8, 0, 8])
    axF.set_xlabel("Human, log2 beta / alpha")
    axF.set_ylabel("Mouse, log2 beta / alpha")
    panel_letter(fig, axF, "F", dx_mm=-11.0, dy_mm=0.0)

    audit_text(fig)
    F.mkdir(exist_ok=True)
    save(fig, str(F / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(F / "fig1.png", SITE / "fig1.png")


if __name__ == "__main__":
    main()
