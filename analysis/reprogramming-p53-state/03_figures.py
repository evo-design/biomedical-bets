"""Figures 1 and 2 from results/ and numbers.json (no network, no randomness)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.colors as mcolors
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "reprogramming-p53-state"
N = json.load(open(A / "numbers.json"))
REP, FAIL, CTRL, INTER = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["violet_mid"]
DIV = mcolors.LinearSegmentedColormap.from_list("div", [PAL["blue_dark"], PAL["blue"], "#ffffff", PAL["magenta"], "#7d2d5c"])

pairs = pd.read_csv(R / "pairs.tsv", sep="\t")
inter = pd.read_csv(R / "intermediate_pairs.tsv", sep="\t")
markers = pd.read_csv(R / "markers.tsv", sep="\t").set_index("gene")


def box(ax, x, y, w, h, text, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec="none"))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6.5)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK, mutation_scale=6))


def paired(ax, g, ylabel):
    d = pairs[pairs.gene == g]
    jit = np.linspace(-0.12, 0.12, len(d))
    for j, (_, r) in enumerate(d.iterrows()):
        ax.plot([0 + jit[j], 1 + jit[j]], [r.failed, r.transient], color=PAL["mid2"], lw=0.5, zorder=1)
    ax.scatter(np.zeros(len(d)) + jit, d.failed, s=9, color=FAIL, lw=0, zorder=2)
    ax.scatter(np.ones(len(d)) + jit, d.transient, s=9, color=REP, lw=0, zorder=2)
    ax.axhline(0, color=INK, lw=0.4, ls=(0, (2, 2)))
    ax.set_xticks([0, 1], ["Failed", "Reprog."])
    ax.set_xlim(-0.45, 1.45)
    ax.set_ylabel(ylabel)


def fig1():
    fig = new_figure(106)
    # ------------------------------------------------------------ A: the experiment
    ax = mm_axes(fig, 6, 64, 162, 36)
    ax.set_xlim(0, 162)
    ax.set_ylim(0, 36)
    ax.axis("off")
    box(ax, 0, 13, 22, 10, "Fibroblasts,\n3 donors", PAL["faint"])
    ax.add_patch(FancyBboxPatch((28, 22), 40, 6, boxstyle="round,pad=0,rounding_size=1.2", fc=PAL["violet_light"], ec="none"))
    ax.text(48, 25, "OSKM, 10 to 17 days", ha="center", va="center", fontsize=6.5)
    ax.add_patch(FancyBboxPatch((28, 6), 40, 6, boxstyle="round,pad=0,rounding_size=1.2", fc=PAL["light"], ec="none"))
    ax.text(48, 9, "Mock infected", ha="center", va="center", fontsize=6.5)
    arrow(ax, 22, 19, 28, 25)
    arrow(ax, 22, 17, 28, 9)
    # sort
    ax.plot([72, 72], [3, 33], color=INK, lw=0.5, ls=(0, (2, 2)))
    ax.text(72, 35, "Sort", ha="center", va="bottom", fontsize=6.5)
    ax.scatter([72], [-1], s=0)
    ys = {"rep": 29, "fail": 19, "ctrl": 9}
    box(ax, 76, ys["rep"] - 3.5, 34, 7, "Reprogramming\n(SSEA4+ CD13\u2212)", PAL["magenta_light"])
    box(ax, 76, ys["fail"] - 3.5, 34, 7, "Failing\n(CD13+ SSEA4\u2212)", PAL["blue_light"])
    box(ax, 76, ys["ctrl"] - 3.5, 34, 7, "Control (CD13+)", PAL["light"])
    arrow(ax, 68, 25, 76, ys["rep"])
    arrow(ax, 68, 25, 76, ys["fail"])
    arrow(ax, 68, 9, 76, ys["ctrl"])
    for k, lab, fc in [("rep", "Reprogrammed", PAL["magenta_light"]), ("fail", "Failed", PAL["blue_light"]),
                       ("ctrl", "Control", PAL["light"])]:
        ax.plot([110, 136], [ys[k], ys[k]], color=PAL["ink2"], lw=0.6)
        box(ax, 136, ys[k] - 3, 26, 6, lab, fc)
    ax.text(123, 33.5, "No OSKM, at least\n4 weeks", ha="center", va="bottom", fontsize=6.5)
    ax.text(93, 1.0, "Sampled at the end of the OSKM phase", ha="center", va="center", fontsize=6)
    ax.text(149, 1.0, "Sampled after withdrawal", ha="center", va="center", fontsize=6)
    panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=-3)

    # ------------------------------------------------------------ B, C: CDKN1A and GDF15 pair by pair
    y0, h = 8, 45
    axb = mm_axes(fig, 14, y0, 24, h)
    style_axes(axb)
    paired(axb, "CDKN1A", f"{gene('CDKN1A')} vs control (log2)")
    panel_letter(fig, axb, "B", dx_mm=-12)
    axc = mm_axes(fig, 52, y0, 24, h)
    style_axes(axc)
    paired(axc, "GDF15", f"{gene('GDF15')} vs control (log2)")
    panel_letter(fig, axc, "C", dx_mm=-12)

    # ------------------------------------------------------------ D: end of OSKM phase versus after withdrawal
    axd = mm_axes(fig, 90, y0, 30, h)
    style_axes(axd)
    gl = ["CDKN1A", "GDF15", "CDKN2A"]
    for i, g in enumerate(gl):
        a = inter[inter.gene == g].intermediate.values
        b = pairs[pairs.gene == g].transient.values
        ja = np.linspace(-0.1, 0.1, len(a))
        jb = np.linspace(-0.1, 0.1, len(b))
        axd.scatter(i - 0.18 + ja, a, s=7, color=INTER, lw=0)
        axd.scatter(i + 0.18 + jb, b, s=7, color=REP, lw=0)
    axd.axhline(0, color=INK, lw=0.4, ls=(0, (2, 2)))
    axd.set_xticks(range(3), [gene(g) for g in gl])
    axd.set_xlim(-0.6, 2.6)
    axd.set_ylabel("Reprogramming vs control (log2)")
    axd.scatter([], [], s=7, color=INTER, label="End of OSKM")
    axd.scatter([], [], s=7, color=REP, label="After withdrawal")
    axd.legend(loc="upper left", bbox_to_anchor=(-0.04, 1.04), handletextpad=0.1)
    panel_letter(fig, axd, "D", dx_mm=-12)

    # ------------------------------------------------------------ E: mean change for named genes
    rows = [("CDKN1A", "p53"), ("GDF15", "p53"), ("MDM2", "p53"), ("ZMAT3", "p53"), ("RRM2B", "p53"), ("BTG2", "p53"),
            ("SESN1", "p53"), ("SESN2", "p53"), ("TP53I3", "p53"), ("TP53INP1", "p53"), ("FAS", "p53"),
            ("MKI67", "prolif"), ("TOP2A", "prolif"), ("CCNB1", "prolif"), ("LMNB1", "prolif"),
            ("CDKN2A", "sen"), ("IL6", "sasp"), ("CXCL8", "sasp"), ("IL1A", "sasp"), ("MMP3", "sasp")]
    cols = [("inter_mean", "End of\nOSKM"), ("fail_mean", "Failed"), ("tr_mean", "Reprog.")]
    M = np.array([[markers.loc[g, c] for c, _ in cols] for g, _ in rows])
    axe = mm_axes(fig, 136, y0, 21, h)
    axe.imshow(np.clip(M, -2, 2), cmap=DIV, vmin=-2, vmax=2, aspect="auto", interpolation="nearest")
    axe.set_xticks(range(len(cols)), [c for _, c in cols], fontsize=6)
    axe.set_yticks(range(len(rows)), [gene(g) for g, _ in rows], fontsize=5.5)
    axe.tick_params(length=0, pad=1.5)
    for s in axe.spines.values():
        s.set_visible(False)
    for b in [10.5, 14.5, 15.5]:
        axe.axhline(b, color="white", lw=1.2)
    axe.xaxis.tick_top()
    cax = mm_axes(fig, 159.5, y0 + 12, 2, 22)
    cb = fig.colorbar(axe.images[0], cax=cax, ticks=[-2, 0, 2])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=1.5, labelsize=6)
    cb.set_label("Mean vs control (log2)", fontsize=6, labelpad=1)
    panel_letter(fig, axe, "E", dx_mm=-15, dy_mm=7)
    audit_text(fig)
    save(fig, str(F / "fig1"))


def fig2():
    fig = new_figure(60)
    y0, h = 15, 38
    gd = pd.read_csv(R / "gene_deltas.tsv", sep="\t")
    # ------------------------------------------------------------ A: gene-wise change against the senescence consensus
    axa = mm_axes(fig, 12, y0, 30, h)
    style_axes(axa)
    x = gd.senescence_consensus.clip(-4, 4)
    y = gd.transient_minus_control.clip(-4, 4)
    hb = axa.hexbin(x, y, gridsize=28, bins="log", cmap=mcolors.ListedColormap(["#eef2fa"] + list(PAL_SEQ())),
                    mincnt=1, linewidths=0, extent=(-4, 4, -4, 4))
    for g in ["CDKN1A", "GDF15", "MKI67"]:
        r = gd[gd.gene == g].iloc[0]
        axa.scatter([r.senescence_consensus], [r.transient_minus_control], s=10, color=REP, lw=0, zorder=3)
        axa.text(r.senescence_consensus + 0.25, r.transient_minus_control + 0.15, gene(g), fontsize=5.5, zorder=3)
    axa.axhline(0, color=INK, lw=0.3, ls=(0, (2, 2)))
    axa.axvline(0, color=INK, lw=0.3, ls=(0, (2, 2)))
    axa.set_xlim(-4, 4)
    axa.set_ylim(-4, 4)
    axa.set_xlabel("Senescence, mean of 8 models (log2)")
    axa.set_ylabel("Reprogrammed vs control (log2)")
    panel_letter(fig, axa, "A", dx_mm=-10)

    # ------------------------------------------------------------ B: correlation with senescence, per comparison
    axb = mm_axes(fig, 52, y0, 28, h)
    style_axes(axb)
    pr = pd.read_csv(R / "rho_pairs.tsv", sep="\t")
    order = [("transient", "Reprog.", REP), ("failed", "Failed", FAIL),
             ("transient_vs_failed", "Reprog. vs failed", PAL["mauve"]), ("intermediate", "End of OSKM", INTER)]
    for i, (k, lab, c) in enumerate(order):
        v = pr[pr.comparison == k].rho.values
        axb.bar(i, N["summary"][f"rho_{k}"], width=0.62, color=c, alpha=0.45, lw=0)
        axb.scatter(i + np.linspace(-0.16, 0.16, len(v)), v, s=5, color=c, lw=0, zorder=3)
    axb.axhline(0, color=INK, lw=0.4)
    axb.set_xticks(range(len(order)), [o[1] for o in order], fontsize=5.5, rotation=45, ha="right", rotation_mode="anchor")
    axb.set_ylabel("Spearman correlation\nwith senescence")
    axb.set_xlim(-0.6, len(order) - 0.4)
    panel_letter(fig, axb, "B", dx_mm=-11)

    # ------------------------------------------------------------ C: named genes in senescence and after reprogramming
    axc = mm_axes(fig, 90, y0, 30, h)
    style_axes(axc)
    sm = pd.read_csv(R / "senescence_markers.tsv", sep="\t")
    gl = ["CDKN1A", "GDF15", "CDKN2A", "IL6", "LMNB1", "MKI67"]
    for i, g in enumerate(gl):
        v = sm[sm.gene == g].log2fc.values
        axc.scatter(i - 0.15 + np.linspace(-0.08, 0.08, len(v)), v, s=5, color=PAL["ink2"], lw=0, zorder=2)
        axc.scatter([i + 0.2], [markers.loc[g, "tr_mean"]], s=16, marker="D", color=REP, lw=0, zorder=3)
    axc.axhline(0, color=INK, lw=0.4, ls=(0, (2, 2)))
    axc.set_xticks(range(len(gl)), [gene(g) for g in gl], rotation=45, ha="right", rotation_mode="anchor", fontsize=5.5)
    axc.set_xlim(-0.6, len(gl) - 0.4)
    axc.set_ylabel("Change (log2)")
    axc.scatter([], [], s=5, color=PAL["ink2"], label="Senescence models")
    axc.scatter([], [], s=12, marker="D", color=REP, label="Reprogrammed")
    axc.legend(loc="lower left", bbox_to_anchor=(-0.02, -0.03), handletextpad=0.1)
    panel_letter(fig, axc, "C", dx_mm=-10)

    # ------------------------------------------------------------ D: rejuvenation index
    axd = mm_axes(fig, 130, y0, 16, h)
    style_axes(axd)
    s = N["summary"]
    vals = [s["rejuv_transient"], s["rejuv_transient"] * s["rejuv_retained_strict"],
            s["rejuv_transient"] * s["rejuv_retained_loose"], s["rejuv_failed"]]
    cs = [REP, PAL["magenta_light"], PAL["magenta_light"], FAIL]
    axd.bar(range(4), vals, color=cs, width=0.7, lw=0)
    axd.set_xticks(range(4), ["Reprog.", "Strict removal", "Loose removal", "Failed"], rotation=45, ha="right", rotation_mode="anchor",
                   fontsize=5.5)
    axd.set_ylabel("Rejuvenation index (log2)")
    axd.set_xlim(-0.6, 3.6)
    panel_letter(fig, axd, "D", dx_mm=-10)

    # ------------------------------------------------------------ E: identity and transgene genes
    axe = mm_axes(fig, 156, y0, 14, h)
    style_axes(axe)
    gl = ["ANPEP", "PRRX1", "POU5F1", "SOX2"]
    for i, g in enumerate(gl):
        axe.bar(i - 0.2, markers.loc[g, "fail_mean"], width=0.38, color=FAIL, lw=0)
        axe.bar(i + 0.2, markers.loc[g, "tr_mean"], width=0.38, color=REP, lw=0)
    axe.axhline(0, color=INK, lw=0.4)
    axe.set_xticks(range(len(gl)), [gene(g) for g in gl], rotation=45, ha="right", rotation_mode="anchor", fontsize=5.5)
    axe.set_xlim(-0.6, len(gl) - 0.4)
    axe.set_ylabel("Mean vs control (log2)")
    panel_letter(fig, axe, "E", dx_mm=-10)
    audit_text(fig)
    save(fig, str(F / "fig2"))


def PAL_SEQ():
    from figstyle import SEQ_BLUE
    return SEQ_BLUE[1:]


if __name__ == "__main__":
    F.mkdir(exist_ok=True)
    fig1()
    fig2()
    SITE.mkdir(parents=True, exist_ok=True)
    for k in ["fig1", "fig2"]:
        shutil.copy(F / f"{k}.png", SITE / f"{k}.png")
    print("figures written")
