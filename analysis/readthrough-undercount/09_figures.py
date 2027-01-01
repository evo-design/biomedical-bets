"""Figures 1 and 2 from results/ and numbers.json (no network, no randomness)."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle, FancyArrowPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, new_figure, style_axes, panel_letter, mm_axes, save, audit_text, gene  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
F = A / "figures"
SITE = A.parents[1] / "site" / "assets" / "figures" / "readthrough-undercount"
N = json.load(open(A / "numbers.json"))
AFF, CLEAN, OPP, OTH = PAL["magenta"], PAL["blue"], PAL["blue"], PAL["mid"]
LABEL = {"GSE161045": "GSE161045", "GSE293075": "GSE293075", "GSE152058": "GSE152058", "Tran2021_NAc": "Tran 2021",
         "GSE180928": "GSE180928", "GSE225158": "GSE225158", "GSE307587": "GSE307587", "GSE327450": "GSE327450",
         "GSE344678": "GSE344678"}


def fig1():
    fig = new_figure(112)
    # ---------------------------------------------------------------- A: schematic of the locus
    ax = mm_axes(fig, 6, 62, 78, 44)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 60)
    ax.axis("off")
    y_s, y_rt, y_a = 48, 36, 24

    def model(x0, x1, y, exons, color, label, lx=None):
        ax.plot([x0, x1], [y, y], color=color, lw=0.8, solid_capstyle="butt")
        for e0, e1 in exons:
            ax.add_patch(Rectangle((e0, y - 2.2), e1 - e0, 4.4, color=color, lw=0))
        ax.text(lx if lx is not None else x0, y + 4.2, label, ha="left", va="bottom", fontsize=6.5)
    ex_s = [(6, 8), (14, 16), (22, 24), (31, 33), (40, 42), (49, 52)]
    ex_a = [(62, 64), (74, 76), (84, 90)]
    model(6, 52, y_s, ex_s, PAL["mid"], gene("SPECC1L"))
    model(6, 90, y_rt, ex_s[:-1] + ex_a, PAL["violet_mid"], gene("SPECC1L") + "-" + gene("ADORA2A") + " (readthrough)")
    model(62, 90, y_a, ex_a, AFF, gene("ADORA2A"), lx=62)
    ax.annotate("", xy=(97, y_s + 9), xytext=(88, y_s + 9),
                arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK, mutation_scale=6))
    ax.text(86, y_s + 9, "same strand", ha="right", va="center", fontsize=6)
    # reads falling in ADORA2A: they overlap ADORA2A and the readthrough gene
    xs = [63, 66.5, 70, 73.5, 77, 80, 83.5, 86.5]
    for i, x in enumerate(xs):
        yy = 11 - (i % 2) * 3.2
        ax.plot([x, x + 2.6], [yy, yy], color=INK, lw=1.0, solid_capstyle="butt")
    ax.plot([61, 61, 91, 91], [y_rt - 4, 3, 3, y_rt - 4], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
    ax.text(58, 8.5, "reads in " + gene("ADORA2A") + "\noverlap two genes:\nnot counted", ha="right", va="center", fontsize=6)
    panel_letter(fig, ax, "A", dx_mm=-4.5, dy_mm=0.5)

    # ---------------------------------------------------------------- B: ADORA2A in D2-only spiny nuclei
    ax = mm_axes(fig, 112, 64, 54, 40)
    style_axes(ax)
    sv = N["survey"]
    ref = pd.read_csv(R / "survey_reference_d2.tsv", sep="\t").iloc[0]
    order = ["GSE161045", "GSE293075", "GSE152058", "Tran2021_NAc", "GSE225158", "GSE307587", "GSE327450", "GSE344678"]
    vals, penk, cols = [], [], []
    for ds in order:
        if ds == "GSE225158":
            vals.append(100 * ref.d2_ADORA2A_frac)
            penk.append(100 * ref.d2_PENK_frac)
        else:
            vals.append(sv[ds]["d2_ADORA2A_pct"])
            penk.append(sv[ds]["d2_PENK_pct"])
        cols.append(AFF if ds in ("GSE161045", "GSE293075", "GSE152058", "Tran2021_NAc") else CLEAN)
    yy = np.arange(len(order))[::-1]
    ax.barh(yy, vals, color=cols, height=0.68, lw=0)
    ax.scatter(penk, yy, s=9, facecolor="white", edgecolor=INK, lw=0.5, zorder=3, label=gene("PENK"))
    ax.set_yticks(yy)
    ax.set_yticklabels([LABEL[d] for d in order])
    ax.set_xlim(0, 100)
    ax.set_xlabel("D2-only spiny nuclei with RNA (%)")
    ax.bar([0], [0], color=AFF, label=gene("ADORA2A") + ", readthrough reference")
    ax.bar([0], [0], color=CLEAN, label=gene("ADORA2A") + ", readthrough-free")
    h, lab = ax.get_legend_handles_labels()
    ax.legend([h[1], h[2], h[0]], [lab[1], lab[2], lab[0]], loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2,
              handletextpad=0.3, columnspacing=0.8, borderaxespad=0.1, handlelength=1.0)
    ax.tick_params(axis="y", length=0)
    panel_letter(fig, ax, "B", dx_mm=-20)

    # ---------------------------------------------------------------- C: genome-wide classes per matrix
    ax = mm_axes(fig, 16, 12, 98, 36)
    style_axes(ax, grid=True)
    order = ["GSE161045", "GSE293075", "GSE152058", "Tran2021_NAc", "GSE180928", "GSE307587", "GSE327450", "GSE344678"]
    w = 0.26
    x = np.arange(len(order))
    for j, (k, c, lab) in enumerate([("same", AFF, "same-strand nested"), ("opposite", OPP, "opposite-strand nested"),
                                     ("other", OTH, "not nested")]):
        v = [100 * sv[d][f"{k}_low"] / sv[d][f"{k}_present"] for d in order]
        ax.bar(x + (j - 1) * w, v, width=w, color=c, lw=0, label=lab)
    ax.set_xticks(x)
    ax.set_xticklabels([LABEL[d] for d in order], rotation=30, ha="right")
    ax.set_ylim(0, 100)
    ax.set_ylabel("Genes 10-fold low (%)")
    ax.axvline(4.5, color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)))
    ax.legend(loc="upper right", ncol=1, bbox_to_anchor=(1.0, 1.06))
    panel_letter(fig, ax, "C", dx_mm=-12)

    # ---------------------------------------------------------------- D: depletion against covered fraction
    ax = mm_axes(fig, 130, 12, 36, 36)
    style_axes(ax, grid=True)
    cb = pd.read_csv(R / "n2_coverage_bins.tsv", sep="\t")
    xx = np.arange(len(cb))
    ax.plot(xx, 100 * cb.frac, color=AFF, marker="o", ms=3, lw=0.8)
    ax.set_xticks(xx)
    ax.set_xticklabels(["0", "<25", "25-50", "50-75", "75-99", "≥99"], rotation=30, ha="right")
    ax.set_ylim(0, 100)
    ax.set_xlabel("Span covered on same strand (%)")
    ax.set_ylabel("Low in both matrices (%)")
    panel_letter(fig, ax, "D", dx_mm=-11)
    audit_text(fig)
    save(fig, str(F / "fig1"))


def fig2():
    fig = new_figure(108)
    runs = [("CTRL1", "GSE161045\ncontrol"), ("PD1", "GSE161045\nParkinson's"), ("PUT1", "GSE293075\nputamen"),
            ("CAU1", "GSE293075\ncaudate")]
    # ---------------------------------------------------------------- A: raw reads vs matrix, nested vs controls
    ax = mm_axes(fig, 14, 64, 70, 38)
    style_axes(ax, grid=True)
    for i, (tag, lab) in enumerate(runs):
        g = pd.read_csv(R / f"raw_{tag}_genes.tsv", sep="\t")
        g = g[g.matrix_umis.notna() & (g.raw_span >= 5)]
        s = np.log10(g.loc[(g.cls == "same") & g.low_both, "R_span"])
        o = np.log10(g.loc[g.cls == "opposite", "R_span"])
        for v, dx, c in [(s, -0.18, AFF), (o, 0.18, OPP)]:
            yv = np.sort(v.to_numpy())
            jit = (np.arange(len(yv)) % 9 - 4) * 0.022   # deterministic spread along x
            ax.scatter(i + dx + jit, yv, s=1.2, color=c, lw=0, alpha=0.8, rasterized=True)
            ax.plot([i + dx - 0.13, i + dx + 0.13], [np.median(yv)] * 2, color=INK, lw=0.8)
    ax.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
    ax.set_xticks(range(len(runs)))
    ax.set_xticklabels([r[1] for r in runs])
    ax.set_ylabel("Raw reads / deposited matrix\n(log10, normalized)")
    ax.scatter([], [], s=6, color=AFF, label="nested, low in both")
    ax.scatter([], [], s=6, color=OPP, label="opposite-strand control")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.98), ncol=2, handletextpad=0.1, columnspacing=0.8, borderaxespad=0)
    ax.set_ylim(-1.5, 4.8)
    panel_letter(fig, ax, "A", dx_mm=-12)

    # ---------------------------------------------------------------- B: ADORA2A raw vs matrix
    ax = mm_axes(fig, 98, 64, 30, 38)
    style_axes(ax, grid=True)
    raw = [N["raw"][t]["ADORA2A_raw"] for t, _ in runs]
    mat = [N["raw"][t]["ADORA2A_matrix"] for t, _ in runs]
    x = np.arange(len(runs))
    ax.bar(x - 0.19, raw, width=0.36, color=AFF, lw=0, label="raw reads")
    ax.bar(x + 0.19, mat, width=0.36, color=PAL["mid"], lw=0, label="deposited")
    ax.set_xticks(x)
    ax.set_xticklabels(["C", "P", "Pu", "Ca"])
    ax.set_ylabel(gene("ADORA2A") + " UMIs per sample")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.08))
    panel_letter(fig, ax, "B", dx_mm=-12)

    # ---------------------------------------------------------------- C: reference feature lists
    ax = mm_axes(fig, 145, 64, 22, 38)
    style_axes(ax)
    fl = N["featurelists"]
    keys = ["10x GRCh38-1.2.0", "10x GRCh38-3.0.0", "10x GRCh38-2020-A (Cell Ranger 4.0 example)", "GENCODE v27 (GSE161045 feature list)",
            "GENCODE v32"]
    labs = ["10x 1.2.0", "10x 3.0.0", "10x 2020-A", "GENCODE v27", "GENCODE v32"]
    tot = N["covering_total"]
    v = [100 * fl[k]["covering_present"] / tot for k in keys]
    yy = np.arange(len(keys))[::-1]
    ax.barh(yy, v, color=[PAL["violet_mid"]] * len(keys), height=0.65, lw=0)
    for y_, k in zip(yy, keys):
        if fl[k]["SPECC1L_ADORA2A"]:
            ax.scatter([104], [y_], marker="s", s=7, color=AFF, lw=0, clip_on=False)
    ax.set_yticks(yy)
    ax.set_yticklabels(labs)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Covering genes\npresent (%)")
    ax.tick_params(axis="y", length=0)
    panel_letter(fig, ax, "C", dx_mm=-17)

    # ---------------------------------------------------------------- D, E: re-count with and without readthrough
    rec = {t: pd.read_csv(R / f"recount_{t}_genes.tsv", sep="\t", index_col=0) for t in ["CTRL1", "PUT1"]}
    # shared axis limit that holds every gene of both panels (log10 of count plus one, rounded up to a half)
    hi = np.ceil(2 * max(np.log10(d[["A_span", "B_span"]].to_numpy().max() + 1) for d in rec.values())) / 2
    for j, (tag, title, letter, x0) in enumerate([("CTRL1", "GSE161045 control, GENCODE v27", "D", 14),
                                                   ("PUT1", "GSE293075 putamen, GENCODE v32", "E", 66)]):
        ax = mm_axes(fig, x0, 12, 38, 38)
        style_axes(ax)
        d = rec[tag]
        for mask, c, s_ in [(d.cls.isin(["other", "unclassified"]), PAL["light"], 0.6), (d.cls == "opposite", OPP, 2.0),
                            ((d.cls == "same") & d.low_both, AFF, 2.0)]:
            ax.scatter(np.log10(d.loc[mask, "A_span"] + 1), np.log10(d.loc[mask, "B_span"] + 1), s=s_, color=c, lw=0,
                       rasterized=True)
        a, b = np.log10(d.loc["ADORA2A", "A_span"] + 1), np.log10(d.loc["ADORA2A", "B_span"] + 1)
        ax.scatter([a], [b], s=10, facecolor="none", edgecolor=INK, lw=0.6)
        ax.annotate(gene("ADORA2A"), (a, b), xytext=(a + 0.5, b + 0.25), fontsize=6,
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
        ax.plot([0, hi], [0, hi], color=PAL["ink2"], lw=0.4, ls=(0, (2, 2)), zorder=0.5)   # under the genes on it
        ax.set_xlim(-0.1, hi)
        ax.set_ylim(-0.1, hi)
        ax.set_xlabel("UMIs, readthrough kept (log10)")
        ax.set_ylabel("UMIs, readthrough removed (log10)")
        ax.text(hi - 0.1, 0.35, title.replace(", ", "\n"), fontsize=6, va="bottom", ha="right")
        panel_letter(fig, ax, letter, dx_mm=-11)

    # ---------------------------------------------------------------- F: span vs exon counting
    ax = mm_axes(fig, 124, 12, 43, 38)
    style_axes(ax, grid=True)
    rc = N["recount"]
    x = np.arange(2)
    for j, (mode, c, lab) in enumerate([("span", AFF, "pre-mRNA (span)"), ("exon", PAL["magenta_light"], "exon only")]):
        v = [rc[f"{t}_{mode}"]["same_pct"] for t in ["CTRL1", "PUT1"]]
        ax.bar(x + (j - 0.5) * 0.36, v, width=0.36, color=c, lw=0, label=lab)
        for xi, vi in zip(x, v):
            ax.text(xi + (j - 0.5) * 0.36, vi + 2, mode, ha="center", va="bottom", fontsize=6)
    ax.set_xticks(x)
    ax.set_xticklabels(["GSE161045\ncontrol", "GSE293075\nputamen"])
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Nested genes restored\n10-fold by removal (%)")
    panel_letter(fig, ax, "F", dx_mm=-12)
    audit_text(fig)
    save(fig, str(F / "fig2"))


if __name__ == "__main__":
    F.mkdir(exist_ok=True)
    SITE.mkdir(parents=True, exist_ok=True)
    fig1()
    fig2()
    for n in ["fig1.png", "fig2.png"]:
        shutil.copyfile(F / n, SITE / n)
