#!/usr/bin/env python3
"""Figures 1 and 2 for poison-exon-dosage. Reads results/ and numbers.json only; writes figures/fig{1,2}.{pdf,png}
and copies the PNGs to site/assets/figures/poison-exon-dosage/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as st
from matplotlib.patches import FancyBboxPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "poison-exon-dosage"
N = json.load(open(HERE / "numbers.json"))
C_SON, C_CTL, C_NULL, C_PROD = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["blue"]


def octiles(x, n, d, q=8):
    edges = np.quantile(x, np.linspace(0, 1, q + 1))
    b = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, q - 1)
    return np.array([[np.median(x[b == i]), n[b == i].sum() / d[b == i].sum()] for i in range(q)])


def fig1():
    fig = new_figure(height_mm=124)
    # ---------------------------------------------------------------- A: schematic
    ax = mm_axes(fig, 3, 70, 56, 48)
    ax.set_xlim(0, 10)
    ax.set_ylim(0.2, 10.6)
    ax.axis("off")

    def gene_model(y, label, k):
        ax.plot([0.2, 9.8], [y, y], color=INK, lw=0.6)
        for x0 in (0.3, 8.5):
            ax.add_patch(Rectangle((x0, y - 0.35), 1.2, 0.7, facecolor=PAL["blue_light"], edgecolor="none"))
        ax.add_patch(Rectangle((4.6, y - 0.3), 0.8, 0.6, facecolor=PAL["magenta"], edgecolor="none"))
        ax.text(0.2, y + 1.35, label, ha="left", va="bottom")
        xs = np.linspace(1.5, 8.5, 60)
        ax.plot(xs, y - 0.45 - 0.9 * np.sin(np.pi * (xs - 1.5) / 7.0), color=C_PROD, lw=2.2 - k)
        for a_, b_ in ((1.5, 4.6), (5.4, 8.5)):
            xx = np.linspace(a_, b_, 40)
            ax.plot(xx, y + 0.45 + 0.6 * np.sin(np.pi * (xx - a_) / (b_ - a_)), color=C_SON, lw=0.6 + 1.4 * k)
    gene_model(7.2, f"two copies of {gene('SON')}", 0.0)
    gene_model(2.6, "three copies (trisomy 21, tumor gains)", 0.9)
    ax.text(5.0, 5.75, "productive mRNA", ha="center", va="top")
    ax.text(5.0, 1.15, "smaller productive fraction", ha="center", va="top")
    ax.text(5.0, 9.75, "poison exon", ha="center", va="bottom")
    ax.plot([5.0, 5.0], [9.65, 7.6], color=INK, lw=0.5)
    panel_letter(fig, ax, "A", dx_mm=0)

    # ---------------------------------------------------------------- B: CCLE share vs copy number
    L = pd.read_csv(RES / "ccle_son_lines.tsv", sep="\t")
    L = L[(L.den >= 20) & np.isfinite(L.cn_ratio)]
    x = np.log2(L.cn_ratio.clip(0.25, 4).to_numpy())
    ax = mm_axes(fig, 78, 76, 40, 40)
    style_axes(ax)
    ax.scatter(x, L.exit / L.den, s=1.5, color=PAL["mid2"], lw=0, rasterized=True)
    o = octiles(x, L.exit.to_numpy(), L.den.to_numpy())
    ax.plot(o[:, 0], o[:, 1], color=C_SON, lw=1.2, marker="o", ms=2.5)
    ax.set_xlim(-1.6, 1.6)
    ax.set_ylim(0, max(0.7, float((L.exit / L.den).max()) + 0.03))   # every line drawn (highest share 0.83)
    ax.set_xlabel(f"{gene('SON')} copy ratio (log2)")
    ax.set_ylabel("Poison-exon share")
    panel_letter(fig, ax, "B", dx_mm=-11)

    # ---------------------------------------------------------------- C: TCGA by 21q arm
    ax = mm_axes(fig, 134, 76, 34, 40)
    style_axes(ax)
    labs = ["loss", "neutral", "gain"]
    vals = [N[f"tcga_arm_{k}_share"] for k in labs]
    ax.bar(range(3), vals, width=0.62, color=[PAL["blue_light"], PAL["mid2"], C_SON])
    ax.set_xticks(range(3), ["21q loss", "neutral", "21q gain"])
    ax.set_ylim(0, 0.25)
    ax.set_ylabel("Poison-exon share, tumors")
    panel_letter(fig, ax, "C", dx_mm=-11)

    # ---------------------------------------------------------------- D: trisomy 21 forest
    C = pd.read_csv(RES / "t21_cohorts.tsv", sep="\t")
    S = pd.read_csv(RES / "son_controls.tsv", sep="\t")
    E = S[S.kind == "engineered aneuploidy"]
    order = ["Fibroblasts, unrelated donors (Letourneau)", "Fibroblasts (Sullivan)", "Fibroblasts (Nixon)",
             "Lymphoblastoid lines (Sullivan)", "Monocytes (Sullivan)", "T cells (Sullivan)",
             "White blood cells (Human Trisome Project)", "Fibroblasts, discordant twins (Letourneau)",
             "Stem cells, discordant twins (Hibaoui)", "Stem cells, isogenic (Gonzales)",
             "Neurons, isogenic (Gonzales)", "Neural progenitors, isogenic (Xu)", "Interneurons (Huo)"]
    if set(order) != set(C.cohort):
        raise RuntimeError("cohort list changed")
    C = C.set_index("cohort").loc[order].reset_index()
    # cohort and engineered-line intervals use the t quantile of each model's residual df, as their p-values do;
    # the random-effects estimate uses the normal quantile
    rows = [(c.cohort, c.son_dlogit, c.son_se * st.t.ppf(0.975, max(c.son_df, 1)), c.resp_other_median, C_SON)
            for c in C.itertuples()]
    rows += [("Pooled, one cohort per donor group", N["t21_re_dlogit"], 1.959964 * N["t21_re_se"], np.nan, INK)]
    rows += [(f"{c.comparison} (engineered)", c.dlogit, c.se * st.t.ppf(0.975, max(c.df, 1)), np.nan,
              C_SON if "21" in c.comparison else PAL["ink2"]) for c in E.itertuples()]
    ax = mm_axes(fig, 62, 11, 52, 51)
    style_axes(ax)
    ys = []
    y = 0
    for i, (lab, d, hw, cm, col) in enumerate(rows):
        if i in (len(C), len(C) + 1):
            y += 0.6
        ys.append(y)
        if lab.startswith("Pooled"):
            ax.fill([d - hw, d, d + hw, d], [y, y - 0.35, y, y + 0.35], color=INK, lw=0)
        else:
            ax.plot([d - hw, d + hw], [y, y], color=col, lw=0.8)
            ax.plot(d, y, "o", color=col, ms=2.8)
        if np.isfinite(cm):
            ax.plot(cm, y, "D", color=PAL["mid"], ms=2.0, mew=0)
        y += 1
    ax.axvline(0, color=INK, lw=0.5)
    # display names: the SRP186520 cohort is labeled by its publication (Bordi et al. 2019, reference list)
    ax.set_yticks(ys, [lab.replace(" (Human Trisome Project)", " (Trisome Project)").replace(" (Nixon)", " (Bordi)")
                       for lab, *_ in rows])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(ys[-1] + 0.7, -0.7)
    ax.set_xlim(-2.2, 3.6)
    ax.set_xlabel("Change in poison-exon share, extra copy (logit)")
    panel_letter(fig, ax, "D", dx_mm=-58)

    # ---------------------------------------------------------------- E: where the extra transcripts go
    ax = mm_axes(fig, 134, 16, 34, 44)
    style_axes(ax)
    labs = ["poison", "both", "productive"]
    vals = [N[f"son_reads_{k}_slope"] for k in labs]
    lo = [N[f"son_reads_{k}_ci_lo"] for k in labs]
    hi = [N[f"son_reads_{k}_ci_hi"] for k in labs]
    cols = [C_SON, PAL["violet_mid"], C_PROD]
    ax.bar(range(3), vals, width=0.62, color=cols)
    ax.errorbar(range(3), vals, yerr=[np.subtract(vals, lo), np.subtract(hi, vals)], fmt="none", ecolor=INK, lw=0.6,
                capsize=1.5)
    G = pd.read_csv(RES / "ccle_gene_read_slopes.tsv", sep="\t")
    ax.axhspan(G.slope.quantile(0.25), G.slope.quantile(0.75), color=PAL["faint"], zorder=0, lw=0)
    ax.axhline(G.slope.median(), color=PAL["mid"], lw=0.6, ls="--", zorder=0.5)
    ax.axhline(1, color=INK, lw=0.5, ls=":")
    ax.set_xticks(range(3), ["poison", "both", "productive"])
    ax.set_ylabel(f"{gene('SON')} reads per copy doubling (log2)")
    ax.set_ylim(0, 2.8)
    panel_letter(fig, ax, "E", dx_mm=-11)
    audit_text(fig)
    save(fig, str(FIG / "fig1"))


def fig2():
    fig = new_figure(height_mm=104)
    # ---------------------------------------------------------------- A: tail of t, observed vs null
    R = pd.read_csv(RES / "ccle_glm.tsv", sep="\t")
    R = R[R.converged]
    ax = mm_axes(fig, 13, 60, 38, 38)
    style_axes(ax)
    grid = np.linspace(0, 12, 121)
    for s_, col in (("NSE", C_SON), ("CTRL", C_CTL)):
        x = R[R.set == s_]
        t = x.t.to_numpy()
        nt = x[["null_t1", "null_t2", "null_t3"]].to_numpy().ravel()
        nt = nt[np.isfinite(nt)]
        ax.plot(grid, [(t > g).mean() for g in grid], color=col, lw=1.0)
        ax.plot(grid, [(nt > g).mean() for g in grid], color=col, lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 1)
    ax.set_xlim(0, 12)
    ax.set_xlabel("Copy-number t statistic")
    ax.set_ylabel("Fraction of junctions above")
    ax.plot([], [], color=C_SON, lw=1.0, label="poison junctions")
    ax.plot([], [], color=C_CTL, lw=1.0, label="NMD-insensitive controls")
    ax.plot([], [], color=PAL["ink2"], lw=0.8, ls="--", label="random-gene null")
    ax.legend(loc="upper right", fontsize=6)
    panel_letter(fig, ax, "A", dx_mm=-11)

    # ---------------------------------------------------------------- B: splicing-factor controls, lines vs tumors
    sr = pd.read_csv(RES / "ccle_sr_controls.tsv", sep="\t")
    tg = pd.read_csv(RES / "tcga_targets.tsv", sep="\t").set_index("gene")
    ax = mm_axes(fig, 69, 60, 38, 38)
    style_axes(ax)
    xs = sr.t.to_numpy()
    ys = tg.loc[sr.gene, "t"].to_numpy()
    passes = tg.loc[sr.gene, "passes"].astype(str).eq("True").to_numpy() & sr["pass"].to_numpy()
    ax.scatter(xs[passes], ys[passes], s=9, color=C_CTL, lw=0, label="controls")
    ax.scatter(xs[~passes], ys[~passes], s=9, facecolor="white", edgecolor=C_CTL, lw=0.6)
    ax.scatter([N["son_ccle_t"]], [N["tcga_son_t"]], s=14, color=C_SON, lw=0)
    ax.text(N["son_ccle_t"] + 1, N["tcga_son_t"], gene("SON"), va="center", fontsize=6)
    thr = N["nse_fdr05_threshold"]
    ax.axvline(thr, color=PAL["mid"], lw=0.6, ls="--")
    for g in ("HNRNPL", "HNRNPA2B1"):
        i = list(sr.gene).index(g)
        ax.text(xs[i] + 0.8, ys[i], gene(g), va="center", fontsize=6)
    ax.set_xlim(0, 34)
    ax.set_ylim(-2, 62)
    ax.set_xlabel("t, cancer cell lines")
    ax.set_ylabel("t, tumors")
    panel_letter(fig, ax, "B", dx_mm=-11)

    # ---------------------------------------------------------------- C: neighbor test
    ax = mm_axes(fig, 125, 60, 42, 38)
    style_axes(ax)
    labs, vals = [], []
    for d in ("AtoB", "BtoA"):
        for s_ in ("3Mb", "15Mb"):
            labs.append(f"{s_.replace('Mb', ' Mb')}\n{'A→B' if d == 'AtoB' else 'B→A'}")
            vals.append(100 * N[f"nb_{d}_{s_}_frac"])
    ax.bar(range(4), vals, width=0.62, color=[PAL["violet_mid"], C_SON, PAL["violet_mid"], C_SON])
    ax.axhline(50, color=INK, lw=0.5, ls=":")
    ax.set_xticks(range(4), labs)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Own gene beats neighbor (%)")
    panel_letter(fig, ax, "C", dx_mm=-11)

    # ---------------------------------------------------------------- D: blastocysts
    B = pd.read_csv(RES / "blastocyst_classes.tsv", sep="\t").set_index("cls")
    ax = mm_axes(fig, 13, 10, 50, 36)
    style_axes(ax)
    names = {"responsive": "responsive\npoison", "nse_other": "other\npoison", "control": "NMD-insensitive\ncontrols"}
    for j, (k, lab) in enumerate(names.items()):
        for dx, side, col in ((-0.17, "loss", PAL["blue"]), (0.17, "gain", C_SON)):
            v = B.loc[k, f"{side}_logor"]
            se = B.loc[k, f"{side}_se"]
            ax.plot([j + dx] * 2, [v - 1.96 * se, v + 1.96 * se], color=col, lw=0.8)
            ax.plot(j + dx, v, "o", color=col, ms=3)
            ax.plot([j + dx - 0.1, j + dx + 0.1], [B.loc[k, f"{side}_null_median"]] * 2, color=PAL["ink2"], lw=0.8)
    ax.axhline(0, color=INK, lw=0.5)
    ax.set_xticks(range(3), list(names.values()))
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylabel("Log odds ratio vs two copies")
    ax.plot([], [], "o", color=C_SON, ms=3, label="one extra copy")
    ax.plot([], [], "o", color=PAL["blue"], ms=3, label="one copy lost")
    ax.plot([], [], color=PAL["ink2"], lw=0.8, label="null median")
    ax.legend(loc="lower left", fontsize=6, ncol=1, bbox_to_anchor=(0.5, 0.0))
    ax.set_ylim(-0.75, 0.5)
    panel_letter(fig, ax, "D", dx_mm=-11)

    # ---------------------------------------------------------------- E: headroom
    G = pd.read_csv(RES / "gtex_son_tissues.tsv", sep="\t")
    S = pd.read_csv(RES / "son_controls.tsv", sep="\t").set_index("comparison")
    ax = mm_axes(fig, 113, 10, 55, 36)
    style_axes(ax)
    rows = [("HeLa", S.loc["HeLa SMG6+SMG7 knockdown", "share_ref"], S.loc["HeLa SMG6+SMG7 knockdown", "share_test"]),
            ("H9 stem cells", S.loc["H9 stem cells, UPF1 knockdown", "share_ref"],
             S.loc["H9 stem cells, UPF1 knockdown", "share_test"])]
    for i, (lab, a, b) in enumerate(rows):
        ax.plot([a, b], [i, i], color=PAL["mid"], lw=0.8)
        ax.plot(a, i, "o", color=PAL["blue"], ms=3)
        ax.plot(b, i, "o", color=C_SON, ms=3)
    cns, oth = G[G.cns], G[~G.cns & ~G.cultured]
    jit = lambda n: np.resize([-0.14, 0.0, 0.14], n)  # noqa: E731
    ax.scatter(cns.sort_values("share").share, 2.0 + jit(len(cns)), s=6, color=PAL["blue"], lw=0)
    ax.scatter(oth.sort_values("share").share, 3.0 + jit(len(oth)), s=6, color=PAL["mid"], lw=0)
    ax.set_yticks(range(4), ["HeLa, NMD blocked", "H9 stem cells, NMD blocked", "Brain and spinal cord",
                             "Other adult tissues"])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(3.6, -0.6)
    ax.set_xlim(0, 0.62)
    ax.set_xlabel("Poison-exon share")
    ax.plot([], [], "o", color=PAL["blue"], ms=3, label="steady state")
    ax.plot([], [], "o", color=C_SON, ms=3, label="NMD inhibited")
    ax.legend(loc="center right", fontsize=6, bbox_to_anchor=(1.0, 0.5))
    panel_letter(fig, ax, "E", dx_mm=-40)
    audit_text(fig)
    save(fig, str(FIG / "fig2"))


def main():
    FIG.mkdir(exist_ok=True)
    SITE.mkdir(parents=True, exist_ok=True)
    fig1()
    fig2()
    for f in ("fig1.png", "fig2.png"):
        shutil.copyfile(FIG / f, SITE / f)


if __name__ == "__main__":
    main()
