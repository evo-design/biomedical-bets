"""Figure 1 from results/ and numbers.json (no network, no randomness)."""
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
SITE = A.parents[1] / "site" / "assets" / "figures" / "dual-receptor-nuclei"
N = json.load(open(A / "numbers.json"))
S = N["summary"]
HYB, D1M, D2M, OTHER = PAL["magenta"], PAL["blue"], PAL["blue_light"], PAL["mid"]


def fig1():
    fig = new_figure(98)
    # ---------------------------------------------------------------- A: what the dual gate catches, and what it misses
    ax = mm_axes(fig, 26, 58, 66, 32)
    style_axes(ax)
    lab = {k: v["n"] for k, v in N["dual_labels"].items()}
    tot = sum(lab.values())
    row1 = [(lab["D1/D2-Hybrid"], HYB, "hybrid"), (lab["D1-Matrix"], D1M, "D1 matrix"),
            (lab["D1-Striosome"], PAL["dusty"], "D1 strio."),
            (lab["D2-Matrix"] + lab["D2-Striosome"], D2M, "D2"),
            (tot - lab["D1/D2-Hybrid"] - lab["D1-Matrix"] - lab["D1-Striosome"] - lab["D2-Matrix"] - lab["D2-Striosome"], OTHER, "")]
    h = S["hybrids"]
    row0 = [(S["hybrids_pass_gate"], HYB, "both genes"), (S["hybrids_d1_only"], PAL["magenta_light"], gene("DRD1") + " only"),
            (S["hybrids_d2_only"], PAL["wheat"], ""), (S["hybrids_neither"], OTHER, "")]
    for y, row, n_tot in [(1, row1, tot), (0, row0, h)]:
        left = 0
        for n, c, name in row:
            w = 100 * n / n_tot
            ax.barh([y], [w], left=left, color=c, height=0.62, lw=0)
            if name:
                ax.text(left + w / 2, y, name, ha="center", va="center", fontsize=6)
            left += w
    ax.set_yticks([1, 0])
    ax.set_yticklabels(["Nuclei with\n" + gene("DRD1") + " and " + gene("DRD2"), "Hybrid-labeled\nnuclei"])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.5, 1.5)
    ax.set_xlabel("Share of nuclei (%)")
    panel_letter(fig, ax, "A", dx_mm=-24, dy_mm=2)

    # ---------------------------------------------------------------- B: RXFP1 detection by receptor group
    ax = mm_axes(fig, 110, 56, 58, 34)
    style_axes(ax, grid=True)
    g = N["groups"]
    ds = [("GSE225158", "GSE225158"), ("GSE293075", "GSE293075"), ("GSE161045", "GSE161045")]
    grp = [("D1-only", PAL["blue"], gene("DRD1") + " only"), ("D2-only", PAL["blue_light"], gene("DRD2") + " only"),
           ("dual", PAL["violet_mid"], "both")]
    w = 0.22
    for j, (k, c, name) in enumerate(grp):
        ax.bar(np.arange(3) + (j - 1) * w, [g[d][k]["rxfp1_pct"] for d, _ in ds], width=w, color=c, lw=0, label=name)
    ax.bar([0 + 2 * w], [g["GSE225158"]["hybrid label"]["rxfp1_pct"]], width=w, color=HYB, lw=0, label="hybrid label")
    ax.set_xticks(np.arange(3))
    ax.set_xticklabels([d[1] for d in ds])
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Nuclei with " + gene("RXFP1") + " (%)")
    ax.legend(loc="upper right", ncol=2, columnspacing=0.8, handlelength=1.0, handletextpad=0.3)
    panel_letter(fig, ax, "B", dx_mm=-11)

    # ---------------------------------------------------------------- C: hybrid share among dual nuclei by depth
    ax = mm_axes(fig, 16, 12, 44, 30)
    style_axes(ax, grid=True)
    q = pd.read_csv(R / "gse225158_quartiles.tsv", sep="\t")
    ax.bar(q.umi_quartile, 100 * q.frac, color=HYB, width=0.62, lw=0)
    ax.set_xticks(q.umi_quartile)
    ax.set_xticklabels([f"Q{i}" for i in q.umi_quartile])
    ax.set_ylim(0, 60)
    ax.set_xlabel("UMI quartile of spiny nuclei")
    ax.set_ylabel("Dual nuclei with\nhybrid label (%)")
    panel_letter(fig, ax, "C", dx_mm=-12)

    # ---------------------------------------------------------------- D: GSE225158 per donor
    ax = mm_axes(fig, 86, 12, 26, 30)
    style_axes(ax, grid=True)
    pc = pd.read_csv(R / "gse225158_cases.tsv", sep="\t")
    v = np.sort(100 * pc.frac.to_numpy())
    ax.scatter((np.arange(len(v)) % 5 - 2) * 0.07, v, s=7, color=HYB, lw=0)
    ax.plot([-0.25, 0.25], [np.median(v)] * 2, color=INK, lw=0.8)
    ax.set_xticks([0])
    ax.set_xticklabels(["GSE225158\ndonors"])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.5, 0.5)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Dual nuclei with\nhybrid label (%)")
    panel_letter(fig, ax, "D", dx_mm=-12)

    # ---------------------------------------------------------------- E: GSE293075 per sample, by region
    ax = mm_axes(fig, 132, 12, 36, 30)
    style_axes(ax, grid=True)
    ps = pd.read_csv(R / "gse293075_samples.tsv", sep="\t")
    for i, reg in enumerate(["Caudate", "Putamen"]):
        v = np.sort(100 * ps.loc[ps.region == reg, "frac"].to_numpy())
        ax.scatter(i + (np.arange(len(v)) % 5 - 2) * 0.07, v, s=7, color=PAL["violet_mid"], lw=0)
        ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color=INK, lw=0.8)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["caudate\nsamples", "putamen\nsamples"])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Dual nuclei with\n" + gene("RXFP1") + " (%)")
    panel_letter(fig, ax, "E", dx_mm=-12)
    audit_text(fig)
    save(fig, str(F / "fig1"))


if __name__ == "__main__":
    F.mkdir(exist_ok=True)
    SITE.mkdir(parents=True, exist_ok=True)
    fig1()
    shutil.copyfile(F / "fig1.png", SITE / "fig1.png")
