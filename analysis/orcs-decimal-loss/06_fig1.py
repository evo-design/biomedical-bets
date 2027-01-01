"""Figure 1: the large values in three ORCS records are fold changes of 1 or more without their decimal point.

Reads results/ only. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/orcs-decimal-loss/.
"""
import csv
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from common import FIGS, RES, SITE  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import PAL  # noqa: E402

GREY, MAG, BLUE, INK2 = PAL["mid"], PAL["magenta"], PAL["blue"], PAL["ink2"]


def read_tsv(name):
    with open(RES / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    fig = fs.new_figure(58)
    H = 58

    # ---------------- (A) schematic: four rows of the authors' table for screen 2373
    ax = fs.mm_axes(fig, 3, 6, 42, H - 12)
    ax.set_xlim(0, 42)
    ax.set_ylim(0, 46)
    ax.axis("off")
    ex = read_tsv("examples_2373.tsv")
    ax.text(1, 43, "Gene", fontsize=6, va="center")
    ax.text(10, 43, "Current file", fontsize=6, va="center")
    ax.text(26.5, 43, "ORCS 2373", fontsize=6, va="center")
    ax.plot([0.5, 40.5], [40.5, 40.5], color=INK2, lw=0.4)
    for i, r in enumerate(ex):
        y = 35 - i * 8.5
        changed = r["authors_v4"].strip() != r["orcs"].replace(".0", "").strip() and r["orcs"] != r["authors_v4"]
        orcs = r["orcs"]
        if orcs.endswith(".0"):
            orcs = orcs[:-2]
        if orcs == "-":
            orcs = "missing"
        ax.text(1, y, fs.gene(r["gene"]), fontsize=6, va="center")
        ax.text(10, y, r["authors_v4"], fontsize=6, va="center")
        ax.annotate("", xy=(25.8, y), xytext=(20.2, y),
                    arrowprops=dict(arrowstyle="-|>", lw=0.6, color=MAG if changed else GREY, mutation_scale=6))
        ax.text(26.5, y, orcs, fontsize=6, va="center")
        if r["gene"] == "RPS29":
            ax.text(26.5, y - 3.2, f"(cell read as {r['authors_v3_cell']})", fontsize=5, va="center", color=fs.INK)
    fs.panel_letter(fig, ax, "A", dx_mm=-2.5, dy_mm=0.5)

    # ---------------- (B) distribution of |log2FC| in ORCS 2373, as stored
    vals = read_tsv("values_2373.tsv")
    stored = np.array([float(r["stored"]) for r in vals])
    restored = np.array([float(r["restored"]) for r in vals])
    lost = np.array([r["lost"] == "1" for r in vals])
    ax = fs.mm_axes(fig, 57, 9, 31, H - 16)
    fs.style_axes(ax)
    edges = np.arange(-4.0, 5.01, 0.125)
    good = np.abs(stored[~lost])
    good = good[good > 1e-4]
    ax.hist(np.log10(good), bins=edges, color=GREY, label="Intact", zorder=2)
    ax.hist(np.log10(np.abs(stored[lost])), bins=edges, color=MAG, label="As stored", zorder=3)
    ax.hist(np.log10(np.abs(restored[lost])), bins=edges, histtype="step", color=BLUE, lw=0.9,
            label="Decimal restored", zorder=4)
    ax.set_yscale("log")
    ax.set_ylim(0.8, 3e4)
    ax.set_xlim(-4, 5)
    ax.set_xticks([-4, -2, 0, 2, 4])
    ax.set_xticklabels(["0.0001", "0.01", "1", "100", "10,000"])
    ax.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xlabel("|log2 fold change|, ORCS 2373")
    ax.set_ylabel("Genes")
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 1.04), fontsize=5.5)
    fs.panel_letter(fig, ax, "B")

    # ---------------- (C) ORCS 2373 against the authors' current file: ratio is a power of ten
    pairs = read_tsv("orcs_vs_v4_2373.tsv")
    o = np.array([float(r["orcs_stored"]) for r in pairs])
    v = np.array([float(r["authors_v4"]) for r in pairs])
    lp = np.array([r["lost"] == "1" for r in pairs])
    keep = np.abs(v) >= 0.05
    ax = fs.mm_axes(fig, 99, 9, 29, H - 16)
    fs.style_axes(ax)
    m = keep & ~lp
    ax.scatter(np.abs(v[m]), o[m] / v[m], s=2.5, color=GREY, lw=0, rasterized=True, zorder=2, label="Intact")
    m = keep & lp
    ax.scatter(np.abs(v[m]), o[m] / v[m], s=5, color=MAG, lw=0, zorder=3, label="Lost decimal")
    ax.set_yscale("log")
    ax.set_ylim(0.1, 1e5)
    ax.set_yticks([1, 10, 100, 1000, 10000])
    ax.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
    ax.minorticks_off()
    ax.set_xlim(0, 3.6)
    ax.set_xticks([0, 1, 2, 3])
    ax.axvline(1, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xlabel("|log2 fold change|, current file")
    ax.set_ylabel("ORCS value / file value")
    ax.legend(loc="lower right", bbox_to_anchor=(1.04, -0.02), fontsize=5.5, markerscale=1.6)
    fs.panel_letter(fig, ax, "C")

    # ---------------- (D) Zhang Table S1 guides: stored fold change against the one recomputed from the stored means
    g = read_tsv("guide_recompute.tsv")
    calc = np.array([float(r["lfc_recomputed"]) for r in g])
    st = np.array([float(r["lfc_as_stored"]) for r in g])
    gl = np.array([r["lfc_cell"] == "lost" for r in g])
    keep = np.abs(calc) >= 0.05
    ax = fs.mm_axes(fig, 141, 9, 28, H - 16)
    fs.style_axes(ax)
    m = keep & ~gl
    ax.scatter(np.abs(calc[m]), st[m] / calc[m], s=2.5, color=GREY, lw=0, rasterized=True, zorder=2, label="Stored as text")
    m = keep & gl
    ax.scatter(np.abs(calc[m]), st[m] / calc[m], s=5, color=MAG, lw=0, zorder=3, label="Stored as number")
    ax.set_yscale("log")
    ax.set_ylim(0.1, 1e5)
    ax.set_yticks([1, 10, 100, 1000, 10000])
    ax.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
    ax.minorticks_off()
    ax.set_xlim(0, 3.6)
    ax.set_xticks([0, 1, 2, 3])
    ax.axvline(1, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xlabel("|log2 fold change| from means")
    ax.set_ylabel("Stored value / value from means")
    ax.legend(loc="lower right", bbox_to_anchor=(1.04, -0.02), fontsize=5.5, markerscale=1.6)
    fs.panel_letter(fig, ax, "D")

    fs.audit_text(fig)
    FIGS.mkdir(parents=True, exist_ok=True)
    fs.save(fig, str(FIGS / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(FIGS / "fig1.png", SITE / "fig1.png")


if __name__ == "__main__":
    main()
