#!/usr/bin/env python3
"""Figure 1: the SLC7A11-proximal element is open in astrocytes and closed outside the brain.

Reads results/ and numbers.json only. Writes figures/fig1.{pdf,png} and copies fig1.png to the site.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
import groups as G  # noqa: E402

R = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "slc7a11-astrocyte-element"
FLOOR = 0.1

GROUPS = [  # (label, selector on the population table, colour)
    ("Astrocytes,\nlargest study", lambda p: p.group == "astro_healthy_big", PAL["magenta"]),
    ("Astrocytes,\nsix other studies", lambda p: p.group == "astro_healthy_other", PAL["magenta"]),
    ("Astrocytes,\ndisease-labeled", lambda p: p.group == "astro_disease", PAL["mauve"]),
    ("Astrocytes,\nglioma", lambda p: p.group == "astro_glioma", PAL["mauve"]),
    ("Other\nbrain cells", lambda p: p.group == "brain_other_healthy", PAL["lavender"]),
    ("Liver", lambda p: (p.group == "periph") & p.liver, PAL["blue"]),
    ("Other healthy\ntissues", lambda p: (p.group == "periph") & ~p.liver, PAL["blue_light"]),
    ("Diseased\ntissues", lambda p: p.group == "periph_disease", PAL["blue_light"]),
    ("Non-malignant\ncells in tumors", lambda p: p.group == "periph_tumor_nonmalignant", PAL["blue_light"]),
    ("Cancer cells", lambda p: p.group == "malignant_nonbrain", PAL["blue_light"]),
]


def panel_locus(fig, num):
    loc = pd.read_csv(R / "locus.tsv", sep="\t")
    genes = pd.read_csv(R / "locus_genes.tsv", sep="\t")
    n_periph = num["periph"]["n_deep"]
    x = (loc["start"] + loc["end"]) / 2 / 1e6
    amin = loc[["astro_big_median", "astro_other_median"]].min(axis=1)
    pon = 100 * loc["periph_deep_n_on"] / n_periph
    is_el = (loc["region_id"] == G.ELEMENT).to_numpy()
    lo, hi = x.min() - 0.005, x.max() + 0.005
    w = 0.0016
    left, width = 21, 146
    a1 = mm_axes(fig, left, 99, width, 17)
    a2 = mm_axes(fig, left, 79, width, 17)
    ag = mm_axes(fig, left, 71, width, 6)
    for ax, y, lab in [(a1, amin, "Astrocytes,\nmedian CPM"), (a2, pon, "Periphery,\n% open")]:
        style_axes(ax)
        ax.bar(x[~is_el], y[~is_el], width=w, color=PAL["mid"], lw=0)
        ax.bar(x[is_el], y[is_el], width=w, color=PAL["magenta"], lw=0)
        ax.set_xlim(lo, hi)
        ax.set_ylabel(lab)
        ax.tick_params(axis="x", labelbottom=False)
    a1.set_ylim(0, 7)
    a1.axhline(G.ON, color=INK, lw=0.5, ls=(0, (3, 2)))
    a2.set_ylim(0, 65)
    xe = float(x[is_el].iloc[0])
    a2.annotate("0%", (xe, 0), xytext=(xe, 18), ha="center", va="bottom", fontsize=6,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=INK))
    prom = loc["region_id"] == "chr4:138242217-138242729"
    xp = float(x[prom].iloc[0])
    a2.text(xp + 0.006, float(pon[prom].iloc[0]) - 2, f"{gene('SLC7A11')} promoter", fontsize=6, va="top")
    ag.set_xlim(lo, hi)
    ag.set_ylim(-1, 1)
    ag.axis("off")
    for g in genes.itertuples():
        s, e = g.start / 1e6, g.end / 1e6
        ag.plot([s, e], [0, 0], color=INK, lw=1.2, solid_capstyle="butt")
        tip = s if g.strand == "-" else e
        d = -0.006 if g.strand == "-" else 0.006
        ag.annotate("", xy=(tip + d, 0), xytext=(tip, 0), arrowprops=dict(arrowstyle="-|>", lw=0.8, color=INK,
                                                                         mutation_scale=6))
        ag.text((s + e) / 2, -0.25, gene(g.gene), ha="center", va="top", fontsize=6)
    ag.plot([xe], [0], marker="v", color=PAL["magenta"], ms=5, mec="none")
    ag.text(xe + 0.006, 0.0, f"element, {num['element']['kb_upstream_of_slc7a11_tss']} kb upstream", fontsize=6,
            va="center")
    a2.tick_params(axis="x", labelbottom=True)
    a2.set_xlabel("")
    ticks = np.arange(np.ceil(lo * 10) / 10, hi, 0.1)
    for ax in (a1, a2):
        ax.set_xticks(ticks)
    a2.set_xticklabels([f"{t:.1f}" for t in ticks])
    a2.text(1.0, -0.33, "Chromosome 4 (Mb)", transform=a2.transAxes, ha="right", va="top")
    panel_letter(fig, a1, "A", dx_mm=-19)


def panel_strip(fig, num):
    p = pd.read_csv(R / "populations.tsv", sep="\t")
    p = p[p["deep"]].reset_index(drop=True)
    cpm = p["element"] / p["insertions"] * 1e6
    ax = mm_axes(fig, 40, 10, 82, 47)
    style_axes(ax)
    rng = np.random.default_rng(0)
    n = len(GROUPS)
    for i, (lab, sel, col) in enumerate(GROUPS):
        v = cpm[sel(p)].to_numpy()
        x = np.clip(v, FLOOR, None)
        yj = (n - 1 - i) + rng.uniform(-0.3, 0.3, len(x))
        ax.scatter(x, yj, s=1.2, color=col, lw=0, rasterized=True, zorder=2)
        ax.plot([max(np.median(v), FLOOR)] * 2, [n - 1 - i - 0.38, n - 1 - i + 0.38], color=INK, lw=0.8, zorder=3)
    ax.axvline(G.ON, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(0.085, 40)
    ax.set_xticks([0.1, 1, 10])
    ax.set_xticklabels(["≤0.1", "1", "10"])
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_yticks(range(n))
    ax.set_yticklabels([g[0].replace("\n", " ") for g in GROUPS][::-1], fontsize=6)
    ax.set_xlabel("Element accessibility (CPM)")
    panel_letter(fig, ax, "B", dx_mm=-38)


def panel_studies(fig, num):
    per = num["astro"]["per_study"]
    df = pd.DataFrame([(k, v["n"], v["median"]) for k, v in per.items()], columns=["study", "n", "median"])
    df = df.sort_values("median").reset_index(drop=True)
    lab = {k: (k if not k.startswith("cxg_") else "CELLxGENE " + k[4:12]) for k in df["study"]}
    ax = mm_axes(fig, 150, 10, 19, 47)
    style_axes(ax)
    y = np.arange(len(df))
    ax.scatter(df["median"], y, s=6 + 0.25 * df["n"], color=PAL["magenta"], lw=0, zorder=3)
    ax.axvline(num["periph"]["deep_max"], color=INK, lw=0.5, ls=(0, (3, 2)))
    ax.axvline(num["liver"]["max_deep"], color=INK, lw=0.5, ls=(0, (1, 1.5)))
    ax.set_yticks(y)
    ax.set_yticklabels([f"{lab[s]} ({n})" for s, n in zip(df["study"], df["n"])], fontsize=6)
    ax.set_xlim(0, 16)
    ax.set_xticks([0, 5, 10, 15])
    ax.set_ylim(-0.6, len(df) - 0.4)
    ax.set_xlabel("Median CPM")
    panel_letter(fig, ax, "C", dx_mm=-26)


def main():
    num = json.loads((HERE / "numbers.json").read_text())
    fig = new_figure(height_mm=122)
    panel_locus(fig, num)
    panel_strip(fig, num)
    panel_studies(fig, num)
    audit_text(fig)
    (HERE / "figures").mkdir(exist_ok=True)
    save(fig, str(HERE / "figures" / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(HERE / "figures" / "fig1.png", SITE / "fig1.png")


if __name__ == "__main__":
    main()
