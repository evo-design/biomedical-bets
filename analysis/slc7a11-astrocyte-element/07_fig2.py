#!/usr/bin/env python3
"""Figure 2: controls, liver detail, genome-wide scan, and the SLC7A11 promoter against the element.

Reads results/ and numbers.json only. Writes figures/fig2.{pdf,png} and copies fig2.png to the site.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, INK, SEQ_BLUE, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402
import groups as G  # noqa: E402

R = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "slc7a11-astrocyte-element"
ASTRO_PROM = ["GFAP", "AQP4", "ALDH1L1", "SLC1A2"]


def pct_axis(ax, axis="x"):
    """Symmetric-log percentage axis: 0, 0.1, 1, 10, 100."""
    getattr(ax, f"set_{axis}scale")("symlog", linthresh=0.1, linscale=0.4)
    getattr(ax, f"set_{axis}lim")(-0.03, 160)
    getattr(ax, f"set_{axis}ticks")([0, 0.1, 1, 10, 100])
    getattr(ax, f"set_{axis}ticklabels")(["0", "0.1", "1", "10", "100"])


def panel_controls(fig, num):
    c = num["controls"]
    ax = mm_axes(fig, 15, 72, 52, 40)
    style_axes(ax)
    pts = [("element", "Element", PAL["magenta"], "*", 40)]
    pts += [(g, g, PAL["violet"], "o", 14) for g in ASTRO_PROM]
    pts += [("SLC7A11", "SLC7A11", PAL["blue"], "o", 14)]
    pts += [(g, g, PAL["sage"], "o", 14) for g in ["ALB", "APOA1"]]
    pts += [(g, g, PAL["mid"], "o", 14) for g in ["GAPDH", "ACTB"]]
    off = {"element": (6, -1), "GFAP": (4, 3), "AQP4": (-23, 0), "ALDH1L1": (-14, -8), "SLC1A2": (-28, 0),
           "SLC7A11": (-34, 6), "ALB": (4, 2), "APOA1": (4, 2), "GAPDH": (-27, 0), "ACTB": (3, -6)}
    for key, lab, col, mk, s in pts:
        x = 100 * c[key]["periph_deep_frac_on"]
        y = c[key]["astro_median"]
        ax.scatter([x], [y], s=s, marker=mk, color=col, lw=0, zorder=3)
        txt = "element" if key == "element" else gene(lab)
        ax.annotate(txt, (x, y), xytext=off[key], textcoords="offset points", fontsize=6, va="center",
                    annotation_clip=False)
    pct_axis(ax, "x")
    ax.set_ylim(-0.5, 14)
    ax.set_xlabel("Well-sequenced peripheral populations open (%)")
    ax.set_ylabel("Healthy astrocytes, median CPM")
    panel_letter(fig, ax, "A", dx_mm=-13)


def panel_liver(fig, num):
    p = pd.read_csv(R / "populations.tsv", sep="\t")
    p = p[(p["group"] == "periph") & p["liver"]].reset_index(drop=True)
    hep = p["cell_type"].str.contains("Hepatocyte").to_numpy()
    cols = [("element", "Element"), ("promoter_ALB", "ALB"), ("promoter_APOA1", "APOA1"),
            ("promoter_ALDH1L1", "ALDH1L1"), ("promoter_GFAP", "GFAP")]
    ax = mm_axes(fig, 92, 72, 72, 40)
    style_axes(ax)
    rng = np.random.default_rng(0)
    for i, (k, lab) in enumerate(cols):
        v = (p[k] / p["insertions"] * 1e6).to_numpy()
        xj = i + rng.uniform(-0.18, 0.18, len(v))
        ax.scatter(xj[~hep], v[~hep], s=7, color=PAL["blue_light"], lw=0, zorder=2)
        ax.scatter(xj[hep], v[hep], s=9, color=PAL["blue"], lw=0, zorder=3)
    ax.axhline(G.ON, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=1)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(["element"] + [f"{gene(l)}\npromoter" for _, l in cols[1:]], fontsize=6)
    ax.set_xlim(-0.6, len(cols) - 0.4)
    ax.set_ylim(-0.3, 10)
    ax.set_ylabel("Healthy liver populations (CPM)")
    ax.scatter([], [], s=9, color=PAL["blue"], lw=0, label="Hepatocytes")
    ax.scatter([], [], s=7, color=PAL["blue_light"], lw=0, label="Other liver cells")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.04))
    panel_letter(fig, ax, "B", dx_mm=-13)


def panel_scan(fig, num):
    h = pd.read_csv(R / "scan_hist.tsv", sep="\t")
    cand = pd.read_csv(R / "scan_candidates.tsv", sep="\t")
    xb = np.unique(np.r_[h["x_lo"], h["x_hi"]])
    yb = np.unique(np.r_[h["y_lo"], h["y_hi"]])
    H = h.pivot_table(index="x_lo", columns="y_lo", values="n", aggfunc="sum").sort_index().sort_index(axis=1)
    H = H.to_numpy()
    ax = mm_axes(fig, 15, 12, 62, 42)
    style_axes(ax)
    cmap = LinearSegmentedColormap.from_list("seq", SEQ_BLUE[:6])
    Hm = np.ma.masked_where(H.T == 0, H.T)
    ax.pcolormesh(xb, yb, Hm, cmap=cmap, norm=LogNorm(1, H.max()), shading="flat", rasterized=True)
    zero_y = yb[1] / 2
    strong = cand[cand["astro_min"] >= 5]
    ax.scatter(strong["astro_min"], np.full(len(strong), zero_y), s=8, facecolor="white", edgecolor=INK, lw=0.5,
               zorder=3)
    el = cand[cand["region_id"] == G.ELEMENT]
    ax.scatter(el["astro_min"], [zero_y], s=45, marker="*", color=PAL["magenta"], lw=0, zorder=4)
    ax.axvline(G.ON, color=INK, lw=0.5, ls=(0, (3, 2)))
    ax.set_xscale("log")
    ax.set_xlim(xb[0], xb[-1])
    ax.set_xticks([1, 2, 5, 10, 50])
    ax.set_xticklabels(["1", "2", "5", "10", "50"])
    ax.set_yscale("symlog", linthresh=yb[1], linscale=0.35)
    ax.set_ylim(0, yb[-1])
    ax.set_yticks([0, 0.1, 1, 10, 100])
    ax.set_yticklabels(["0", "0.1", "1", "10", "100"])
    ax.set_xlabel("Healthy astrocytes, median CPM (lower group)")
    ax.set_ylabel("Peripheral populations open (%)")
    panel_letter(fig, ax, "C", dx_mm=-13)


def panel_states(fig, num):
    st = num["states"]
    rows = [("Healthy astrocytes", "astro_healthy"), ("Healthy peripheral tissues", "periph"),
            ("Diseased tissues", "periph_disease"), ("Non-malignant cells in tumors", "periph_tumor_nonmalignant"),
            ("Cancer cells", "malignant_nonbrain")]
    ax = mm_axes(fig, 120, 12, 44, 42)
    style_axes(ax)
    y = np.arange(len(rows))[::-1]
    hgt = 0.36
    pv = [100 * st[k]["promoter_frac_on"] for _, k in rows]
    ev = [100 * st[k]["element_frac_on"] for _, k in rows]
    ax.barh(y + hgt / 2, pv, height=hgt, color=PAL["blue_light"], lw=0, label=f"{gene('SLC7A11')} promoter")
    ax.barh(y - hgt / 2, ev, height=hgt, color=PAL["magenta"], lw=0, label="Element")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Populations open (%)")
    for yy, v in zip(y, ev):
        if v == 0:
            ax.text(1, yy - hgt / 2, "0", fontsize=6, va="center", ha="left")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=1.0)
    panel_letter(fig, ax, "D", dx_mm=-41)


def main():
    num = json.loads((HERE / "numbers.json").read_text())
    fig = new_figure(height_mm=120)
    panel_controls(fig, num)
    panel_liver(fig, num)
    panel_scan(fig, num)
    panel_states(fig, num)
    audit_text(fig)
    (HERE / "figures").mkdir(exist_ok=True)
    save(fig, str(HERE / "figures" / "fig2"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(HERE / "figures" / "fig2.png", SITE / "fig2.png")


if __name__ == "__main__":
    main()
