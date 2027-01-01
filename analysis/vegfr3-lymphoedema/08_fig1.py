#!/usr/bin/env python3
"""Figure 1 of vegfr3-lymphoedema: no excess of lymphatic adverse events on VEGFR3-active kinase inhibitors.

    python3 -I analysis/vegfr3-lymphoedema/08_fig1.py

Reads numbers.json and results/ only. Writes figures/fig1.{pdf,png} and copies fig1.png to
site/assets/figures/vegfr3-lymphoedema/.
"""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

N = json.loads((A / "numbers.json").read_text())
LB = pd.read_csv(A / "results" / "labels.tsv", sep="\t")
TEST, CTRL, NEUT = PAL["magenta"], PAL["blue"], PAL["ink2"]


def forest(ax, rows, xlim, xticks, xlabel):
    """rows: list of (label, est, lo, hi, color, filled) from top to bottom; None for a gap."""
    y = 0
    ys, labels = [], []
    for r in rows:
        if r is None:
            y -= 0.6
            continue
        lab, e, lo, hi, col, filled = r
        ax.plot([lo, hi], [y, y], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
        ax.plot([e], [y], marker="o", ms=3.6, mec=col, mfc=col if filled else "white", mew=0.9, zorder=3)
        ys.append(y)
        labels.append(lab)
        y -= 1
    ax.set_xscale("log")
    ax.axvline(1, color=PAL["mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xticklabels([f"{t:g}" for t in xticks])
    ax.minorticks_off()
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_ylim(y + 0.4, 0.6)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(xlabel)


def main():
    fig = new_figure(height_mm=118)
    c, ct, pdg, mt = N["class"], N["controls"], N["per_drug"], N["matched"]

    # ---------------------------------------------------------------- A: schematic
    ax = mm_axes(fig, 3, 64, 52, 50)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    ax.add_patch(mpatches.Rectangle((0.3, 1.6), 3.3, 7.0, color=PAL["faint"], lw=0, zorder=0))
    ax.text(1.95, 8.9, "lymphatics form", ha="center", va="bottom", fontsize=6)
    for x, t in [(0.3, "embryo"), (3.6, "infancy"), (9.7, "adult")]:
        ax.plot([x, x], [1.35, 1.6], color=INK, lw=0.5)
        ax.text(x, 1.05, t, ha="center", va="top", fontsize=6)
    ax.plot([0.3, 9.7], [1.6, 1.6], color=INK, lw=0.5)
    ax.text(0.5, 7.5, f"Inherited {gene('FLT4')} loss", ha="left", va="bottom")
    ax.add_patch(mpatches.FancyBboxPatch((0.3, 6.5), 9.4, 0.7, boxstyle="round,pad=0,rounding_size=0.3",
                                         color=PAL["mid"], lw=0, zorder=2))
    ax.text(9.7, 5.75, "leg lymphedema from birth", ha="right", va="center", fontsize=6)
    ax.text(0.5, 3.95, "VEGFR3-blocking drug", ha="left", va="bottom")
    ax.add_patch(mpatches.FancyBboxPatch((6.2, 2.95), 3.5, 0.7, boxstyle="round,pad=0,rounding_size=0.3",
                                         color=TEST, lw=0, zorder=2))
    ax.text(9.7, 2.2, "no clear lymphedema excess", ha="right", va="center", fontsize=6)
    panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-2)

    # ---------------------------------------------------------------- B: FAERS forest
    ax = mm_axes(fig, 101, 64, 44, 49)
    style_axes(ax)
    g = lambda d: (d["ror"], d["lo"], d["hi"])  # noqa: E731
    B = [
        ("11 drugs, lymphatic terms", c["pooled_vs_all_A"], TEST, True),
        ("11 drugs, lymphedema terms", c["pooled_vs_all_lymphoedema"], TEST, True),
        ("No breast indication", c["nonbreast_A"], TEST, True),
        ("Indication-matched, 9 drugs", mt["L_no_chylomicron"], TEST, True),
        ("11 drugs, chylothorax", c["pooled_vs_all_chylothorax"], TEST, False),
        None,
        ("Peripheral edema, matched", mt["oedema_peripheral"], CTRL, True),
        ("Sirolimus, lymphatic terms", ct["sirolimus"]["A"], CTRL, True),
        ("Everolimus, lymphatic terms", ct["everolimus"]["A"], CTRL, True),
        ("Dasatinib, chylothorax", ct["dasatinib"]["chylothorax"], CTRL, True),
        ("Selpercatinib, chylothorax", ct["selpercatinib"]["chylothorax"], CTRL, True),
    ]
    forest(ax, [None if r is None else (r[0], *g(r[1]), r[2], r[3]) for r in B], (0.5, 600), [1, 10, 100],
           "Reporting odds ratio")
    y = 0
    for r in B:
        if r is None:
            y -= 0.6
            continue
        ex = r[1]["expected_exact"]
        ax.text(1.03, y, f"{r[1]['a']:,} / " + (f"{ex:,.1f}" if ex >= 1 else f"{ex:.2f}"), transform=ax.get_yaxis_transform(),
                ha="left", va="center", fontsize=6)
        y -= 1
    ax.text(1.03, 0.95, "obs. / exp.", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6)
    panel_letter(fig, ax, "B", dx_mm=-40, dy_mm=-1)

    # ---------------------------------------------------------------- C: per drug
    ax = mm_axes(fig, 21, 9, 38, 46)
    style_axes(ax)
    order = sorted(pdg, key=lambda d: -pdg[d]["A"]["n_exp"])
    rows = []
    for d in order:
        e = pdg[d]["A"]
        rows.append((d.capitalize(), e["ror"], e["lo"], e["hi"], TEST, e["a"] > 0))
    forest(ax, rows, (0.02, 30), [0.1, 1, 10], "Reporting odds ratio")
    for i, d in enumerate(order):
        ax.text(1.04, -i, f"{pdg[d]['A']['a']}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6)
    ax.text(1.04, 0.95, "obs.", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6)
    panel_letter(fig, ax, "C", dx_mm=-18, dy_mm=-1)

    # ---------------------------------------------------------------- D: lenvatinib by indication
    ax = mm_axes(fig, 95, 35, 27, 20)
    style_axes(ax)
    li = N["lenvatinib_indication"]
    cats = [("endometrial", "Endometrial"), ("thyroid", "Thyroid"), ("kidney", "Kidney"), ("liver", "Liver")]
    for i, (k, lab) in enumerate(cats):
        ax.barh(-i, li[k]["per_10k"], height=0.62, color=PAL["violet_mid"], lw=0)
        # labels start right of the bar or of the background line, whichever is further right
        ax.text(max(li[k]["per_10k"], N["faers"]["background_A_per_10k"]) + 0.5, -i,
                f"{li[k]['with_A']}/{li[k]['reports']:,}", va="center", ha="left", fontsize=6)
    ax.axvline(N["faers"]["background_A_per_10k"], color=PAL["ink2"], lw=0.6, ls=(0, (3, 2)))
    ax.set_yticks([-i for i in range(len(cats))])
    ax.set_yticklabels([lab for _, lab in cats])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-len(cats) + 0.4, 0.6)
    ax.set_xlim(0, 25)
    ax.set_xticks([0, 10, 20])
    ax.set_xlabel("Per 10,000 lenvatinib reports")
    panel_letter(fig, ax, "D", dx_mm=-20, dy_mm=-1)

    # ---------------------------------------------------------------- E: randomized trials
    ax = mm_axes(fig, 95, 9, 27, 13)
    style_axes(ax)
    t = N["trials"]
    rows = [
        (f"All trials ({t['trials']})", t["rr"], t["lo"], t["hi"], TEST, True),
        (f"Breast cancer ({t['breast']['n_trials']})", t["breast"]["mh_rr"], t["breast"]["lo"], t["breast"]["hi"], NEUT, True),
        (f"Other ({t['no_breast']['n_trials']})", t["no_breast"]["mh_rr"], t["no_breast"]["lo"], t["no_breast"]["hi"], NEUT, True),
    ]
    forest(ax, rows, (0.25, max(4.0, 1.15 * max(r[3] for r in rows))), [0.3, 1, 3], "Risk ratio, trial arms")
    panel_letter(fig, ax, "E", dx_mm=-20, dy_mm=-1)

    # ---------------------------------------------------------------- F: labels
    ax = mm_axes(fig, 150, 9, 20, 46)
    ax.axis("off")
    v = LB[LB.group == "V"].reset_index(drop=True)
    p = LB[LB.group == "P"].reset_index(drop=True)
    y, allrows = 0.0, []
    for _, r in v.iterrows():
        allrows.append((r, y, TEST))
        y -= 1
    y -= 0.6
    for _, r in p.iterrows():
        allrows.append((r, y, CTRL))
        y -= 1
    for r, yy, col in allrows:
        ax.text(-0.15, yy, r.drug.capitalize(), ha="right", va="center", fontsize=6)
        for j, flag in enumerate([r.vegfr3_stated, r.lymph_listed]):
            ax.plot([0.25 + j * 0.6], [yy], marker="o", ms=3.4, mec=col, mfc=col if flag else "white", mew=0.8)
    ax.text(0.25, 0.9, "VEGFR3 stated", ha="center", va="bottom", fontsize=6, rotation=90)
    ax.text(0.85, 0.9, "Lymphatic term", ha="center", va="bottom", fontsize=6, rotation=90)
    ax.set_xlim(-0.1, 1.2)
    ax.set_ylim(y + 0.4, 6.5)
    panel_letter(fig, ax, "F", dx_mm=-19, dy_mm=-1)

    audit_text(fig)
    out = A / "figures" / "fig1"
    save(fig, str(out))
    site = A.parents[1] / "site" / "assets" / "figures" / "vegfr3-lymphoedema"
    site.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(str(out) + ".png", site / "fig1.png")
    print("wrote", out)


if __name__ == "__main__":
    main()
