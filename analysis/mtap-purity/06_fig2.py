#!/usr/bin/env python3
"""Figure 2: an RNA screen for MTAP deletion misses deletions as purity falls. Reads results/ and numbers.json."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import FIG, HERE, RES, SITE  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
DEL, NEU, GREY = PAL["magenta"], PAL["blue"], PAL["mid"]
BINS = ["<=0.4", "0.4-0.6", "0.6-0.8", ">0.8"]
BIN_TXT = ["≤ 0.4", "0.4–0.6", "0.6–0.8", "> 0.8"]


def scatter(ax, s):
    s = s.copy()
    s["dist"] = s["rna_MTAP"] - s["thr"]
    neg, pos = s[s["hd"] == 0], s[s["hd"] == 1]
    ax.scatter(neg["purity"], neg["dist"].clip(-6, 4), s=1.2, color=GREY, alpha=0.35, lw=0, rasterized=True)
    hit, miss = pos[pos["call"] == 1], pos[pos["call"] == 0]
    ax.scatter(hit["purity"], hit["dist"].clip(-6, 4), s=4, color=DEL, alpha=0.6, lw=0)
    ax.scatter(miss["purity"], miss["dist"].clip(-6, 4), s=9, facecolor="white", edgecolor=DEL, lw=0.6)
    ax.axhline(0, color=PAL["ink"], lw=0.6)
    ax.set_xlim(0, 1)
    ax.set_ylim(-6.3, 4.2)
    ax.set_xlabel("ABSOLUTE purity")
    ax.set_ylabel(f"{gene('MTAP')} RNA minus the type's\n95%-specificity threshold (log2)")
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])


def sens_bars(ax, tab):
    x = np.arange(len(BINS))
    rules = [("call", DEL, -0.27), ("call_rna", GREY, 0.0), ("call_rna_purity", PAL["violet_mid"], 0.27)]
    for k, (rule, c, dx) in enumerate(rules):
        t = tab[tab["rule"] == rule].set_index("bin").loc[BINS]
        ax.bar(x + dx, 100 * t["sens"], width=0.26, color=c, ec="none")
        for xi, (_, r_) in zip(x + dx, t.iterrows()):
            ax.plot([xi, xi], [100 * r_["lo"], 100 * r_["hi"]], color=PAL["ink"], lw=0.6)
    t = tab[tab["rule"] == "call"].set_index("bin").loc[BINS]
    for xi, (_, r_) in zip(x, t.iterrows()):
        ax.text(xi, 2, f"{int(r_['n_pos'])}", ha="center", va="bottom", fontsize=5)
    ax.set_xticks(x)
    ax.set_xticklabels(BIN_TXT)
    ax.set_ylim(0, 128)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xlabel("ABSOLUTE purity")
    ax.set_ylabel("Deletions detected (%)")
    ax.bar([0.55], [0], color=DEL, label="RNA, per-type threshold")
    ax.bar([0.55], [0], color=GREY, label="RNA, cross-validated rule")
    ax.bar([0.55], [0], color=PAL["violet_mid"], label="RNA and purity, same rule")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.02), fontsize=5.5)


def by_type(ax, bt):
    for _, r_ in bt.iterrows():
        c = DEL if r_["type"] == "PAAD" else PAL["blue"]
        ax.plot([r_["median_purity_pos"]] * 2, [100 * r_["lo"], 100 * r_["hi"]], color=c, lw=0.5, alpha=0.6)
        ax.scatter(r_["median_purity_pos"], 100 * r_["sens"], s=4 + 0.6 * r_["n_pos"], color=c, lw=0, alpha=0.9, zorder=3)
    lab = {"PAAD": (0.02, -4, "left"), "LIHC": (0.02, -3, "left"), "LGG": (-0.02, -6, "right"), "GBM": (0.0, 5, "center"),
           "BLCA": (0.0, 5, "center"), "LUSC": (-0.025, 3, "right"), "LUAD": (-0.025, -3, "right")}
    for t, (dx, dy, ha) in lab.items():
        r_ = bt.set_index("type").loc[t]
        ax.text(r_["median_purity_pos"] + dx, 100 * r_["sens"] + dy, t, ha=ha, va="center", fontsize=5)
    ax.set_xlim(0.3, 0.88)
    ax.set_ylim(25, 106)
    ax.set_xlabel("Median purity of deleted tumors")
    ax.set_ylabel("Deletions detected (%)")


def paad(ax, s):
    p = s[s["type"] == "PAAD"]
    neg, pos = p[p["hd"] == 0], p[p["hd"] == 1]
    ax.scatter(neg["purity"], neg["rna_MTAP"], s=4, color=GREY, alpha=0.7, lw=0)
    hit, miss = pos[pos["call"] == 1], pos[pos["call"] == 0]
    ax.scatter(hit["purity"], hit["rna_MTAP"], s=7, color=DEL, lw=0)
    ax.scatter(miss["purity"], miss["rna_MTAP"], s=10, facecolor="white", edgecolor=DEL, lw=0.6)
    ax.axhline(p["thr"].iloc[0], color=PAL["ink"], lw=0.6)
    ax.set_xlim(0.1, 1.02)
    ax.set_xticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("ABSOLUTE purity")
    ax.set_ylabel(f"{gene('MTAP')} RNA, log2")
    for y, kw, lab in [(5.5, dict(s=7, color=DEL, lw=0), "Deleted, detected"),
                       (5.05, dict(s=10, facecolor="white", edgecolor=DEL, lw=0.6), "Deleted, missed"),
                       (4.6, dict(s=4, color=GREY, lw=0), "Not deleted")]:
        ax.scatter([0.14], [y], **kw)
        ax.text(0.17, y, lab, va="center", fontsize=5.5)
    ax.set_ylim(4.3, 11.2)


def main():
    s = pd.read_csv(RES / "screen_tumours.tsv", sep="\t")
    tab = pd.read_csv(RES / "screen_by_purity.tsv", sep="\t")
    bt = pd.read_csv(RES / "screen_by_type.tsv", sep="\t")
    fig = new_figure(height_mm=52)
    axA = mm_axes(fig, 15, 11, 30, 37)
    axB = mm_axes(fig, 57, 11, 37, 37)
    axC = mm_axes(fig, 106, 11, 27, 37)
    axD = mm_axes(fig, 145, 11, 26, 37)
    for ax, fn, arg in [(axA, scatter, s), (axB, sens_bars, tab), (axC, by_type, bt), (axD, paad, s)]:
        style_axes(ax)
        fn(ax, arg)
    for ax, l, dx in [(axA, "A", -14), (axB, "B", -10), (axC, "C", -10), (axD, "D", -10)]:
        panel_letter(fig, ax, l, dx_mm=dx)
    audit_text(fig)
    FIG.mkdir(exist_ok=True)
    save(fig, str(FIG / "fig2"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")


if __name__ == "__main__":
    main()
