"""Figure 2: ranks survive the lost decimal points, magnitudes do not.

Reads results/ only. Writes figures/fig2.{pdf,png} and copies fig2.png to site/assets/figures/orcs-decimal-loss/.
"""
import csv
import json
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
IDS = ["2373", "2139", "2140"]
YCLIP = 12


def read_tsv(name):
    with open(RES / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    nums = json.load(open(RES / "numbers_02.json"))
    H = 56
    fig = fs.new_figure(H)

    # ---------------- (A) z-scores of every gene in ORCS 2373, from the stored and the restored column
    vals = read_tsv("values_2373.tsv")
    st = np.array([float(r["stored"]) for r in vals])
    rs = np.array([float(r["restored"]) for r in vals])
    lost = np.array([r["lost"] == "1" for r in vals])
    zs, zr = (st - st.mean()) / st.std(), (rs - rs.mean()) / rs.std()
    ax = fs.mm_axes(fig, 11, 9, 40, H - 16)
    fs.style_axes(ax)
    ax.axhspan(-3, 3, color=PAL["faint"], zorder=0, lw=0)
    ax.scatter(rs, zr, s=2.5, color=BLUE, lw=0, zorder=2, rasterized=True, label="Decimal restored")
    inside = np.abs(zs) <= YCLIP
    ax.scatter(rs[inside], zs[inside], s=2.5, color=MAG, lw=0, zorder=3, rasterized=True, label="As stored")
    hi, lo = zs > YCLIP, zs < -YCLIP
    ax.scatter(rs[hi], np.full(hi.sum(), YCLIP), s=7, marker="^", color=MAG, lw=0, zorder=3)
    ax.scatter(rs[lo], np.full(lo.sum(), -YCLIP), s=7, marker="v", color=MAG, lw=0, zorder=3)
    w = [i for i, r in enumerate(vals) if r["gene"] == "WDR82"][0]
    ax.annotate(fs.gene("WDR82"), (rs[w], zs[w]), xytext=(rs[w] + 0.5, zs[w] + 4.2), fontsize=5.5, ha="left",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
    ax.set_xlim(-3.6, 3.6)
    ax.set_ylim(-YCLIP - 1, YCLIP + 1)
    ax.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax.set_yticks([-12, -6, -3, 0, 3, 6, 12])
    ax.set_xlabel("log2 fold change, decimal restored")
    ax.set_ylabel("z-score, ORCS 2373")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.04), fontsize=5.5, markerscale=2.2)
    fs.panel_letter(fig, ax, "A", dx_mm=-9)

    # ---------------- (B) genes with |z| > 3, stored against restored, per record
    ax = fs.mm_axes(fig, 67, 9, 28, H - 16)
    fs.style_axes(ax)
    y = np.arange(len(IDS))
    h = 0.36
    zc = [nums[s]["n_absz3_restored"] for s in IDS]
    zt = [nums[s]["n_absz3_stored"] for s in IDS]
    ax.barh(y - h / 2, zc, height=h, color=BLUE, label="Decimal restored")
    ax.barh(y + h / 2, zt, height=h, color=MAG, label="As stored")
    ax.set_yticks(y)
    ax.set_yticklabels([f"ORCS {s}" for s in IDS])
    ax.invert_yaxis()
    ax.set_xlim(0, 360)
    ax.set_xticks([0, 100, 200, 300])
    ax.set_xlabel("Genes with |z| > 3")
    ax.legend(loc="lower right", bbox_to_anchor=(1.05, -0.02), fontsize=5.5)
    fs.panel_letter(fig, ax, "B", dx_mm=-15)

    # ---------------- (C) standard deviation of each column, stored against restored
    ax = fs.mm_axes(fig, 109, 9, 20, H - 16)
    fs.style_axes(ax)
    for i, s in enumerate(IDS):
        ax.plot([i, i], [nums[s]["sd_restored"], nums[s]["sd_stored"]], color=GREY, lw=0.8, zorder=1)
        ax.scatter([i], [nums[s]["sd_restored"]], s=14, color=BLUE, lw=0, zorder=2)
        ax.scatter([i], [nums[s]["sd_stored"]], s=14, color=MAG, lw=0, zorder=2)
    ax.set_yscale("log")
    ax.set_ylim(0.05, 5000)
    ax.set_yticks([0.1, 1, 10, 100, 1000])
    ax.set_yticklabels(["0.1", "1", "10", "100", "1,000"])
    ax.minorticks_off()
    ax.set_xlim(-0.6, 2.6)
    ax.set_xticks(range(len(IDS)))
    ax.set_xticklabels(IDS)
    ax.set_xlabel("ORCS record")
    ax.set_ylabel("Standard deviation of column")
    fs.panel_letter(fig, ax, "C", dx_mm=-10)

    # ---------------- (D) rank of the 136 affected genes in ORCS 2373, stored against restored
    g = [r for r in read_tsv("affected_genes.tsv") if r["screen"] == "2373"]
    ax = fs.mm_axes(fig, 142, 9, 28, H - 16)
    fs.style_axes(ax)
    ax.plot([0, 115], [0, 115], color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    five = [r for r in g if r["digits"] == "5"]
    four = [r for r in g if r["digits"] == "4"]
    ax.scatter([int(r["rank_within_direction_restored"]) for r in five],
               [int(r["rank_within_direction_stored"]) for r in five], s=6, color=GREY, lw=0, zorder=3,
               label=f"Five digits (n {len(five)})")
    ax.scatter([int(r["rank_within_direction_restored"]) for r in four],
               [int(r["rank_within_direction_stored"]) for r in four], s=8, color=MAG, lw=0, zorder=4,
               label=f"Four digits (n {len(four)})")
    wd = [r for r in g if r["gene"] == "WDR82"][0]
    ax.annotate(fs.gene("WDR82"), (int(wd["rank_within_direction_restored"]), int(wd["rank_within_direction_stored"])),
                xytext=(22, 104), fontsize=5.5, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
    ax.set_xlim(0, 115)
    ax.set_ylim(0, 115)
    ax.set_xticks([1, 50, 100])
    ax.set_yticks([1, 50, 100])
    ax.set_xlabel("Rank, decimal restored")
    ax.set_ylabel("Rank as stored")
    ax.legend(loc="lower right", bbox_to_anchor=(1.06, -0.02), fontsize=5.5, markerscale=1.6)
    fs.panel_letter(fig, ax, "D", dx_mm=-10)

    fs.audit_text(fig)
    FIGS.mkdir(parents=True, exist_ok=True)
    fs.save(fig, str(FIGS / "fig2"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(FIGS / "fig2.png", SITE / "fig2.png")


if __name__ == "__main__":
    main()
