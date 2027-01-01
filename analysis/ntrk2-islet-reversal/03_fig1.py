"""Figure 1 from results/ and numbers.json (no network; the only randomness is a seeded jitter)."""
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
SITE = A.parents[1] / "site" / "assets" / "figures" / "ntrk2-islet-reversal"
N = json.load(open(A / "numbers.json"))
HUM, MOU = PAL["blue"], PAL["magenta"]
HUM_SETS = ["baron_human", "hpap_control", "tritschler_human", "muraro_human", "atlas48_nd_human"]
MOU_SETS = ["baron_mouse", "tms_droplet_mouse", "tms_facs_mouse", "cortada_mouse", "hrovatin_mouse"]
LAB = {"baron_human": "Baron 2016", "hpap_control": "HPAP controls", "tritschler_human": "Tritschler 2022",
       "muraro_human": "Muraro 2016", "atlas48_nd_human": "48-donor atlas",
       "baron_mouse": "Baron 2016", "tms_droplet_mouse": "Tabula Muris Senis, droplet",
       "tms_facs_mouse": "Tabula Muris Senis, Smart-seq2", "cortada_mouse": "Cortada 2024",
       "hrovatin_mouse": "Hrovatin 2023 atlas"}


def panel_a(ax):
    nt = pd.read_csv(R / "ntrk2_by_dataset.tsv", sep="\t").set_index("dataset")
    dn = pd.read_csv(R / "ntrk2_by_donor.tsv", sep="\t")
    rng = np.random.default_rng(1)
    order = HUM_SETS + MOU_SETS
    ys = {nm: (len(order) - i + (0.6 if nm in HUM_SETS else 0)) for i, nm in enumerate(order)}
    ax.axvline(0, color=PAL["ink2"], lw=0.5, zorder=1)
    for nm in order:
        y = ys[nm]
        col = HUM if nm in HUM_SETS else MOU
        d = dn[(dn.dataset == nm) & dn.eligible]
        if nm == "baron_mouse":   # one mouse sample has only 9 alpha cells: show both samples
            d = dn[dn.dataset == nm]
        x = np.log2((d.alpha_cpm + 1) / (d.beta_cpm + 1))
        ax.scatter(x, y + rng.uniform(-0.22, 0.22, len(x)), s=4, color=PAL["mid"], lw=0, zorder=2)
        r = nt.loc[nm]
        ax.scatter(r.log2_alpha_beta, y, s=22, color=col, lw=0, zorder=4)
        ax.scatter(r.log2_delta_beta, y, s=16, marker="D", facecolor="white", edgecolor=col, lw=0.8, zorder=3)
        k = int(r.donors_alpha_gt_beta) if nm != "baron_mouse" else int((d.alpha_cpm > d.beta_cpm).sum())
        n = int(r.donors_eligible) if nm != "baron_mouse" else len(d)
        ax.text(5.35, y, f"{k}/{n}", ha="right", va="center", fontsize=6)
    ax.set_yticks([ys[nm] for nm in order])
    ax.set_yticklabels([LAB[nm] for nm in order])
    ax.set_xlim(-8.1, 5.4)
    ax.set_ylim(0.3, len(order) + 1.3)
    ax.set_xticks([-8, -6, -4, -2, 0, 2, 4])
    ax.set_xlabel(f"{gene('NTRK2')} RNA, log2 ratio to beta cells")
    ax.text(5.35, len(order) + 1.05, "donors with\nalpha > beta", ha="right", va="bottom", fontsize=6)
    ax.text(-8.0, ys["baron_human"] + 0.55, "Human islets", ha="left", va="bottom", fontsize=6.5)
    ax.text(-8.0, ys["baron_mouse"] + 0.55, "Mouse islets", ha="left", va="bottom", fontsize=6.5)
    style_axes(ax)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.scatter([], [], s=22, color=PAL["ink2"], lw=0, label="alpha / beta, pooled")
    ax.scatter([], [], s=16, marker="D", facecolor="white", edgecolor=PAL["ink2"], lw=0.8, label="delta / beta, pooled")
    ax.scatter([], [], s=6, color=PAL["mid"], lw=0, label="alpha / beta, one donor")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.86), ncol=1, handletextpad=0.3)


def panel_b(axh, axm):
    so = pd.read_csv(R / "sorted_ntrk2.tsv", sep="\t")
    rng = np.random.default_rng(2)
    for ax, sp, cells, col, unit in [(axh, "human", ["alpha", "beta"], HUM, "TPM"),
                                     (axm, "mouse", ["alpha", "beta", "delta"], MOU, "RPKM")]:
        for i, c in enumerate(cells):
            v = so[(so.species == sp) & (so.cell == c)].value.values
            ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=9, color=col, lw=0, zorder=3)
            ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color=INK, lw=0.8, zorder=4)
        ax.set_yscale("log")
        ax.set_ylim(0.2, 40)
        ax.set_yticks([0.3, 1, 3, 10, 30])
        ax.set_yticklabels(["0.3", "1", "3", "10", "30"])
        ax.minorticks_off()
        ax.set_xlim(-0.6, len(cells) - 0.4)
        ax.set_xticks(range(len(cells)))
        ax.set_xticklabels(cells)
        ax.set_ylabel(f"{gene('NTRK2' if sp == 'human' else 'Ntrk2')} ({unit})")
        ax.set_title("Sorted human cells" if sp == "human" else "Sorted mouse cells", fontsize=6.5, pad=3)
        style_axes(ax)


def panel_c(ax):
    bo = pd.read_csv(R / "baron_orthologs.tsv.gz", sep="\t")
    b = N["baron_background"]
    rest = bo[~bo.biased_both]
    ax.scatter(rest.human_log2_alpha_beta, rest.mouse_log2_alpha_beta, s=1.5, color=PAL["light"], lw=0, zorder=1,
               rasterized=True)
    conc = bo[bo.biased_both & ~bo.opposite]
    opp = bo[bo.opposite]
    ax.scatter(conc.human_log2_alpha_beta, conc.mouse_log2_alpha_beta, s=3, color=PAL["mid"], lw=0, zorder=2)
    ax.scatter(opp.human_log2_alpha_beta, opp.mouse_log2_alpha_beta, s=3.5, color=PAL["ink2"], lw=0, zorder=3)
    for g, dx, dy in [("NTRK2", 4, 4), ("PRLR", 4, -8)]:
        r = bo[bo.human == g].iloc[0]
        ax.scatter(r.human_log2_alpha_beta, r.mouse_log2_alpha_beta, s=16, color=PAL["red"] if g == "NTRK2" else INK,
                   lw=0, zorder=5)
        ax.annotate(gene(g), (r.human_log2_alpha_beta, r.mouse_log2_alpha_beta), xytext=(dx, dy),
                    textcoords="offset points", fontsize=6.5, zorder=6)
    ax.axhline(0, color=PAL["mid2"], lw=0.4, zorder=0)
    ax.axvline(0, color=PAL["mid2"], lw=0.4, zorder=0)
    lim = 9
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xticks([-8, -4, 0, 4, 8])
    ax.set_yticks([-8, -4, 0, 4, 8])
    ax.set_xlabel("Human, log2 alpha / beta")
    ax.set_ylabel("Mouse, log2 alpha / beta")
    ax.set_title(f"Baron 2016: {b['opposite']} of {b['biased_both']} strongly biased\northologs reverse ({b['opposite_frac'] * 100:.1f}%)",
                 fontsize=6.5, pad=3)
    ax.set_aspect("equal")
    style_axes(ax)


def panel_d(ax):
    top = pd.read_csv(R / "multi_reversal_top25.tsv", sep="\t").head(10)
    y = np.arange(len(top))[::-1]
    cols = [PAL["red"] if g == "NTRK2" else PAL["mid"] for g in top.human]
    ax.barh(y, top.score, color=cols, height=0.7, lw=0)
    ax.set_yticks(y)
    ax.set_yticklabels([gene(g) for g in top.human])
    ax.set_ylim(-0.6, len(top) - 0.4)
    ax.set_xlabel("Reversal score (smallest log2 ratio, 8 datasets)")
    m = N["multi_background"]["cpm2"]
    ax.set_title(f"Strongest human-alpha, mouse-beta reversals\n(top 10 of {m['valid']:,} orthologs)", fontsize=6.5, pad=3)
    ax.tick_params(axis="y", length=0)
    style_axes(ax)


def main():
    fig = new_figure(122)
    axA = mm_axes(fig, 38, 70, 64, 46)
    panel_a(axA)
    panel_letter(fig, axA, "A", dx_mm=-36.0, dy_mm=1.0)
    axB1 = mm_axes(fig, 121, 74, 14, 40)
    axB2 = mm_axes(fig, 150, 74, 20, 40)
    panel_b(axB1, axB2)
    panel_letter(fig, axB1, "B", dx_mm=-11.0, dy_mm=1.0)
    axC = mm_axes(fig, 14, 9, 44, 44)
    panel_c(axC)
    panel_letter(fig, axC, "C", dx_mm=-12.0, dy_mm=1.0)
    axD = mm_axes(fig, 105, 9, 62, 44)
    panel_d(axD)
    panel_letter(fig, axD, "D", dx_mm=-20.0, dy_mm=1.0)
    audit_text(fig)
    F.mkdir(exist_ok=True)
    save(fig, str(F / "fig1"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(F / "fig1.png", SITE / "fig1.png")
    print("wrote", F / "fig1.png")


if __name__ == "__main__":
    main()
