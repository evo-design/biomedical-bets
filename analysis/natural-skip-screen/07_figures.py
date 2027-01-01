"""Step 07. Figures 1 and 2 from results/ (no network, no randomness)."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

from common import FIGS, RES, SITE, read_tsv  # noqa: E402

POS_C, BG_C, OPEN_C = PAL["magenta"], PAL["mid"], PAL["ink2"]
TICKS = [0, 0.001, 0.01, 0.1, 1, 10, 100]
TLAB = ["0", "0.001", "0.01", "0.1", "1", "10", "100"]


def psi_axis(ax, which="x", lim=(-0.0007, 100)):
    if which == "x":
        ax.set_xscale("symlog", linthresh=0.001, linscale=0.8)
        ax.set_xlim(*lim)
        ax.set_xticks(TICKS)
        ax.set_xticklabels(TLAB)
        ax.minorticks_off()
    else:
        ax.set_yscale("symlog", linthresh=0.001, linscale=0.8)
        ax.set_ylim(*lim)
        ax.set_yticks(TICKS)
        ax.set_yticklabels(TLAB)
        ax.minorticks_off()


def exon_label(g, e):
    return f"{gene(g)} {e}"


def schematic(ax):
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    y, h = 46, 10
    for x, w, c in [(2, 24, PAL["blue_light"]), (38, 24, POS_C), (74, 24, PAL["blue_light"])]:
        ax.add_patch(Rectangle((x, y), w, h, facecolor=c, edgecolor="none"))
    ax.plot([26, 38], [y + h / 2] * 2, color=PAL["ink2"], lw=0.5)
    ax.plot([62, 74], [y + h / 2] * 2, color=PAL["ink2"], lw=0.5)
    for (x0, x1, up, lab) in [(26, 38, True, "I up"), (62, 74, True, "I down"), (26, 74, False, "S")]:
        yy = y + h if up else y
        ax.add_patch(FancyArrowPatch((x0, yy), (x1, yy), connectionstyle=f"arc3,rad={-0.9 if up else 0.45}",
                                     arrowstyle="-", color=PAL["blue"] if up else POS_C, lw=0.9))
        ax.text((x0 + x1) / 2, yy + 6.5 if up else yy - 12.5, lab, ha="center", va="bottom" if up else "top", fontsize=6)
    ax.text(14, y + h / 2, "i−1", ha="center", va="center", fontsize=6)
    ax.text(50, y + h / 2, "i", ha="center", va="center", fontsize=6)
    ax.text(86, y + h / 2, "i+1", ha="center", va="center", fontsize=6)
    ax.text(50, 6, "Skip share = S / (S + mean I)", ha="center", va="bottom", fontsize=6)


def fig1():
    P = read_tsv(RES / "positives.tsv")
    B = read_tsv(RES / "background_exons.tsv.gz")
    C = read_tsv(RES / "calibration.tsv").set_index("analysis")
    fig = new_figure(66)
    top, h = 58, 50

    a = mm_axes(fig, 2, top - h, 27, h)
    schematic(a)
    panel_letter(fig, a, "A", dx_mm=-1.5, dy_mm=1.5)

    # B: per-exon PSI, pooled (filled) and highest sub-tissue (open), positives sorted by highest PSI
    b = mm_axes(fig, 54, top - h, 33, h)
    style_axes(b)
    P = P.sort_values(["max_psi_50", "pooled_psi"]).reset_index(drop=True)
    yy = np.arange(len(P))
    for i, r in P.iterrows():
        c = POS_C if r.robust else OPEN_C
        b.plot([100 * r.pooled_psi, 100 * r.max_psi_50], [i, i], color=PAL["light"], lw=0.8, zorder=1)
        b.scatter(100 * r.pooled_psi, i, s=12, color=c, zorder=3, lw=0)
        b.scatter(100 * r.max_psi_50, i, s=12, facecolor="white", edgecolor=c, lw=0.7, zorder=3)
    q = np.percentile(100 * B.max_psi_50, [25, 50, 75])
    qp = np.percentile(100 * B.pooled_psi, [25, 50, 75])
    yb = len(P) + 0.8
    b.plot([q[0], q[2]], [yb, yb], color=BG_C, lw=2.2, solid_capstyle="butt")
    b.scatter(q[1], yb, s=12, facecolor="white", edgecolor=PAL["ink2"], lw=0.7, zorder=3)
    b.plot([qp[0], qp[2]], [yb + 1, yb + 1], color=BG_C, lw=2.2, solid_capstyle="butt")
    b.scatter(qp[1], yb + 1, s=12, color=PAL["ink2"], lw=0, zorder=3)
    b.axvline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
    psi_axis(b, "x")
    b.set_yticks(list(yy) + [yb, yb + 1])
    b.set_yticklabels([exon_label(g, e) for g, e in P[["gene", "lit_exon"]].values] +
                      ["Background, highest", "Background, pooled"])
    b.set_ylim(-0.7, yb + 1.7)
    b.set_xlim(-0.0007, 180)
    b.set_xticks([0, 0.01, 1, 100])
    b.set_xticklabels(["0", "0.01", "1", "100"])
    b.set_xlabel("Natural skip share (%)")
    panel_letter(fig, b, "B", dx_mm=-23)

    # C: share robust, positives (with exact 95% interval) against background, across analyses
    c = mm_axes(fig, 110, top - h, 22, h)
    style_axes(c)
    rows = [("main", "Main rule"), ("tissues only (no cell lines)", "Tissues only"),
            ("rule as worded (PSI only)", "1% rule only"), ("detected only", "Detected only"),
            ("background with >= 10 P/LP truncating variants", "Matched background"),
            ("positives with experimental bypass evidence", "Tested targets")]
    for i, (k, lab) in enumerate(rows[::-1]):
        r = C.loc[k]
        c.plot([100 * r.pos_ci_low, 100 * r.pos_ci_high], [i, i], color=POS_C, lw=0.8)
        c.scatter(100 * r.pos_frac, i, s=14, color=POS_C, lw=0, zorder=3)
        c.scatter(100 * r.bg_frac, i, s=14, marker="D", color=BG_C, edgecolor=PAL["ink2"], lw=0.4, zorder=3)
    c.set_yticks(range(len(rows)))
    c.set_yticklabels([lab for _, lab in rows[::-1]])
    c.set_xlim(0, 100)
    c.set_xticks([0, 25, 50, 75, 100])
    c.set_ylim(-0.6, len(rows) + 0.5)
    c.set_xlabel("Exons passing (%)")
    c.legend(handles=[Line2D([], [], marker="o", color=POS_C, lw=0.8, ms=3.5, label="ASO targets"),
                      Line2D([], [], marker="D", color="none", markerfacecolor=BG_C, markeredgecolor=PAL["ink2"],
                             markeredgewidth=0.4, ms=3.2, label="Background")],
             loc="upper center", bbox_to_anchor=(0.6, 1.03), ncol=2, columnspacing=0.6, handletextpad=0.2)
    panel_letter(fig, c, "C", dx_mm=-22)

    # D: cumulative distribution of the highest sub-tissue PSI, background against the 14 targets
    d = mm_axes(fig, 146, top - h, 23, h)
    style_axes(d)
    x = np.sort(100 * B.max_psi_50.to_numpy())
    d.step(x, np.arange(1, len(x) + 1) / len(x) * 100, where="post", color=PAL["ink2"], lw=0.8)
    xp = np.sort(100 * P.max_psi_50.to_numpy())
    d.step(np.r_[xp, 100], np.r_[np.arange(1, len(xp) + 1) / len(xp), 1] * 100, where="post", color=POS_C, lw=0.9)
    d.axvline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
    psi_axis(d, "x")
    d.set_xticks([0, 0.01, 1, 100])
    d.set_xticklabels(["0", "0.01", "1", "100"])
    d.set_ylim(0, 101)
    d.set_xlabel("Highest skip share (%)")
    d.set_ylabel("Exons at or below (%)")
    d.legend(handles=[Line2D([], [], color=POS_C, lw=0.9, label="ASO targets"),
                      Line2D([], [], color=PAL["ink2"], lw=0.8, label="Background")], loc="upper left")
    panel_letter(fig, d, "D", dx_mm=-9)
    return fig


def fig2():
    K = read_tsv(RES / "clinical_exons.tsv")
    F = read_tsv(RES / "cftr.tsv")
    V = read_tsv(RES / "dmd_variants.tsv")
    G = read_tsv(RES / "negative_set.tsv").iloc[0]
    T = read_tsv(RES / "dmd_muscle_psi.tsv")
    fig = new_figure(60)
    top, h = 54, 44

    # A: clinical targets, skip PSI (literature numbering filled; COL7A1 exons as first numbered open)
    a = mm_axes(fig, 25, top - h, 32, h)
    style_axes(a)
    lit = K[K.numbering == "literature"].reset_index(drop=True)
    order = ([("COL7A1", e) for e in (73, 80, 105)] + [("DMD", e) for e in (44, 45, 51, 53)] +
             [("USH2A", 13), ("KCNH2", 6), ("NF1", 17)])
    labels = []
    for i, (g, e) in enumerate(order[::-1]):
        r = lit[(lit.gene == g) & (lit.exon == e)].iloc[0]
        a.scatter(100 * r.psi, i, s=14, color=POS_C if g != "DMD" else PAL["violet"], lw=0, zorder=3)
        if g == "COL7A1":
            f = K[(K.gene == g) & (K.mane_exon == e) & (K.numbering == "first numbered")].iloc[0]
            a.scatter(100 * f.psi, i, s=14, facecolor="white", edgecolor=OPEN_C, lw=0.7, zorder=3)
        labels.append(exon_label(g, e) + (" (muscle)" if g == "DMD" else ""))
    a.axvline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
    psi_axis(a, "x")
    a.set_yticks(range(len(order)))
    a.set_yticklabels(labels)
    a.set_ylim(-0.6, len(order) - 0.4)
    a.set_xlim(-0.0007, 3)
    a.set_xticks([0, 0.001, 0.01, 0.1, 1])
    a.set_xticklabels(["0", "0.001", "0.01", "0.1", "1"])
    a.set_xlabel("Natural skip share (%)")
    panel_letter(fig, a, "A", dx_mm=-24)

    # B: CFTR in-frame exons, highest sub-tissue PSI; responsive deletion isoforms marked
    b = mm_axes(fig, 66, top - h, 36, h)
    style_axes(b)
    F = F.sort_values("exon_number").reset_index(drop=True)
    for i, r in F.iterrows():
        c = POS_C if r.responsive_deletion else PAL["blue"]
        if r.robust:
            b.scatter(i, 100 * r.max_psi_50, s=16, color=c, lw=0, zorder=3)
        else:
            b.scatter(i, 100 * r.max_psi_50, s=16, facecolor="white", edgecolor=c, lw=0.8, zorder=3)
    b.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
    psi_axis(b, "y", lim=(-0.0007, 100))
    b.set_xticks(range(len(F)))
    b.set_xticklabels(F.exon_number.astype(str), fontsize=5.5)
    b.set_xlim(-0.7, len(F) - 0.3)
    b.set_xlabel(f"{gene('CFTR')} in-frame exon")
    b.set_ylabel("Highest skip share (%)")
    b.legend(handles=[Line2D([], [], marker="o", color="none", markerfacecolor=PAL["blue"], markeredgecolor="none",
                             ms=3.8, label="Passes rule"),
                      Line2D([], [], marker="o", color="none", markerfacecolor="white", markeredgecolor=PAL["blue"],
                             ms=3.8, label="Fails rule"),
                      Line2D([], [], marker="o", color="none", markerfacecolor=POS_C, markeredgecolor="none",
                             ms=3.8, label="Deletion responds")],
             loc="lower right", bbox_to_anchor=(1.0, 0.0), fontsize=5.5)
    panel_letter(fig, b, "B", dx_mm=-10)

    # C: DMD truncating variants, muscle skip PSI of the variant's exon, Becker-only against Duchenne-only
    c = mm_axes(fig, 116, top - h, 20, h)
    style_axes(c)
    x0 = {"Duchenne": 0, "Becker": 1}
    for lab, k in x0.items():
        v = 100 * V[V.label == lab].merge(T, on="exon_number", how="left").psi.fillna(0).to_numpy()
        j = (np.arange(len(v)) % 15 - 7) / 7 * 0.28
        c.scatter(k + j, v, s=3, color=PAL["violet_mid"] if lab == "Duchenne" else PAL["violet"], lw=0, alpha=0.8)
        q = np.percentile(v, [25, 50, 75])
        c.plot([k - 0.36, k + 0.36], [q[1], q[1]], color=PAL["ink"], lw=0.9)
    psi_axis(c, "y", lim=(-0.0007, 100))
    c.set_xticks([0, 1])
    c.set_xticklabels(["Duchenne", "Becker"])
    c.set_xlim(-0.6, 1.6)
    c.set_ylabel("Muscle skip share (%)")
    panel_letter(fig, c, "C", dx_mm=-11)

    # D: share of in-frame exons with highest sub-tissue PSI >= 10%: burdened exons against the rest
    d = mm_axes(fig, 148, top - h, 22, h)
    style_axes(d)
    vals = [100 * G.neg_frac_ge10, 100 * G.other_frac_ge10]
    d.bar([0, 1], vals, width=0.62, color=[PAL["blue_dark"], BG_C], lw=0)
    d.set_xticks([0, 1])
    d.set_xticklabels(["Pathogenic\nvariants", "Other"], fontsize=6)
    d.set_xlim(-0.6, 1.6)
    d.set_ylabel("Exons skipped ≥10% (%)")
    panel_letter(fig, d, "D", dx_mm=-11)
    return fig


def main():
    FIGS.mkdir(parents=True, exist_ok=True)
    SITE.mkdir(parents=True, exist_ok=True)
    for name, f in (("fig1", fig1), ("fig2", fig2)):
        fig = f()
        audit_text(fig)
        save(fig, str(FIGS / name))
        shutil.copyfile(FIGS / f"{name}.png", SITE / f"{name}.png")
        print("wrote", name)


if __name__ == "__main__":
    main()
