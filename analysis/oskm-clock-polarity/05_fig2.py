"""Figure 2: a genome-wide loss at day 17 accounts for most of the hypomethylation-clock signal (results/)."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

RES = HERE / "results"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "oskm-clock-polarity"
C_HYPO, C_HYPER = PAL["magenta"], PAL["blue"]
pp = pd.read_csv(RES / "background_per_pair.tsv", sep="\t")

fig = new_figure(height_mm=62)

# ---------------- A: background change by day ----------------
ax = mm_axes(fig, 14, 12, 42, 42)
days = [10, 13, 15, 17]
for k, (grp, c, lab, dx) in enumerate((("transient", PAL["violet"], "Reprogrammed", -0.15),
                                        ("failed", PAL["mid"], "Failed", 0.15))):
    for i, d in enumerate(days):
        v = pp.loc[(pp.group == grp) & (pp.day == d), "background_mean_change"].to_numpy()
        ax.scatter(np.full(len(v), i + dx), v, s=8, color=c, lw=0, zorder=3)
        ax.plot([i + dx - 0.12, i + dx + 0.12], [v.mean(), v.mean()], color=PAL["ink"], lw=0.8, zorder=4)
ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
ax.set_xticks(range(len(days)))
ax.set_xticklabels([f"Day {d}" for d in days])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, len(days) - 0.4)
ax.set_ylabel("Mean change at age-unrelated\nCpGs vs control (beta)", linespacing=1.0)
h = [Line2D([], [], marker="o", color=PAL["violet"], lw=0, ms=3, label="Reprogrammed"),
     Line2D([], [], marker="o", color=PAL["mid"], lw=0, ms=3, label="Failed")]
ax.legend(handles=h, loc="upper right", fontsize=6, borderaxespad=0.1)
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-13)


def paired(ax, ref, title, letter, dx_letter):
    d17 = pp[(pp.group == "transient") & (pp.day == 17)]
    for k, (pol, c) in enumerate((("hyper", C_HYPER), ("hypo", C_HYPO))):
        x0, x1 = 2 * k, 2 * k + 0.8
        for _, r in d17.iterrows():
            ax.plot([x0, x1], [r[f"{ref}_{pol}_raw"], r[f"{ref}_{pol}_corrected"]], color=c, lw=0.6, alpha=0.7,
                    zorder=2)
            ax.scatter([x0], [r[f"{ref}_{pol}_raw"]], s=8, color=c, lw=0, zorder=3)
            ax.scatter([x1], [r[f"{ref}_{pol}_corrected"]], s=8, facecolor="white", edgecolor=c, lw=0.7, zorder=3)
        for x, col in ((x0, f"{ref}_{pol}_raw"), (x1, f"{ref}_{pol}_corrected")):
            m = d17[col].mean()
            ax.plot([x - 0.15, x + 0.15], [m, m], color=PAL["ink"], lw=0.9, zorder=4)
    ax.axhline(0, color=PAL["mid"], lw=0.5, zorder=0)
    ax.set_xticks([0, 0.8, 2, 2.8])
    ax.set_xticklabels(["raw", "corr.", "raw", "corr."], fontsize=6)
    ax.tick_params(axis="x", length=0)
    ax.text(0.4, -0.075, "Age-gain", ha="center", va="top", fontsize=6, transform=ax.get_xaxis_transform())
    ax.text(2.4, -0.075, "Age-loss", ha="center", va="top", fontsize=6, transform=ax.get_xaxis_transform())
    ax.set_xlim(-0.5, 3.3)
    ax.set_ylim(-0.065, 0.065)
    ax.set_yticks([-0.06, -0.03, 0, 0.03, 0.06])
    ax.set_title(title, fontsize=6.5, pad=2)
    style_axes(ax)
    panel_letter(fig, ax, letter, dx_mm=dx_letter)


ax = mm_axes(fig, 80, 15, 38, 39)
paired(ax, "hannum", "Blood age CpGs, day 17", "B", -13)
ax.set_ylabel("Change toward younger (beta)")
ax = mm_axes(fig, 130, 15, 38, 39)
paired(ax, "dermis", "Dermis age CpGs, day 17", "C", -6)
ax.set_yticklabels([])

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", SITE / "fig2.png")
print("wrote", out)
