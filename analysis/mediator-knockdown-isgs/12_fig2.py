"""Figure 2: the K562 genome-wide screen, agreement between screens, and which screens can detect an ISG rise."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

R = A / "results"
N = json.loads((A / "numbers.json").read_text())
K = json.loads((R / "k562_summary.json").read_text())
H = json.loads((R / "hct116_summary.json").read_text())
O = json.loads((R / "other_lines_summary.json").read_text())
pp = pd.read_csv(R / "k562_perturbations.tsv.gz", sep="\t")
kg = pd.read_csv(R / "k562_scores.tsv.gz", sep="\t").set_index("target")
hg = pd.read_csv(R / "hct116_scores.tsv.gz", sep="\t").set_index("target")
MED, TX, HC, KC = PAL["blue"], PAL["magenta"], PAL["blue"], PAL["blue"]  # panel C: HCT116 filled, K562 open
fig = new_figure(height_mm=122)

# ---------------------------------------------------------------- A: K562 ISG score against knockdown strength
ax = mm_axes(fig, 14, 72, 66, 44)
style_axes(ax)
cut = K["strength_matched"]["strength_cut"]
ax.axvspan(cut, 0.6, color=PAL["faint"], lw=0, zorder=0)
oth = ~pp.is_med
ax.scatter(pp.strength[oth], pp.isg_rz[oth], s=2.5, color=PAL["mid"], lw=0, zorder=1, rasterized=True)
ax.scatter(pp.strength[pp.is_med], pp.isg_rz[pp.is_med], s=11, color=MED, lw=0, zorder=3)
ax.axhline(5, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=2)
pt = pp.set_index("target")
for t, (xx, yy) in {"CHMP6": (0.33, 47), "VPS28": (0.40, 34), "MED30": (0.47, 27.5), "MED9": (0.5, 21.5),
                    "MED12": (0.48, 14.5)}.items():
    r = pt.loc[[t]].sort_values("ncells", ascending=False).iloc[0]
    ax.annotate(gene(t), xy=(r.strength, r.isg_rz), xytext=(xx, yy), fontsize=6, ha="center", va="center",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.4, shrinkA=0, shrinkB=2))
ax.text(cut + 0.006, -9.5, "strongest 10%", fontsize=6, ha="left", va="bottom")
ax.set_xscale("log")
ax.set_xlim(0.02, 0.6)
ax.set_xticks([0.02, 0.05, 0.1, 0.2, 0.5])
ax.set_xticklabels(["0.02", "0.05", "0.1", "0.2", "0.5"])
ax.set_ylim(-10, 52)
ax.set_xlabel("Knockdown strength (mean |z| over all genes)")
ax.set_ylabel("ISG score (robust z)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MED, ms=3.5, label="MED subunits"),
                   Line2D([], [], marker="o", ls="", color=PAL["mid"], ms=3, label="other perturbations")],
          loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.2, frameon=False)
panel_letter(fig, ax, "A", dx_mm=-12, dy_mm=2)

# ---------------------------------------------------------------- B: groups of phenotypic knockdowns in K562
ax = mm_axes(fig, 104, 72, 60, 44)
style_axes(ax)
ph = kg[kg.phenotypic]
groups = [("Mediator", ph[ph.is_med], MED), ("transcription\nmachinery", ph[ph.is_txn & ~ph.is_med], TX),
          ("all other", ph[~ph.is_med & ~ph.is_txn], PAL["mid"])]
rng = np.random.default_rng(0)
for i, (lab, g, c) in enumerate(groups):
    y = g.isg_rz.clip(upper=30).values
    ax.scatter(i + rng.uniform(-0.28, 0.28, len(y)), y, s=4 if len(y) > 200 else 9, color=c, lw=0, zorder=2,
               rasterized=len(y) > 200)
    ax.plot([i - 0.36, i + 0.36], [np.median(g.isg_rz)] * 2, color=INK, lw=1.2, zorder=3)
    ax.text(i, -11.5, f"n = {len(g):,}", fontsize=6, ha="center", va="top")
ax.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
ax.set_xticks(range(3))
ax.set_xticklabels([g[0] for g in groups])
ax.tick_params(axis="x", pad=9)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(-10, 31)
ax.set_ylabel("ISG score (robust z)")
panel_letter(fig, ax, "B", dx_mm=-12, dy_mm=2)

# ---------------------------------------------------------------- C: the same subunits in both screens
ax = mm_axes(fig, 24, 12, 56, 44)
style_axes(ax)
both = N["both"]["subunits"]
order = sorted(both, key=lambda t: hg.loc[t, "isg_rz"])
yy = np.arange(len(order))
for y, t in zip(yy, order):
    a, b = hg.loc[t, "isg_rz"], kg.loc[t, "isg_rz"]
    ax.plot([a, b], [y, y], color=PAL["light"], lw=1.2, zorder=1)
    ax.scatter([a], [y], s=14, color=HC, lw=0, zorder=3)
    ax.scatter([b], [y], s=14, facecolor="none", edgecolor=KC, lw=0.9, zorder=3)
ax.axvline(3, color=INK, lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.set_yticks(yy)
ax.set_yticklabels([gene(t) for t in order])
ax.set_ylim(-0.7, len(order) - 0.3)
ax.set_xlim(-1, 21)
ax.set_xlabel("ISG score (robust z)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=HC, ms=3.8, label="HCT116"),
                   Line2D([], [], marker="o", ls="", mfc="none", mec=KC, ms=3.8, label="K562")],
          loc="lower right", fontsize=6, handletextpad=0.2, borderaxespad=0.2, frameon=False)
panel_letter(fig, ax, "C", dx_mm=-20, dy_mm=2)

# ---------------------------------------------------------------- D: positive controls in each screen
ax = mm_axes(fig, 120, 12, 44, 44)
style_axes(ax)
rows = [("HCT116, genome-wide", H["n_isg_measured"], max(v["isg_rz"] for v in H["positive_controls"].values())),
        ("K562, genome-wide", K["n_isg_measured"], max(K["positive_controls"].values()))]
for name, lab in [("HEK293T", "HEK293T, genome-wide"), ("K562 essential", "K562, essential genes"),
                  ("RPE1", "RPE1, essential genes"), ("HepG2", "HepG2, essential genes"),
                  ("Jurkat", "Jurkat, essential genes")]:
    rows.append((lab, O[name]["n_isg_measured"], O[name]["best_control_rz"]))
yy = np.arange(len(rows))[::-1]
for y, (lab, n, v) in zip(yy, rows):
    ax.barh(y, v, height=0.62, color=MED if v >= 3 else PAL["mid"], lw=0)
ax.axvline(3, color=INK, lw=0.5, ls=(0, (3, 2)))
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(yy)
ax.set_yticklabels([f"{lab} ({n})" for lab, n, v in rows])
ax.set_xlim(-1, 7)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Best positive control (robust z)")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
panel_letter(fig, ax, "D", dx_mm=-36, dy_mm=2)

audit_text(fig)
save(fig, str(A / "figures" / "fig2"))
site_dir = A.parents[1] / "site" / "assets" / "figures" / "mediator-knockdown-isgs"
site_dir.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig2.png", site_dir / "fig2.png")
print("fig2 written")
