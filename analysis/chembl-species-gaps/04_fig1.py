"""Figure 1: same-paper human-versus-rodent potency gaps in ChEMBL 37 follow which species a paper assayed on more compounds.

Reads only numbers.json and results/*.tsv. Writes figures/fig1.{pdf,png} and copies fig1.png to site/assets/figures/.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import INK, PAL, audit_text, mm_axes, new_figure, panel_letter, save  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
HUM, ROD, EQ = PAL["magenta"], PAL["blue"], PAL["mid"]
fig = new_figure(height_mm=122)


def zero_line(ax, vertical=True):
    (ax.axvline if vertical else ax.axhline)(0, color=PAL["mid"], lw=0.5, zorder=0)


# ------------------------------------------------------------------ A: schematic of preselection
ax = mm_axes(fig, 5, 72, 50, 44)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
rng = np.random.default_rng(3)
pot = np.sort(np.clip(rng.normal(6.4, 0.75, 14), 5.0, 7.9))
top = pot[-4:]
xs = np.linspace(0.6, 9.4, 14)
ax.text(0.2, 9.6, "A paper's main species: human", ha="left", va="top", fontsize=6.5)
ax.plot([0.2, 9.8], [6.6, 6.6], color=PAL["light"], lw=0.5)
for x, p in zip(xs, pot):
    y = 6.6 + (p - 6.4) * 0.9
    sel = p >= top.min()
    ax.plot(x, y, "o", ms=3.6, mfc=HUM if sel else "white", mec=HUM, mew=0.7)
ax.text(6.5, 4.6, "potent ones\ngo on", ha="right", va="center", fontsize=6, linespacing=1.1)
ax.text(0.2, 3.5, "Second species: rodent", ha="left", va="top", fontsize=6.5)
ax.plot([0.2, 9.8], [1.4, 1.4], color=PAL["light"], lw=0.5)
true_r = 6.4 + 0.45 * (top - 6.4)  # partial regression toward the mean, for illustration
for x, p, q in zip(xs[-4:], top, true_r):
    y1 = 6.6 + (p - 6.4) * 0.9
    y2 = 1.4 + (q - 6.4) * 0.9
    ax.plot([x, x], [y1 - 0.35, y2 + 0.45], color=PAL["mid"], lw=0.5, ls=(0, (2, 1.5)))
    ax.plot(x, y2, "o", ms=3.6, mfc=ROD, mec=ROD, mew=0.7)
ax.text(0.2, 0.2, "Same compounds look weaker at the rodent target,\neven with no species difference", ha="left",
        va="bottom", fontsize=6, linespacing=1.15)
panel_letter(fig, ax, "A", dx_mm=-4, dy_mm=-1)

# ------------------------------------------------------------------ B: doc-level gaps by testing order
dl = pd.read_csv(RES / "doc_level.tsv", sep="\t")
ax = mm_axes(fig, 79, 76, 34, 36)
groups = [("human_major", "Human more", HUM), ("equal", "Equal", EQ), ("rodent_major", "Rodent more", ROD)]
for i, (k, lab, col) in enumerate(groups):
    v = dl[dl.dtype == k].delta.to_numpy()
    q10, q25, q50, q75, q90 = np.percentile(v, [10, 25, 50, 75, 90])
    y = 2 - i
    ax.plot([q10, q90], [y, y], color=col, lw=0.8)
    ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle((q25, y - 0.28), q75 - q25, 0.56,
                 facecolor="white", edgecolor=col, lw=0.8))
    ax.plot([q50, q50], [y - 0.28, y + 0.28], color=col, lw=1.6)
    ax.text(1.03, (y + 0.6) / 3.2, f"{N['doc_level'][k]['median']:+.2f}\n{N['doc_level'][k]['n']:,} papers", ha="left",
            va="center", fontsize=5.5, linespacing=1.1, transform=ax.transAxes)
zero_line(ax)
ax.set_yticks([2, 1, 0])
ax.set_yticklabels([g[1] for g in groups])
ax.set_xlim(-1.5, 1.5)
ax.set_ylim(-0.6, 2.6)
for ln in ax.lines:
    ln.set_clip_on(True)
ax.set_xlabel("Gap per paper (log units,\n+ = more potent at human)")
panel_letter(fig, ax, "B", dx_mm=-18)

# ------------------------------------------------------------------ C: the order effect across subsets
ax = mm_axes(fig, 146, 76, 24, 36)
rows = [("pairdoc", "All"), ("pairdoc_mouse", "Mouse"), ("pairdoc_rat", "Rat"), ("pairdoc_le2010", "Up to 2010"),
        ("pairdoc_ge2011", "2011 on")]
for i, (k, lab) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.plot([N[k]["rodent_major"]["median"], N[k]["human_major"]["median"]], [y, y], color=PAL["light"], lw=0.8, zorder=1)
    ax.plot(N[k]["human_major"]["median"], y, "o", ms=3.8, color=HUM, zorder=3)
    ax.plot(N[k]["rodent_major"]["median"], y, "o", ms=3.8, color=ROD, zorder=3)
    ax.plot(N[k]["equal"]["median"], y, "o", ms=3.2, mfc="white", mec=PAL["ink2"], mew=0.6, zorder=2)
zero_line(ax)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[1] for r in rows][::-1])
ax.set_xlim(-0.2, 0.42)
ax.set_xticks([-0.2, 0, 0.2, 0.4])
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlabel("Median gap (log units)")
ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.8, color=HUM, label="Human more"),
                   Line2D([], [], ls="", marker="o", ms=3.2, mfc="white", mec=PAL["ink2"], label="Equal"),
                   Line2D([], [], ls="", marker="o", ms=3.8, color=ROD, label="Rodent more")],
          loc="lower left", bbox_to_anchor=(-0.3, 1.0), ncol=2, columnspacing=0.6, handletextpad=0.1, fontsize=5.5)
panel_letter(fig, ax, "C", dx_mm=-20)

# ------------------------------------------------------------------ D: selection check
sel = pd.read_csv(RES / "selection.tsv", sep="\t")
ax = mm_axes(fig, 12, 16, 40, 38)
bins = np.arange(-3, 3.01, 0.2)
for k, lab, col in [("human_major", "Human assayed more", HUM), ("rodent_major", "Rodent assayed more", ROD)]:
    v = sel[sel.dtype == k]["diff"].clip(-3, 3)
    w = np.full(len(v), 100 / len(v))
    ax.hist(v, bins=bins, weights=w, histtype="step", color=col, lw=0.9)
    m = N["selection"][k]["median"]
    ax.plot([m, m], [0, 15.5], color=col, lw=0.7, ls=(0, (2, 1.5)))
ax.plot([0, 0], [0, 15.5], color=PAL["mid"], lw=0.5, zorder=0)
ax.legend(handles=[Line2D([], [], color=col, lw=0.9,
                          label=f"{lab}: median {N['selection'][k]['median']:+.2f}, {N['selection'][k]['n']:,} pairs")
                   for k, lab, col in [("human_major", "Human more", HUM), ("rodent_major", "Rodent more", ROD)]],
          loc="upper left", bbox_to_anchor=(-0.02, 1.03), fontsize=5.5, handlelength=1.2, handletextpad=0.4,
          borderaxespad=0.2)
ax.set_xlim(-3, 3)
ax.set_ylim(0, 20)
ax.set_yticks([0, 5, 10, 15, 20])
ax.set_xlabel("Potency at the main species, sent on\nminus not sent on (log units)")
ax.set_ylabel("Paper-target pairs (%)")
panel_letter(fig, ax, "D", dx_mm=-10)

# ------------------------------------------------------------------ E: balanced papers
tm = pd.read_csv(RES / "target_medians.tsv", sep="\t")
ax = mm_axes(fig, 72, 16, 40, 38)
order = [("all", "mouse"), ("balanced", "mouse"), ("all", "rat"), ("balanced", "rat")]
jit = np.random.default_rng(0)
for i, (s, sp) in enumerate(order):
    v = tm[(tm.set == s) & (tm.species == sp)].median_delta.clip(-2, 2).to_numpy()
    x = i + jit.uniform(-0.22, 0.22, len(v))
    ax.scatter(x, v, s=2.2, color=PAL["mid"] if s == "all" else PAL["ink2"], lw=0, zorder=2)
    m = N["target_medians"][f"{s}_{sp}"]["median"]
    ax.plot([i - 0.32, i + 0.32], [m, m], color=INK, lw=1.4, zorder=3)
    ax.text(i, 2.15, f"{m:+.2f}", ha="center", va="bottom", fontsize=5.5)
zero_line(ax, vertical=False)
ax.set_xticks(range(4))
ax.set_xticklabels(["All\npapers", "Balanced", "All\npapers", "Balanced"])
ax.text(0.5, -0.20, "Mouse", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.text(2.5, -0.20, "Rat", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.set_ylim(-2.1, 2.5)
ax.set_xlim(-0.6, 3.6)
ax.set_ylabel("Median gap per target (log units)")
panel_letter(fig, ax, "E", dx_mm=-11)

# ------------------------------------------------------------------ F: tenfold target-level gaps vs same-paper human nulls
ax = mm_axes(fig, 132, 16, 36, 38)
bars = [("mouse", "Mouse", ROD), ("rat", "Rat", ROD), ("first2", "Human A", EQ), ("randpair", "Human B", EQ),
        ("nearpair", "Human C", EQ)]
for i, (k, lab, col) in enumerate(bars):
    h, n = N["equal_rate"][k]["hits"], N["equal_rate"][k]["n"]
    p = h / n
    z = 1.96
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    hw = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    ax.bar(i, 100 * p, width=0.65, color=col, lw=0)
    ax.plot([i, i], [100 * (c - hw), 100 * (c + hw)], color=INK, lw=0.6)
    ax.text(i, 100 * (c + hw) + 0.5, f"{h}/{n}", ha="center", va="bottom", fontsize=5, rotation=90)
ax.set_xticks(range(len(bars)))
ax.set_xticklabels([b[1] for b in bars], rotation=45, ha="right")
ax.set_ylim(0, 18)
ax.set_yticks([0, 5, 10, 15])
ax.set_ylabel("Targets with a tenfold gap (%)")
panel_letter(fig, ax, "F", dx_mm=-10)

audit_text(fig)
out = HERE / "figures"
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "chembl-species-gaps"
site.mkdir(parents=True, exist_ok=True)
shutil.copy(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
