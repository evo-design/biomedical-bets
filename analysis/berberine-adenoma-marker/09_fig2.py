"""Figure 2: the printed statistics and plots point to 33 placebo adenomas, and to unpaired tests.

(A) Two-sided Pearson P for the printed r at each sample size, divided by the printed P (placebo Fig. S6M; berberine
    Fig. 6A as a control).
(B) Marks counted in each column of the six adenoma panels.
(C) Largest gap between the median and quartile lines drawn in a violin and the Prism quartiles of all plotted marks
    (diamond) or of each subset with one mark left out (dots).
(D) P recomputed from the digitized values with each test, divided by the printed P, with 95% digitization bands.
(E) Placebo Student P values after leaving out one recurrent adenoma (the 16 + 16 of the text), against the printed
    values and the full 33.
Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and copies fig2.png to the site folder.
"""
import json
import shutil
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from figstyle import PAL, INK, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import FIG, RES, SITE, PRINTED, SCATTER_OF  # noqa: E402

N = json.load(open(HERE / "numbers.json"))
imp = pd.read_csv(RES / "implied_n.tsv", sep="\t")
cnt = pd.read_csv(RES / "counts.tsv", sep="\t").set_index(["panel", "group"])
gaps = pd.read_csv(RES / "violin_dropone_gaps.tsv", sep="\t")
aud = pd.read_csv(RES / "test_audit.tsv", sep="\t")
drop = pd.read_csv(RES / "placebo_dropone.tsv", sep="\t")
COL = {"berberine": PAL["blue"], "placebo": PAL["magenta"]}
NULL = matplotlib.ticker.NullLocator()
rng = np.random.default_rng(11)

fig = new_figure(height_mm=104)
H = 33.0
ROW2 = 11.0
ROW1 = ROW2 + H + 20.0
axA = mm_axes(fig, 13.0, ROW1, 40.0, H)
axB = mm_axes(fig, 67.0, ROW1, 44.0, H)
axC = mm_axes(fig, 128.0, ROW1, 41.0, H)
axD = mm_axes(fig, 13.0, ROW2, 96.0, H)
axE = mm_axes(fig, 128.0, ROW2, 41.0, H)

# (A) implied n
style_axes(axA, grid=True)
for panel, arm, stated in (("S6M", "placebo", PRINTED["S6M_n_stated"]), ("6A", "berberine", PRINTED["6A_n_stated"])):
    d = imp[(imp.panel == panel) & (imp.n >= 27) & (imp.n <= 37)]
    pr = PRINTED[f"{panel}_p"]
    axA.plot(d.n, d.p_two_sided / pr, color=COL[arm], lw=0.8, zorder=2)
    axA.vlines(d.n, d.p_min / pr, d.p_max / pr, color=COL[arm], lw=0.8)
    st = d[d.n == stated]
    axA.scatter(st.n, st.p_two_sided / pr, s=34, facecolor="white", edgecolor=COL[arm], zorder=4, lw=0.8)
    ok = d[d.compatible]
    axA.scatter(ok.n, ok.p_two_sided / pr, s=12, color=COL[arm], zorder=5, lw=0)
axA.axhline(1, color=INK, lw=0.5, ls="--", zorder=1)
axA.set_xlim(26.5, 37.5)
axA.set_xticks([28, 30, 32, 34, 36])
axA.set_ylim(0.6, 1.8)
axA.set_xlabel("Sample size n")
axA.set_ylabel("P at n / printed P")
axA.scatter([], [], s=10, color=COL["placebo"], label="Placebo, S6M")
axA.scatter([], [], s=10, color=COL["berberine"], label="Berberine, 6A")
axA.legend(loc="upper right", handletextpad=0.1)

# (B) marks per column
style_axes(axB, grid=True)
order = [("6A", "berberine"), ("6B", "berberine"), ("6C", "berberine"), ("6E", "placebo"), ("6F", "placebo"),
         ("S6M", "placebo")]
for i, (p, arm) in enumerate(order):
    for j, (g, mk) in enumerate((("Rec", "o"), ("Non-rec", "s"))):
        x = i + (-0.17 if j == 0 else 0.17)
        stated = PRINTED[f"{SCATTER_OF[arm]}_n_stated"] // 2  # stated per-group n: 30 -> 15 + 15, 32 -> 16 + 16
        axB.plot([x - 0.14, x + 0.14], [stated, stated], color=INK, lw=0.8)
        fc = cnt.loc[(p, g), "final_count"]
        axB.scatter([x], [fc], s=16, marker=mk, color=COL[arm], zorder=3, lw=0)
        ac = cnt.loc[(p, g), "auto_count"]
        if ac != fc:
            axB.scatter([x], [ac], s=16, marker=mk, facecolor="white", edgecolor=COL[arm], zorder=3, lw=0.7)
axB.set_xticks(range(len(order)))
axB.set_xticklabels([p for p, _ in order])
axB.set_xlim(-0.6, len(order) - 0.4)
axB.set_ylim(13.5, 17.8)
axB.set_yticks([14, 15, 16, 17])
axB.set_xlabel("Panel")
axB.set_ylabel("Marks counted")

# (C) violin lines: all marks vs subsets with one left out
style_axes(axC)
cases = [(p, g, arm, f"{p} {g.lower()}\n({int(cnt.loc[(p, g), 'final_count'])})")
         for p, g, arm in (("6E", "Rec", "placebo"), ("6F", "Non-rec", "placebo"), ("6B", "Non-rec", "berberine"))]
for i, (p, g, arm, lab) in enumerate(cases):
    d = gaps[(gaps.panel == p) & (gaps.group == g)]
    sub = d[d.left_out != "none"].max_gap.values
    full = float(d[d.left_out == "none"].max_gap.iloc[0])
    axC.scatter(i + rng.uniform(-0.18, 0.18, len(sub)), sub, s=6, facecolor="white", edgecolor=COL[arm], lw=0.5, zorder=3)
    axC.scatter([i], [full], s=22, marker="D", color=COL[arm], zorder=4, lw=0)
axC.set_yscale("log")
axC.set_ylim(3e-4, 0.3)
axC.set_yticks([0.001, 0.01, 0.1])
axC.set_yticklabels(["0.001", "0.01", "0.1"])
axC.yaxis.set_minor_locator(NULL)
axC.set_xticks(range(len(cases)))
axC.set_xticklabels([c[3] for c in cases])
axC.set_xlim(-0.6, len(cases) - 0.4)
axC.set_ylabel("Largest gap to drawn lines")

# (D) test audit
style_axes(axD, grid=True)
tests = [("student_2s", "Student,\ntwo-sided"), ("welch_2s", "Welch,\ntwo-sided"), ("mwu_2s", "Mann–Whitney,\ntwo-sided"),
         ("student_1s", "Student,\none-sided")]
panels = [("6B", "berberine"), ("6C", "berberine"), ("6E", "placebo"), ("6F", "placebo")]
for ti, (t, _) in enumerate(tests):
    for pi, (p, arm) in enumerate(panels):
        for di, dig in enumerate(("violin", "scatter")):
            r_ = aud[(aud.panel == p) & (aud.test == t) & (aud.digitization == dig)].iloc[0]
            x = ti + (pi - 1.5) * 0.19 + (di - 0.5) * 0.06
            axD.vlines(x, r_.band_lo / r_.printed, r_.band_hi / r_.printed, color=COL[arm], lw=0.8)
            mk = {"6B": "o", "6C": "s", "6E": "o", "6F": "s"}[p]
            filled = p in ("6B", "6E")
            axD.scatter([x], [r_.ratio], s=9, marker=mk, facecolor=COL[arm] if filled else "white", edgecolor=COL[arm],
                        lw=0.6, zorder=3)
axD.axhline(1, color=INK, lw=0.5, ls="--")
axD.set_yscale("log")
axD.set_ylim(0.38, 2.7)
axD.set_yticks([0.5, 1, 2])
axD.set_yticklabels(["0.5", "1", "2"])
axD.yaxis.set_minor_locator(NULL)
axD.set_xticks(range(len(tests)))
axD.set_xticklabels([t[1] for t in tests])
axD.set_xlim(-0.55, len(tests) - 0.45)
axD.set_ylabel("Recomputed P / printed P")
for p, arm, mk, filled in (("6B", "berberine", "o", True), ("6C", "berberine", "s", False), ("6E", "placebo", "o", True),
                           ("6F", "placebo", "s", False)):
    axD.scatter([], [], s=9, marker=mk, facecolor=COL[arm] if filled else "white", edgecolor=COL[arm], lw=0.6, label=p)
axD.legend(loc="upper left", ncol=4, columnspacing=0.8, handletextpad=0.1)

# (E) placebo drop-one
style_axes(axE, grid=True)
axE.scatter(drop.p6e, drop.p6f, s=9, facecolor="white", edgecolor=COL["placebo"], lw=0.6, zorder=3, label="16 + 16")
axE.scatter([N["tests"]["full33_p6e"]], [N["tests"]["full33_p6f"]], s=18, color=COL["placebo"], zorder=4, lw=0,
            label="All 33")
axE.scatter([PRINTED["6E_p"]], [PRINTED["6F_p"]], s=30, marker="+", color=INK, zorder=5, lw=0.9, label="Printed")
axE.set_xlim(0.05, 0.23)
axE.set_ylim(0.05, 0.40)
axE.set_xlabel("NNMT P (6E)")
axE.set_ylabel("DNMT1 P (6F)")
axE.legend(loc="upper left", handletextpad=0.1)

for ax, L in ((axA, "A"), (axB, "B"), (axC, "C"), (axD, "D"), (axE, "E")):
    panel_letter(fig, ax, L, dx_mm=-11.0)
audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copy(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2.png")
