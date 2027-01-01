"""Figure 1: the posted tests of NCT05983367 against recomputation, and the survival histories behind its landmarks.
Reads results/tests.json, results/km_histories.tsv and numbers.json; writes figures/fig1.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save  # noqa: E402

A = Path(__file__).resolve().parent
T = json.load(open(A / "results" / "tests.json"))
N = json.load(open(A / "numbers.json"))
H = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in list(open(A / "results" / "km_histories.tsv"))[1:]}

C_OMP, C_PBO = PAL["violet"], PAL["mid"]
C_POST, C_TWO, C_ONE = PAL["magenta"], PAL["blue"], PAL["sage"]

fig = new_figure(height_mm=102)
top_y, bot_y, h = 60, 9, 34

# (A) response by stratum
ax = mm_axes(fig, 13, top_y, 46, h)
style_axes(ax)
st = T["orr"]["strata"]
labels = ["Prior\nbevacizumab", "No prior\nbevacizumab", "All"]
omp = [st["prior_bev"][:2], st["no_prior_bev"][:2], T["orr"]["ompenaclid"]]
pbo = [st["prior_bev"][2:], st["no_prior_bev"][2:], T["orr"]["placebo"]]
x = np.arange(3)
w = 0.34
for i in range(3):
    for dx, (r, n), col in ((-w / 2, omp[i], C_OMP), (w / 2, pbo[i], C_PBO)):
        ax.bar(x[i] + dx, 100 * r / n, w * 0.92, color=col, lw=0)
        ax.text(x[i] + dx, 100 * r / n + 1.5, f"{r}/{n}", ha="center", va="bottom", fontsize=5.5)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylabel("Objective response (%)")
ax.set_ylim(0, 68)
ax.set_xlim(-0.6, 2.6)
ax.bar([0], [0], color=C_OMP, label="Ompenaclid")
ax.bar([0], [0], color=C_PBO, label="Placebo")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.04), fontsize=6)
panel_letter(fig, ax, "A", dx_mm=-11)


def pdots(ax, items, letter, xl):
    style_axes(ax)
    y = np.arange(len(items))[::-1]
    for yy, (lab, v, col, *fmt) in zip(y, items):
        ax.plot([0, v], [yy, yy], color=PAL["light"], lw=0.8, zorder=1)
        ax.scatter([v], [yy], s=16, color=col, zorder=3, lw=0)
        ax.text(v, yy + 0.22, (fmt[0] if fmt else "{:.3f}").format(v), fontsize=5.5, ha="center" if v < 0.85 else "right", va="bottom")
    ax.set_yticks(y)
    ax.set_yticklabels([i[0] for i in items])
    ax.set_xlim(0, 1.05)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_ylim(-0.6, len(items) - 0.2)
    ax.axvline(0.05, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
    ax.set_xlabel(xl)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    panel_letter(fig, ax, letter, dx_mm=-31)


o = T["orr"]
ax = mm_axes(fig, 95, top_y, 26, h)
pdots(ax, [("Posted, labeled one-sided", o["posted_p"], C_POST),
           ("Two-sided", o["p_two_sided"], C_TWO),
           ("One-sided", o["p_one_sided"], C_ONE),
           ("One-sided, corrected", o["p_one_sided_cc"], C_ONE),
           ("One-sided, exact", o["p_exact_one_sided"], C_ONE),
           ("Risk difference, one-sided", o["p_mh_rd_one_sided"], C_ONE)],
      "B", "Response P value")

p = T["pfs"]
ax = mm_axes(fig, 152, top_y, 18, h)
pdots(ax, [("Posted, labeled one-sided", p["posted_p"], C_POST, "{:.4f}"),
           ("Two-sided, from HR", p["p_two_sided"], C_TWO),
           ("One-sided, from HR", p["p_one_sided"], C_ONE)],
      "C", "PFS P value")

# (D) posted overall-survival landmarks with 90% intervals
ax = mm_axes(fig, 13, bot_y, 38, h)
style_axes(ax)
K = json.load(open(A / "results" / "km_enum.json"))
for arm, col, dx in (("ompenaclid", C_OMP, -0.25), ("placebo", C_PBO, 0.25)):
    pp = K[arm]["posted"]
    for mth in ("9", "12"):
        est, lo, hi = pp[mth]
        ax.plot([int(mth) + dx] * 2, [lo, hi], color=col, lw=1.0)
        ax.scatter([int(mth) + dx], [est], s=16, color=col, zorder=3, lw=0)
ax.set_xticks([9, 12])
ax.set_xticklabels(["9 months", "12 months"])
ax.set_xlim(7.6, 13.4)
ax.set_ylim(40, 100)
ax.set_ylabel("Overall survival, posted (%)")
panel_letter(fig, ax, "D", dx_mm=-11)

# (E) reconstructed number at risk at each death
ax = mm_axes(fig, 70, bot_y, 50, h)
style_axes(ax)
for arm, col, mk in (("placebo", C_PBO, "o"), ("ompenaclid", C_OMP, "s")):
    r = [int(v) for v in H[arm][3].split(",")]
    d9 = int(H[arm][1])
    k = np.arange(1, len(r) + 1)
    ax.plot(k, r, color=col, lw=0.8, zorder=2)
    ax.scatter(k[:d9], r[:d9], s=14, marker=mk, color=col, zorder=3, lw=0)
    if len(r) > d9:
        ax.scatter(k[d9:], r[d9:], s=14, marker=mk, facecolor="white", edgecolor=col, lw=0.8, zorder=3)
ax.set_xlabel("Death, in order")
ax.set_ylabel("Number at risk at the death")
ax.set_xticks(range(1, 12))
ax.set_xlim(0.4, 11.6)
ax.set_ylim(0, 40)
panel_letter(fig, ax, "E", dx_mm=-11)

# (F) deaths: reconstruction against the adverse-event module
ax = mm_axes(fig, 140, bot_y, 29, h)
style_axes(ax)
rec = [int(H["ompenaclid"][2]), int(H["placebo"][2])]
ae = [T["deaths_ae"]["ompenaclid"][0], T["deaths_ae"]["placebo"][0]]
xx = np.arange(2)
for i, (col) in enumerate((C_OMP, C_PBO)):
    ax.bar(xx[0] + (i - 0.5) * 0.36, rec[i], 0.33, color=col, lw=0)
    ax.bar(xx[1] + (i - 0.5) * 0.36, ae[i], 0.33, color=col, lw=0)
    ax.text(xx[0] + (i - 0.5) * 0.36, rec[i] + 0.3, str(rec[i]), ha="center", va="bottom", fontsize=5.5)
    ax.text(xx[1] + (i - 0.5) * 0.36, ae[i] + 0.3, str(ae[i]), ha="center", va="bottom", fontsize=5.5)
ax.set_xticks(xx)
ax.set_xticklabels(["Reconstructed,\nby 12 months", "Safety\ntables"])
ax.set_ylabel("Deaths")
ax.set_ylim(0, 14)
ax.set_xlim(-0.6, 1.6)
panel_letter(fig, ax, "F", dx_mm=-9)

audit_text(fig)
out = A / "figures"
out.mkdir(exist_ok=True)
save(fig, str(out / "fig1"))
site = REPO / "site" / "assets" / "figures" / "ompenaclid-record"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(out / "fig1.png", site / "fig1.png")
print("wrote", out / "fig1.png")
