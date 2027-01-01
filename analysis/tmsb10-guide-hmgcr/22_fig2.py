"""Figure 2: guides seeding the same HMGCR site, guide A's second target CSDE1 (exploratory), and promoter seed matches genome-wide."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, audit_text, save, gene  # noqa: E402

R = A / "results"
N = json.loads((A / "numbers.json").read_text())
SEED, FREE = PAL["magenta"], PAL["blue"]
fig = new_figure(height_mm=112)

# ---------------------------------------------------------------- A: K562 genome-wide, HMGCR by seed group
ax = mm_axes(fig, 26, 66, 76, 40)
style_axes(ax)
g = pd.read_csv(R / "gwps_hmgcr.tsv", sep="\t")
g = g[g.target != "HMGCR"]
rng = np.random.default_rng(0)
groups = [("none", "No seed", PAL["mid"]), ("elsewhere", "Seed elsewhere", FREE), ("same site", "Seed at +106 to +110", SEED)]
lo = -2.6
same_y = {"TLK1": 0.22, "TMSB10": -0.2, "AAR2": 0.15, "TMEM129": -0.15, "KIAA2013": 0.1}
for i, (k, lab, c) in enumerate(groups):
    sub = g[g.group == k]
    v = np.clip(sub.HMGCR.values, lo, None)
    if k == "same site":
        y = np.array([i + same_y[t] for t in sub.target])
    else:
        y = i + rng.uniform(-0.28, 0.28, len(v))
    ax.scatter(v, y, s=1.5 if k == "none" else 9, color=c, lw=0,
               alpha=0.5 if k == "none" else 1, zorder=2 if k == "none" else 3, rasterized=(k == "none"))
assert set(g[g.group == "same site"].target) == set(same_y)
ax.axvline(N["gwps"]["pct1"], color=INK, lw=0.5, ls=(0, (2, 2)), zorder=1)
for t, dy in same_y.items():
    v = N["gwps"][t]["hmgcr"]
    left = t in ("TLK1", "TMSB10", "TMEM129")
    ax.text(v + (-0.09 if left else 0.09), 2 + dy, gene(t), ha="right" if left else "left", va="center", fontsize=5.5)
ax.text(N["gwps"]["pct1"] - 0.05, -0.55, "1st percentile", ha="right", va="bottom", fontsize=5.5)
ax.set_yticks(range(3))
ax.set_yticklabels([x[1] for x in groups])
ax.set_xlim(lo - 0.1, 1.2)
ax.set_ylim(-0.6, 2.5)
ax.set_xlabel(f"{gene('HMGCR')} change (log2)")
panel_letter(fig, ax, "A", dx_mm=-24, dy_mm=1)

# ---------------------------------------------------------------- B: CSDE1, guide A's second seed target (exploratory)
c = N["csde1"]
ax = mm_axes(fig, 136, 66, 32, 40)
style_axes(ax)
rows = [("H1", c["H1"]), ("K562 essential", c["K562"]), ("RPE1", c["RPE1"]), ("HepG2", c["HepG2"]),
        ("K562 genome-wide", c["gw"]), ("HCT116", c["hct116"])]
other = [(gene(t), c["site_pairs"][t]["gw"]) for t in ["TLK1", "AAR2", "TMEM129", "KIAA2013"]]
yy = list(np.arange(len(rows) + len(other) + 1)[::-1])
yy = yy[:len(rows)] + yy[len(rows) + 1:]
ax.axvline(0, color=PAL["mid"], lw=0.5, zorder=0)
for y, (lab, v) in zip(yy, rows + other):
    ax.plot([0, v], [y, y], color=SEED, lw=0.8)
    ax.scatter([v], [y], s=12, color=SEED, lw=0, zorder=3)
ax.set_yticks(yy)
ax.set_yticklabels([r[0] for r in rows + other])
ax.text(-2.75, yy[0] + 0.75, f"{gene('TMSB10')} guide pair", ha="left", va="center", fontsize=6)
ax.text(-2.75, yy[len(rows)] + 0.85, "K562 genome-wide, same site", ha="left", va="center", fontsize=6)
ax.set_xlim(-2.8, 0.3)
ax.set_ylim(-0.6, yy[0] + 1.2)
ax.set_xlabel(f"{gene('CSDE1')} change (log2)")
panel_letter(fig, ax, "B", dx_mm=-26, dy_mm=1)

# ---------------------------------------------------------------- C: seed length
ax = mm_axes(fig, 22, 16, 58, 34)
style_axes(ax)
bins = ["10", "11", "12", "13", "14-16", "17-20"]
for mode, ls, mkr in [("k562", "-", "o"), ("hct116", (0, (2, 1.5)), "s")]:
    t = pd.read_csv(R / f"gen_{mode}_strata.tsv", sep="\t")
    t = t[t.stratum == "seed length"]
    for pam, c in [("NGG", SEED), ("NAG", PAL["mid"])]:
        s = t[t.PAM == pam].set_index("bin").reindex(bins)
        s = s[s.n_pairs >= 20]
        x = [bins.index(b) for b in s.index]
        ax.plot(x, 100 * s.rate_pct1, color=c, ls=ls, lw=0.8, marker=mkr, ms=2.6, mew=0)
ax.axhline(1, color=INK, lw=0.5, ls=(0, (1, 1.5)))
ax.text(3.1, 34, "NGG", color=INK, fontsize=6, ha="center", va="bottom")
ax.text(3.0, 7, "NAG", color=INK, fontsize=6, ha="center", va="bottom")
ax.set_xticks(range(len(bins)))
ax.set_xticklabels([b.replace("-", "–") for b in bins])
ax.set_xlabel("Seed length (nt)")
ax.set_ylabel("Matched gene in bottom 1% (%)")
ax.set_ylim(0, 100)
panel_letter(fig, ax, "C", dx_mm=-18, dy_mm=1)

# ---------------------------------------------------------------- D: position relative to the TSS
ax = mm_axes(fig, 106, 16, 62, 34)
style_axes(ax)
pos = ["-1000..-301", "-300..-51", "-50..+49", "+50..+300", "+301..+1000", "1-3 kb control"]
labs = ["−1000 to\n−301", "−300 to\n−51", "−50 to\n+49", "+50 to\n+300", "+301 to\n+1000", "1–3 kb\n(control)"]
for mode, ls, mkr in [("k562", "-", "o"), ("hct116", (0, (2, 1.5)), "s")]:
    t = pd.read_csv(R / f"gen_{mode}_strata.tsv", sep="\t")
    t = t[t.stratum == "position"].set_index("bin").reindex(pos)
    ax.plot(range(5), 100 * t.rate_pct1.values[:5], color=SEED, ls=ls, lw=0.8, marker=mkr, ms=2.6, mew=0)
    ax.scatter([5.6], [100 * t.rate_pct1.values[5]], color=PAL["ink2"], marker=mkr, s=7, lw=0, zorder=3)
ax.axhline(1, color=INK, lw=0.5, ls=(0, (1, 1.5)))
ax.set_xticks(list(range(5)) + [5.6])
ax.set_xticklabels(labs)
ax.set_xlim(-0.5, 6.1)
ax.set_ylim(0, 40)
ax.set_xlabel("Seed position from TSS (bp)")
ax.set_ylabel("Matched gene in bottom 1% (%)")
panel_letter(fig, ax, "D", dx_mm=-18, dy_mm=1)
# legend for C and D (line style = dataset)
ax.plot([], [], color=INK, ls="-", marker="o", ms=2.6, mew=0, lw=0.8, label="K562")
ax.plot([], [], color=INK, ls=(0, (2, 1.5)), marker="s", ms=2.6, mew=0, lw=0.8, label="HCT116")
ax.legend(loc="upper left", fontsize=6, handlelength=2.6)

audit_text(fig)
save(fig, str(A / "figures" / "fig2"))
site_dir = A.parents[1] / "site" / "assets" / "figures" / "tmsb10-guide-hmgcr"
site_dir.mkdir(parents=True, exist_ok=True)
shutil.copyfile(A / "figures" / "fig2.png", site_dir / "fig2.png")
