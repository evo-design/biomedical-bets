#!/usr/bin/env python3
"""Figure 2: splice models predict that compact constructs carrying the RAC1 neojunction stay in the normal 'off'
configuration (weak neojunction ends, strong canonical sites). Reads only results/ tables. Writes
figures/fig2.{pdf,png} and copies the PNG to site/assets/figures/splice-junction-gates/fig2.png."""
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from sjg import HERE, REPO, RES  # noqa: E402

TUM = PAL["magenta"]
site = pd.read_csv(RES / "model_sites.tsv", sep="\t")
new = pd.read_csv(RES / "model_new_sites.tsv", sep="\t")
hist = pd.read_csv(RES / "model_calibration_hist.tsv", sep="\t")
r = site[site.gene == "RAC1"].copy()
compact = r.family.isin(["nj", "cassette"]) & ~r.id.str.contains("full")
CANON = {"e3_acceptor", "e3_donor", "e4_acceptor", "e4_donor", "e5_acceptor", "e5_donor", "e6_acceptor", "ex5_acceptor",
         "ex5_donor", "ex3_donor", "ex4_acceptor", "ex4_donor"}
E3B = {"e3b_acceptor", "e3b_donor", "ex3b_acceptor", "ex3b_donor"}


def klass(row):
    if row.family == "mut":
        return "mutated" if row.site in ("neo_donor", "neo_acceptor") else None
    if row.site == "neo_donor":
        return "neo_donor"
    if row.site == "neo_acceptor":
        return "neo_acceptor"
    if row.site in E3B:
        return "e3b"
    if row.site in CANON:
        return "canon"
    return None


r["klass"] = r.apply(klass, axis=1)
ROWS = [("canon", "Canonical exon ends"), ("e3b", "Exon 3b ends"), ("neo_donor", "Neojunction donor"),
        ("neo_acceptor", "Neojunction acceptor"), ("mutated", "Neojunction ends,\nGT/AG mutated"),
        ("new", "Strongest new site")]
CTX = [("native", "native gene", PAL["ink"]), ("cassette", "compact cassette", PAL["violet"]),
       ("nj", "compact minigene", PAL["blue"])]

fig = new_figure(100)

# ---------------------------------------------------------------- A: construct schematic
ax = mm_axes(fig, 4, 62, 66, 34)
ax.set_xlim(0, 100)
ax.set_ylim(-30, 22)
ax.axis("off")


def exon(x0, x1, y, lab, fc=PAL["light"]):
    ax.add_patch(mpatches.Rectangle((x0, y - 3), x1 - x0, 6, fc=fc, ec=PAL["ink"], lw=0.5))
    ax.text((x0 + x1) / 2, y, lab, ha="center", va="center", fontsize=5.5)


def arc(x0, x1, y, h, up, **kw):
    t = np.linspace(0, np.pi, 50)
    xs = x0 + (x1 - x0) * (1 - np.cos(t)) / 2
    ys = (y + 3 if up else y - 3) + (1 if up else -1) * h * np.sin(t)
    ax.plot(xs, ys, **kw)


y1 = 6
ax.plot([0, 100], [y1, y1], color=PAL["ink"], lw=0.4, zorder=0)
CX = {"3": (2, 12), "3b": (25, 30), "4": (43, 49), "5": (62, 78), "6": (91, 99)}
for k, (a, b) in CX.items():
    exon(a, b, y1, k, PAL["violet_light"] if k == "3b" else PAL["light"])
nd, na = 26.4, 73.0
for x in (nd, na):
    ax.plot([x, x], [y1 - 3, y1 + 3], color=TUM, lw=0.9)
arc(12, 25, y1, 5, True, color=PAL["mid"], lw=0.7)
arc(30, 43, y1, 5, True, color=PAL["mid"], lw=0.7)
arc(49, 62, y1, 5, True, color=PAL["mid"], lw=0.7)
arc(78, 91, y1, 5, True, color=PAL["mid"], lw=0.7)
arc(nd, na, y1, 8, False, color=TUM, lw=1.1)
ax.text(0, 18, "Compact cassette: introns 3, 3b and 4 cut to 300, 500 or 800 nt", fontsize=5.5, ha="left")
y2 = -20
ax.plot([10, 90], [y2, y2], color=PAL["ink"], lw=0.4, zorder=0)
exon(10, 30, y2, "150 nt", PAL["violet_light"])
exon(70, 90, y2, "150 nt")
arc(30, 70, y2, 4, True, color=TUM, lw=1.1)
for x in (30, 70):
    ax.plot([x, x], [y2 - 3, y2 + 3], color=TUM, lw=0.9)
ax.text(50, y2 + 8.5, "neojunction intron, 300-800 nt", fontsize=5.5, ha="center")
ax.text(0, -9.5, "Compact minigene", fontsize=5.5, ha="left")
panel_letter(fig, ax, "A", dx_mm=-2, dy_mm=-1)

# ---------------------------------------------------------------- B, C: site scores by class
rng = np.random.default_rng(20261224)


def strip(axx, col, newcol, xlabel):
    style_axes(axx)
    n = len(ROWS)
    for i, (k, _) in enumerate(ROWS):
        yy = n - 1 - i
        for j, (fam, lab, c) in enumerate(CTX):
            if k == "new":
                v = new[(new.gene == "RAC1") & (new.family == fam)][newcol].to_numpy()
            else:
                sel = (r.klass == k) & ((r.family == fam) & (compact | (r.family == "native")) if k != "mutated"
                                        else (r.family == "mut") & r.id.str.contains(fam))
                v = r.loc[sel, col].to_numpy()
            if len(v) == 0:
                continue
            off = (j - 1) * 0.24
            jit = rng.uniform(-0.07, 0.07, len(v))
            axx.scatter(v, yy + off + jit, s=5 if fam != "native" else 9, color=c, lw=0, alpha=0.85,
                        label=lab if i == 0 or (k == "neo_donor" and fam == "native") else None, zorder=3)
    axx.axvline(0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)), zorder=1)
    axx.set_xlim(-0.02, 1.02)
    axx.set_xticks([0, 0.5, 1])
    axx.set_xticklabels(["0", "0.5", "1"])
    axx.set_ylim(-0.6, n - 0.4)
    axx.set_yticks(range(n))
    axx.set_xlabel(xlabel)


axb = mm_axes(fig, 101, 62, 30, 34)
strip(axb, "spliceai", "best_new_spliceai", "SpliceAI score")
axb.set_yticklabels([lab for _, lab in ROWS][::-1])
panel_letter(fig, axb, "B", dx_mm=-29, dy_mm=0)
axc = mm_axes(fig, 138, 62, 30, 34)
strip(axc, "pangolin", "best_new_pangolin", "Pangolin score")
axc.set_yticklabels([])
h, lab_ = axb.get_legend_handles_labels()
seen = {}
for hh, ll in zip(h, lab_):
    seen.setdefault(ll, hh)
axc.legend([seen[l_] for _, l_, _ in CTX if l_ in seen], [l_ for _, l_, _ in CTX if l_ in seen], loc="center right",
           bbox_to_anchor=(1.0, 0.53), fontsize=5.5, ncol=1, handletextpad=0.1, columnspacing=0.6,
           borderaxespad=0.0, markerscale=1.4)
panel_letter(fig, axc, "C", dx_mm=-4, dy_mm=0)

# ---------------------------------------------------------------- D: calibration in the native loci
axd = mm_axes(fig, 14, 12, 50, 34)
style_axes(axd)
surv_min = 1.0  # smallest nonzero fraction plotted; sets the log-axis floor so no curve is cut off
for model, ls in [("SpliceAI", "-"), ("Pangolin", (0, (2.5, 1.5)))]:
    for st, c in [("annotated", PAL["ink"]), ("unannotated", PAL["mid"])]:
        x = hist[(hist.model == model) & (hist.set == st)].sort_values("bin_lo")
        cnt = x["count"].to_numpy()
        surv = cnt[::-1].cumsum()[::-1] / cnt.sum()
        surv_min = min(surv_min, surv[surv > 0].min())
        axd.step(x.bin_lo, surv, where="post", color=c, lw=0.9, ls=ls,
                 label=f"{model}, {'annotated sites' if st == 'annotated' else 'other GT/AG'}")
nat = r[(r.family == "native") & r.site.isin(["neo_donor", "neo_acceptor"])]
d_floor = surv_min / 3
for _, row in nat.iterrows():
    axd.plot([row.spliceai] * 2, [d_floor, d_floor * 1.8], color=TUM, lw=1.0)
axd.axvline(0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
axd.set_yscale("log")
axd.set_ylim(d_floor, 1.5)
axd.set_xlim(0, 1)
axd.set_xticks([0, 0.5, 1])
axd.set_xticklabels(["0", "0.5", "1"])
axd.set_xlabel("Score threshold")
axd.set_ylabel("Fraction of positions above")
axd.legend(loc="upper left", fontsize=5, handlelength=2.2, borderaxespad=0.0, frameon=True, facecolor="white",
           edgecolor="none", framealpha=1, bbox_to_anchor=(0.1, 0.9))
panel_letter(fig, axd, "D", dx_mm=-12)

# ---------------------------------------------------------------- E: score by intron length (cassette, neo ends vs canonical)
axe = mm_axes(fig, 101, 12, 67, 34)
style_axes(axe)
cas = r[(r.family == "cassette")].copy()
cas["Lx"] = cas.L.replace(0, 1200)
for k, c, lab in [("canon", PAL["mid"], "canonical exon ends"), ("e3b", PAL["violet_mid"], "exon 3b ends"),
                  ("neo_donor", TUM, "neojunction donor"), ("neo_acceptor", PAL["magenta_light"],
                                                            "neojunction acceptor")]:
    x = cas[cas.klass == k]
    jit = rng.uniform(-25, 25, len(x))
    axe.scatter(x.Lx + jit, x.spliceai, s=6, color=c, lw=0.3 if k == "neo_acceptor" else 0,
                edgecolor=TUM if k == "neo_acceptor" else None, label=lab, zorder=3)
axe.axhline(0.5, color=PAL["ink2"], lw=0.5, ls=(0, (2, 2)))
axe.set_xlim(150, 1350)
axe.set_xticks([300, 500, 800, 1200])
axe.set_xticklabels(["300", "500", "800", "native"])
axe.set_ylim(-0.02, 1.02)
axe.set_yticks([0, 0.5, 1])
axe.set_yticklabels(["0", "0.5", "1"])
axe.set_xlabel("Length of introns 3, 3b and 4 in the cassette (nt)")
axe.set_ylabel("SpliceAI score")
axe.legend(loc="center", fontsize=5.5, handletextpad=0.1, borderaxespad=0.0, bbox_to_anchor=(0.5, 0.3), ncol=2,
           columnspacing=1.2)
panel_letter(fig, axe, "E", dx_mm=-11)

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
dst = REPO / "site" / "assets" / "figures" / "splice-junction-gates"
dst.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", dst / "fig2.png")
print("wrote", out)
