"""Figure 1: a GC-content axis separates patients from controls in two of the public series, and sets the order of
their unadjusted gene lists. Reads results/ and numbers.json only."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, INK, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from common import A, REPO, RES, SLUG  # noqa: E402

N = json.load(open(A / "numbers.json"))
S = json.load(open(RES / "series.json"))
smp = pd.read_csv(RES / "samples.tsv", sep="\t")
bins = pd.read_csv(RES / "gc_bins.tsv", sep="\t")
perm = pd.read_csv(RES / "permutations.tsv", sep="\t")
rng = np.random.default_rng(1)

COL = {"GSE326777": PAL["magenta"], "GSE261866": PAL["mid"], "GSE293224": PAL["violet"],
       "GSE196070": PAL["blue"], "GSE303431": PAL["dusty"], "GSE149050": PAL["lavender"],
       "GSE309422": PAL["lavender"], "GSE153781": PAL["lavender"], "RA": PAL["sage"]}
SHORT = {g: g[3:] + "\n" + ("SSc" if g in ("GSE196070", "GSE303431") else "SLE") for g in COL if g.startswith("GSE")}
LAB = {"GSE326777": "GSE326777 SLE", "GSE261866": "GSE261866 SLE", "GSE293224": "GSE293224 SLE",
       "GSE149050": "GSE149050 SLE", "GSE309422": "GSE309422 SLE", "GSE153781": "GSE153781 SLE",
       "GSE196070": "GSE196070 SSc", "GSE303431": "GSE303431 SSc", "RA": "GSE326777 RA"}

fig = new_figure(height_mm=104)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 9, 62, 36, 34)
style_axes(ax)
x = np.linspace(0, 1, 50)
ax.plot(x, np.zeros_like(x), color=PAL["ink2"], lw=1.0)
ax.plot(x, 0.6 - 1.2 * x, color=PAL["magenta"], lw=1.4)
gx = rng.uniform(0.03, 0.97, 40)
ax.scatter(gx, 0.6 - 1.2 * gx + rng.normal(0, 0.12, 40), s=3, color=PAL["magenta_light"], lw=0, zorder=1)
ax.text(0.98, 0.07, "Control library", ha="right", va="bottom", fontsize=6)
ax.text(0.02, 0.7, "Patient library", ha="left", va="bottom", fontsize=6)
ax.set_xlim(0, 1)
ax.set_ylim(-0.8, 0.95)
ax.set_xticks([0.05, 0.95])
ax.set_xticklabels(["GC-poor", "GC-rich"])
ax.set_yticks([0])
ax.set_yticklabels(["0"])
ax.set_xlabel("Gene GC content")
ax.set_ylabel("Expression relative to average")
panel_letter(fig, ax, "A", dx_mm=-8)

# ---------------------------------------------------------------- B: mean unadjusted effect by exon-GC bin
ax = mm_axes(fig, 59, 62, 44, 34)
style_axes(ax)
ax.axhline(0, color=PAL["light"], lw=0.6, zorder=0)
for gse in ["GSE303431", "GSE293224", "GSE261866", "GSE196070", "GSE326777"]:
    b = bins[(bins["series"] == gse) & (bins["model"] == "none")].sort_values("bin")
    ls = (0, (2, 1.2)) if gse == "GSE261866" else "-"
    ax.plot(100 * b["gc"], b["beta"], color=COL[gse], lw=1.0, ls=ls, marker="o", ms=1.6, label=LAB[gse])
ax.set_xlabel("Exon GC content (%)")
ax.set_ylabel("Mean patient − control (SD)")
ax.legend(loc="upper right", fontsize=5.5, ncol=1, handlelength=1.6)
panel_letter(fig, ax, "B", dx_mm=-9)

# ---------------------------------------------------------------- C: per-sample GC score, centred on controls
ax = mm_axes(fig, 119, 62, 50, 34)
style_axes(ax)
order = ["GSE326777", "GSE261866", "GSE293224", "GSE196070", "GSE303431"]
for i, gse in enumerate(order):
    d = smp[smp["series"] == gse]
    c = d[d["group"] == "ctrl"]["chr_gc_score"]
    z = (d["chr_gc_score"] - c.mean()) / c.std(ddof=1)
    for j, (grp, off) in enumerate((("ctrl", -0.18), ("case", 0.18))):
        zz = z[d["group"] == grp].values
        xx = i + off + rng.uniform(-0.1, 0.1, len(zz))
        ax.scatter(xx, zz, s=4, lw=0, color=PAL["mid"] if grp == "ctrl" else COL[gse], zorder=2)
        ax.plot([i + off - 0.14, i + off + 0.14], [np.median(zz)] * 2, color=INK, lw=0.8, zorder=3)
ax.axhline(0, color=PAL["light"], lw=0.6, zorder=0)
ax.set_xticks(range(len(order)))
ax.set_xticklabels([SHORT[g] for g in order], fontsize=5.5)
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel("GC score (control SD)")
ax.scatter([], [], s=4, color=PAL["mid"], label="Controls")
ax.scatter([], [], s=4, color=PAL["ink2"], label="Patients")
ax.legend(loc="lower left", fontsize=5.5, ncol=2, handletextpad=0.1, columnspacing=0.6)
panel_letter(fig, ax, "C", dx_mm=-9)

# ---------------------------------------------------------------- D: Hedges g of the GC score, and E: gene-GC correlation
rows = ["GSE326777", "GSE261866", "GSE293224", "GSE149050", "GSE309422", "GSE153781", "GSE196070", "GSE303431", "RA"]
y = np.arange(len(rows))[::-1]
axd = mm_axes(fig, 33, 10, 36, 38)
style_axes(axd)
axd.axvline(0, color=PAL["light"], lw=0.6, zorder=0)
for yy, gse in zip(y, rows):
    if gse == "RA":
        s = S["GSE326777_RA_vs_ctrl"]["g_chr_gc_score"]
    else:
        s = S[gse]["g_chr_gc_score"]
    g, se, p = s
    axd.plot([g - 1.96 * se, g + 1.96 * se], [yy, yy], color=COL[gse], lw=0.9)
    axd.scatter([g], [yy], s=12, color=COL[gse] if p < 0.05 else "white", edgecolor=COL[gse], lw=0.8, zorder=3)
axd.set_yticks(y)
axd.set_yticklabels([LAB[g] for g in rows], fontsize=5.5)
axd.set_ylim(-0.6, len(rows) - 0.4)
axd.set_xlabel("GC score, Hedges g")
panel_letter(fig, axd, "D", dx_mm=-24)

axe = mm_axes(fig, 75, 10, 34, 38)
style_axes(axe)
axe.axvline(0, color=PAL["light"], lw=0.6, zorder=0)
for yy, gse in zip(y, rows):
    if gse == "RA":
        rho = S["GSE326777_RA_vs_ctrl"]["none_rho_within_chr"][0]
    else:
        rho = S[gse]["none_rho_within_chr"][0]
    if gse in ("GSE326777", "GSE196070", "GSE293224"):
        nl = perm[perm["series"] == gse]["rho"]
        axe.plot([nl.quantile(0.025), nl.quantile(0.975)], [yy, yy], color=PAL["light"], lw=3.2, solid_capstyle="butt",
                 zorder=1)
    axe.scatter([rho], [yy], s=12, color=COL[gse], lw=0, zorder=3)
    if gse == "GSE293224":
        axe.scatter([N["planted_GSE293224"]["rho_after"]], [yy], s=12, facecolor="white", edgecolor=COL[gse], lw=0.8,
                    zorder=3, marker="D")
axe.set_yticks(y)
axe.set_yticklabels([])
axe.set_ylim(-0.6, len(rows) - 0.4)
axe.set_xlim(-0.7, 0.55)
axe.set_xlabel("Gene effect vs exon GC, ρ")
panel_letter(fig, axe, "E", dx_mm=-4)

# ---------------------------------------------------------------- F: share of the top-100 down and up genes in the GC-richest fifth
axf = mm_axes(fig, 125, 10, 44, 38)
style_axes(axf)
order = ["GSE326777", "GSE261866", "GSE293224", "GSE196070", "GSE303431"]
for i, gse in enumerate(order):
    n = N[gse]
    axf.bar(i - 0.19, n["unadj_top100down_top_gc_fifth_pct"], width=0.36, color=COL[gse], lw=0)
    axf.bar(i + 0.19, n["unadj_top100up_top_gc_fifth_pct"], width=0.36, color="white", edgecolor=COL[gse], lw=0.6)
    axf.plot([i - 0.42, i + 0.42], [n["bg_top_gc_fifth_pct"]] * 2, color=INK, lw=0.7, ls=(0, (2, 1)))
axf.set_xticks(range(len(order)))
axf.set_xticklabels([SHORT[g] for g in order], fontsize=5.5)
axf.set_ylabel("In GC-richest fifth (%)")
axf.set_ylim(0, 92)
axf.legend(handles=[Patch(facecolor=PAL["ink2"], lw=0, label="Top 100 lower in patients"),
                    Patch(facecolor="white", edgecolor=PAL["ink2"], lw=0.6, label="Top 100 higher in patients"),
                    Line2D([], [], color=INK, lw=0.7, ls=(0, (2, 1)), label="All tested genes")],
           loc="upper left", fontsize=5.5)
panel_letter(fig, axf, "F", dx_mm=-9)

audit_text(fig)
out = A / "figures" / "fig1"
save(fig, str(out))
dest = REPO / "site" / "assets" / "figures" / SLUG
dest.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", dest / "fig1.png")
print("fig1 written")
