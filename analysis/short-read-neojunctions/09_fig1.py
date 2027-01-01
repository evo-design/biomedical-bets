#!/usr/bin/env python3
"""Figure 1: reads shorter than about 80 nt lose the canonical RPL22 exon 2 -> 3 and RPL7 exon 1 -> 2 junctions, which
inflates the share of the copy-free novel junctions. Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png}
and copies the PNG to site/assets/figures/short-read-neojunctions/fig1.png."""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, audit_text, gene, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402
from srn import GROUP_ORDER, HERE, LONG_GROUPS, REPO, RES  # noqa: E402

SHORT, LONG, COPY = PAL["magenta"], PAL["blue"], PAL["violet"]
N = json.load(open(HERE / "numbers.json"))
B = pl.read_csv(RES / "sra_dose_response.tsv", separator="\t")
R = pl.read_csv(RES / "tcga_ratio_per_tumour.tsv", separator="\t")
S = pl.read_csv(RES / "sra_panel_study_medians.tsv", separator="\t")
W = pl.read_csv(RES / "sra_within_study.tsv", separator="\t")

fig = new_figure(112)

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 4, 62, 58, 44)
ax.set_xlim(0, 100)
ax.set_ylim(-40, 30)
ax.axis("off")
EX = {"1": (2, 9), "2": (24, 38), "3": (55, 70), "4": (86, 100)}
for nm, (a, b) in EX.items():
    ax.add_patch(mpatches.Rectangle((a, 4), b - a, 7, fc=PAL["light"], ec=PAL["ink"], lw=0.5))
    ax.text((a + b) / 2, 7.5, nm, ha="center", va="center", fontsize=6)
ax.plot([0, 100], [7.5, 7.5], color=PAL["ink"], lw=0.4, zorder=0)


def arc(x0, x1, h, y0, **kw):
    t = np.linspace(0, np.pi, 60)
    ax.plot(x0 + (x1 - x0) * (1 - np.cos(t)) / 2, y0 + h * np.sin(t), **kw)


arc(9, 24, 6, 11, color=PAL["mid"], lw=0.8)            # J1
arc(38, 55, 8, 11, color=COPY, lw=1.0)                 # J2 canonical
arc(70, 86, 6, 11, color=COPY, lw=1.0)                 # J3
arc(38, 58, 7, 4, color=SHORT, lw=1.2) if False else None
t = np.linspace(0, np.pi, 60)
ax.plot(38 + 20 * (1 - np.cos(t)) / 2, 4 - 7 * np.sin(t), color=SHORT, lw=1.2)   # NJ below the line
ax.plot([58, 58], [4, 11], color=SHORT, lw=0.9)
ax.text(16.5, 19, "no copy", ha="center", fontsize=6)
ax.text(46.5, 21.5, "copies in\npseudogenes", ha="center", fontsize=6)
ax.text(48, -6.5, "neojunction,\nno copy", ha="center", va="top", fontsize=6)
ax.text(0, 27, gene("RPL22") + " gene", fontsize=6, va="center")
# processed pseudogene and reads
# the box marks the stretch of the pseudogene that matches the junction exactly: the 48-nt read fits inside it and
# the 100-nt read runs past both ends
ax.add_patch(mpatches.Rectangle((43, -31), 25, 5, fc=PAL["violet_light"], ec=PAL["ink"], lw=0.5))
ax.text(41, -28.5, "processed\npseudogene", ha="right", va="center", fontsize=6)
ax.plot([46, 64], [-22.5, -22.5], color=SHORT, lw=1.6, solid_capstyle="butt")
ax.text(66, -22.5, "48 nt: also matches", va="center", fontsize=6)
ax.plot([36, 76], [-36.5, -36.5], color=LONG, lw=1.6, solid_capstyle="butt")
ax.text(78, -36.5, "100 nt: does not", va="center", fontsize=6)
panel_letter(fig, ax, "A", dx_mm=0, dy_mm=-1)

# ---------------------------------------------------------------- B: SRA dose response, canonical junctions
bins = B["bin"].to_list()
x = np.arange(len(bins))
labels = [b.replace("<=", "≤").replace(">", ">") for b in bins]
tcga_span = (0.5, 4.5)   # bins 41-52 .. 75-80 hold TCGA's 48-76 nt reads


def shade(a):
    a.axvspan(*tcga_span, color=PAL["faint"], zorder=0, lw=0)


ax = mm_axes(fig, 76, 66, 42, 38)
shade(ax)
ax.plot(x, B["pooled_j2_over_j1"], "-o", color=PAL["blue"], ms=2.6, lw=0.9, label=gene("RPL22") + " exon 2→3 / exon 1→2")
ax.plot(x, B["r7e1_over_j1"], "-s", color=COPY, ms=2.4, lw=0.9, label=gene("RPL7") + " exon 1→2 / " + gene("RPL22") + " exon 1→2")
ax.set_yscale("log")
ax.set_ylim(0.01, 10)
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=50, ha="right", rotation_mode="anchor")
ax.set_xlabel("Mate length (nt)")
ax.set_ylabel("Junction reads, ratio")
ax.text(2.5, 6.0, "TCGA range", ha="center", fontsize=6)
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.22), fontsize=5.5)
style_axes(ax)
panel_letter(fig, ax, "B", dx_mm=-12)

# ---------------------------------------------------------------- C: alternative-junction share
ax = mm_axes(fig, 130, 66, 40, 38)
shade(ax)
ax.plot(x, 100 * B["nj_psi"], "-o", color=SHORT, ms=2.6, lw=0.9, label=gene("RPL22") + " neojunction")
ax.plot(x, 100 * B["r7nov_psi"], "-s", color=PAL["mauve"], ms=2.4, lw=0.9, label=gene("RPL7") + " alternative acceptor")
ax.axhline(1, color=PAL["ink2"], lw=0.5, ls=(0, (2, 1.5)))
ax.text(7.4, 1.2, "1%", ha="right", va="bottom", fontsize=6)
ax.set_yscale("log")
ax.set_ylim(0.01, 10)
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=50, ha="right", rotation_mode="anchor")
ax.set_xlabel("Mate length (nt)")
ax.set_ylabel("Alternative-junction share (%)")
ax.legend(loc="upper left", bbox_to_anchor=(0.18, 1.22), fontsize=5.5)
style_axes(ax)
panel_letter(fig, ax, "C", dx_mm=-11)

# ---------------------------------------------------------------- D: TCGA per tumour J2/J1
ax = mm_axes(fig, 14, 12, 74, 34)
FLOOR = 0.001
short_lab = {"UNC 2x48/2x50": "UNC\n2x48/50", "UNC 1x76": "UNC\n1x76", "BCGSC STAD 2x50": "STAD\n2x50",
             "BCGSC LAML 2x50": "LAML\n2x50", "BCGSC STAD 2x75": "STAD\n2x75",
             "BCGSC OV/ESCA 2x75": "OV, ESCA\n2x75", "Broad GBM 2x76": "GBM\n2x76"}
rng = np.random.default_rng(7)
for i, grp in enumerate(GROUP_ORDER):
    v = R.filter(pl.col("grp") == grp)["r21"].to_numpy()
    v = np.maximum(v, FLOOR)
    col = LONG if grp in LONG_GROUPS else (PAL["mid"] if grp == "UNC 1x76" else SHORT)
    if len(v) > 400:
        v_pts = rng.choice(v, 400, replace=False)
    else:
        v_pts = v
    ax.scatter(i + rng.uniform(-0.28, 0.28, len(v_pts)), v_pts, s=1.2, color=col, alpha=0.45, lw=0, zorder=2)
    q1, med, q3 = np.quantile(v, [0.25, 0.5, 0.75])
    ax.add_patch(mpatches.Rectangle((i - 0.32, q1), 0.64, q3 - q1, fc="none", ec=PAL["ink"], lw=0.6, zorder=3))
    ax.plot([i - 0.32, i + 0.32], [med, med], color=PAL["ink"], lw=1.0, zorder=3)
ax.set_yscale("log")
ax.set_ylim(FLOOR * 0.8, 3)
ax.set_xlim(-0.6, len(GROUP_ORDER) - 0.4)
ax.set_xticks(range(len(GROUP_ORDER)))
ax.set_xticklabels([short_lab[g] for g in GROUP_ORDER], fontsize=5.5)
ax.set_ylabel(gene("RPL22") + " exon 2→3 / exon 1→2")
style_axes(ax)
panel_letter(fig, ax, "D", dx_mm=-11)

# ---------------------------------------------------------------- E: primary SRA panel test
ax = mm_axes(fig, 104, 12, 30, 34)
SY = 0.003
for rl, col in [("le52", SHORT), ("mid", PAL["mid"]), ("ge75", LONG)]:
    d = S.filter(pl.col("rl") == rl)
    ax.scatter(d["mate_len"], np.maximum(d["med_r21"].to_numpy(), SY), s=6, color=col, lw=0, alpha=0.8, zorder=3)
for st in W["study"].unique().sort().to_list():
    d = W.filter(pl.col("study") == st).sort("mate_len")
    ax.plot(d["mate_len"], np.maximum(d["med_r21"].to_numpy(), SY), color=PAL["ink2"], lw=0.5, zorder=2)
ax.set_yscale("log")
# top of the axis covers the highest study median (at least 10)
ax.set_ylim(SY * 0.7, max(10, 1.5 * max(S["med_r21"].max(), W["med_r21"].max())))
ax.set_xlim(30, 160)
ax.set_xlabel("Mate length (nt)")
ax.set_ylabel("Study median ratio")
ax.text(32, SY * 1.6, "0", fontsize=6, va="center")
style_axes(ax)
panel_letter(fig, ax, "E", dx_mm=-11)

# ---------------------------------------------------------------- F: TCGA informative and positive tumours
ax = mm_axes(fig, 146, 12, 24, 34)
t = N["tcga"]
vals = [(t["n_inf_long"], t["n_inf_short"]), (t["n_pos_long"], t["n_pos_short"])]
for i, (lg, sh) in enumerate(vals):
    tot = lg + sh
    ax.bar(i, 100 * lg / tot, width=0.6, color=LONG, lw=0)
    ax.bar(i, 100 * sh / tot, bottom=100 * lg / tot, width=0.6, color=SHORT, lw=0)
    ax.text(i, 103, f"{tot}", ha="center", va="bottom", fontsize=6)
    big = lg if lg > sh else sh
    ax.text(i, 50, f"{big}", ha="center", va="center", fontsize=6)
ax.set_xticks([0, 1])
ax.set_xticklabels(["informative", "positive"], fontsize=6)
ax.set_ylim(0, 115)
ax.set_yticks([0, 50, 100])
ax.set_ylabel("Tumors (%)")
style_axes(ax)
panel_letter(fig, ax, "F", dx_mm=-10)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
site = REPO / "site" / "assets" / "figures" / "short-read-neojunctions"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig1.png")
print("wrote", out)
