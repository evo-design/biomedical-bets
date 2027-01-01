#!/usr/bin/env python3
"""Figure 2: TMEM39A groups with apoptosis genes that suppress PIGO loss alone, but unlike them it is specific.

Reads results/ and numbers.json only. Writes figures/fig2.{pdf,png} and site/assets/figures/tmem39a-pigo/fig2.png.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from figstyle import INK, PAL, audit_text, gene, mm_axes, new_figure, save, style_axes  # noqa: E402

RES = HERE / "results"
N = json.loads((HERE / "numbers.json").read_text())["01_compute"]
HIT, REF, CTRL, LIGHT, INK2 = PAL["magenta"], PAL["blue"], PAL["mid"], PAL["light"], PAL["ink2"]
APOP = ["PAWR", "VDAC2", "BAK1", "BCL2L12", "BBC3", "HRK"]


def letter(fig, x_mm, y_mm, s):
    W, H = fig.get_size_inches() * 25.4
    fig.text(x_mm / W, y_mm / H, s, fontsize=9, fontweight="bold", color=INK, ha="left", va="top")


H_MM = 122
fig = new_figure(H_MM)

# ---------------------------------------------------------------- A: PIGO screen against PIGT screen
al = pd.read_csv(RES / "pigo_pigt_piga_all_genes.tsv", sep="\t").dropna(subset=["qgi", "qgi_PIGT"])
al = al[~al["symbol"].isin(["PIGO", "PIGT"])]          # guides against the query gene itself
ax = mm_axes(fig, 12, 72, 46, 44)
style_axes(ax)
spec = ["TMEM39A", "PAWR", "VDAC2", "BAK1", "BBC3", "NUAK1"]
shared = ["PIGM", "PIGV", "PGAP2"]
bg = al[~al["symbol"].isin(spec + shared)]
ax.scatter(bg["qgi"], bg["qgi_PIGT"], s=1.5, color=LIGHT, lw=0, rasterized=True)
s_ = al.set_index("symbol")
ax.scatter(s_.loc[shared, "qgi"], s_.loc[shared, "qgi_PIGT"], s=14, color=REF, lw=0, zorder=3, marker="s")
ax.scatter(s_.loc[spec, "qgi"], s_.loc[spec, "qgi_PIGT"], s=14, color=HIT, lw=0, zorder=3)
lab = {"TMEM39A": (1.45, 0.30), "PAWR": (1.45, -0.33), "VDAC2": (1.45, -0.62), "BAK1": (0.40, 0.55),
       "BBC3": (0.30, -0.60), "NUAK1": (0.55, -0.95), "PIGM": (1.25, 1.18), "PIGV": (0.25, 1.05),
       "PGAP2": (0.25, 0.80)}
for k, (lx, ly) in lab.items():
    px, py = s_.loc[k, "qgi"], s_.loc[k, "qgi_PIGT"]
    ha = "left" if lx > px else "right"
    ax.plot([px, lx], [py, ly], color=INK2, lw=0.4, zorder=2)
    ax.text(lx + (0.03 if ha == "left" else -0.03), ly, gene(k), fontsize=6, ha=ha, va="center")
ax.axhline(0, color=INK2, lw=0.5, zorder=1)
ax.axvline(0, color=INK2, lw=0.5, zorder=1)
ax.set_xlim(-1.6, 1.95)
ax.set_ylim(min(-1.5, al["qgi_PIGT"].min() - 0.08), max(1.4, al["qgi_PIGT"].max() + 0.08))   # cover every gene
ax.set_xlabel("qGI with " + gene("PIGO") + " loss")
ax.set_ylabel("qGI with " + gene("PIGT") + " loss")
letter(fig, 1, H_MM - 1, "A")

# ---------------------------------------------------------------- B: pro-apoptotic genes across the 222 screens
ap = pd.read_csv(RES / "apoptosis_set_by_screen.tsv", sep="\t")
ax = mm_axes(fig, 72, 72, 42, 44)
style_axes(ax)
oth = ~ap["query"].isin(["PIGO", "PIGT", "PIGA", "BCL2"])
ax.scatter(ap.loc[oth, "rank_desc"], ap.loc[oth, "mean_qgi"], s=5, color=CTRL, lw=0)
for q, col, dx, dy, ha in (("BCL2", INK2, 10, 0.0, "left"), ("PIGO", HIT, 10, 0.0, "left"),
                           ("PIGA", REF, 30, 0.13, "left"), ("PIGT", REF, 45, 0.06, "left")):
    r = ap[ap["query"] == q].iloc[0]
    ax.scatter([r["rank_desc"]], [r["mean_qgi"]], s=20, color=col, lw=0, zorder=3)
    ax.annotate(gene(q), (r["rank_desc"], r["mean_qgi"]), xytext=(r["rank_desc"] + dx, r["mean_qgi"] + dy),
                fontsize=6, ha=ha, va="center",
                arrowprops=None if q in ("BCL2", "PIGO") else dict(arrowstyle="-", color=INK2, lw=0.4, shrinkA=0,
                                                                    shrinkB=2.5))
ax.axhline(0, color=INK2, lw=0.5, zorder=1)
ax.set_xlim(-8, 232)
ax.set_xlabel("Query screen, ranked")
ax.set_ylabel("Mean qGI of pro-apoptotic genes")
letter(fig, 60, H_MM - 1, "B")

# ---------------------------------------------------------------- C: named suppressors in five screens
mx = pd.read_csv(RES / "named_suppressors_matrix.tsv", sep="\t").set_index("gene")
rows = ["TMEM39A", "NUAK1"] + APOP
cols = [("PIGO", gene("PIGO")), ("PIGT", gene("PIGT")), ("PIGT_second", gene("PIGT") + " (2)"),
        ("PIGA", gene("PIGA")), ("BCL2", gene("BCL2"))]
Q = np.array([[mx.loc[g, f"qgi_{c}"] for c, _ in cols] for g in rows])
F = np.array([[mx.loc[g, f"fdr_{c}"] for c, _ in cols] for g in rows])
cmap = LinearSegmentedColormap.from_list("div", [REF, "#f4f4f5", HIT])
ax = mm_axes(fig, 141, 76, 22, 38)
im = ax.imshow(Q, cmap=cmap, vmin=-1.2, vmax=1.2, aspect="auto")
yy, xx = np.where(F < 0.05)
ax.scatter(xx, yy, s=3, color=INK, lw=0)
ax.set_xticks(range(len(cols)))
ax.set_xticklabels([c[1] for c in cols], rotation=90)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([gene(g) for g in rows])
ax.tick_params(length=0)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.axhline(1.5, color="white", lw=1.5)
cax = mm_axes(fig, 166, 84, 1.8, 22)
cb = fig.colorbar(im, cax=cax, ticks=[-1, 0, 1])
cb.outline.set_visible(False)
cb.ax.tick_params(length=1.5, labelsize=6)
cb.ax.set_title("qGI", fontsize=6, pad=3)
letter(fig, 123, H_MM - 1, "C")

# ---------------------------------------------------------------- D: how many screens each gene suppresses
pr = pd.read_csv(RES / "suppressor_promiscuity.tsv", sep="\t").set_index("gene").loc[["TMEM39A", "NUAK1"] + APOP]
pr = pr.sort_values("n_pos_std_fdr05")
ax = mm_axes(fig, 19, 12, 36, 42)
style_axes(ax)
y = np.arange(len(pr))
ax.barh(y, pr["n_pos_std_fdr05"], height=0.62,
        color=[HIT if g in ("TMEM39A", "NUAK1") else CTRL for g in pr.index], lw=0)
for yi, v in zip(y, pr["n_pos_std_fdr05"]):
    ax.text(v + 0.5, yi, f"{v}", va="center", fontsize=6)
ax.set_yticks(y)
ax.set_yticklabels([gene(g) for g in pr.index])
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 28)
ax.set_xlabel("Query screens suppressed (of 222)")
letter(fig, 1, 58, "D")

# ---------------------------------------------------------------- E: single-knockout fitness of GPI genes
wf = pd.read_csv(RES / "gpi_wt_fitness.tsv", sep="\t")
wf = wf[wf["gene"] != "TMEM39A"].reset_index(drop=True)
ax = mm_axes(fig, 70, 12, 50, 42)
style_axes(ax)
x = np.arange(len(wf))
col = [HIT if g == "PIGO" else REF if g in ("PIGA", "PIGT") else CTRL for g in wf["gene"]]
ax.bar(x, wf["wt_lfc_min"], width=0.7, color=col, lw=0)
ax.axhline(0, color=INK, lw=0.5)
ax.axhline(N["wt_genome_median_min"], color=INK2, lw=0.5, ls=(0, (3, 2)))
ax.set_xticks(x)
ax.set_xticklabels([gene(g) for g in wf["gene"]], rotation=90)
ax.tick_params(axis="x", length=0, pad=1)
ax.set_xlim(-0.7, len(wf) - 0.3)
ax.set_ylabel("Wild-type knockout fitness (log2)")
letter(fig, 58, 58, "E")

# ---------------------------------------------------------------- F: the proposed SAC1 route in the PIGO screen
mech = ["TMEM39A", "TMEM131L", "TMEM131", "TMEM39B", "SACM1L", "SEC23A", "DDIT3"]
ax = mm_axes(fig, 142, 12, 27, 42)
style_axes(ax)
y = np.arange(len(mech))[::-1]
for yi, g in zip(y, mech):
    v, f = N[f"pigo_{g}_qgi"], N[f"pigo_{g}_fdr"]
    c = HIT if g == "TMEM39A" else REF if g in ("SACM1L", "SEC23A", "DDIT3") else CTRL
    ax.barh(yi, v, height=0.62, color=c if f < 0.05 else "white", edgecolor=c, lw=0.8)
ax.axvline(0, color=INK, lw=0.5)
ax.set_yticks(y)
ax.set_yticklabels([gene(g) for g in mech])
ax.tick_params(axis="y", length=0)
ax.set_xlim(-0.8, 1.25)
ax.set_xlabel("qGI with " + gene("PIGO") + " loss")
letter(fig, 124, 58, "F")

audit_text(fig)
out = HERE / "figures" / "fig2"
save(fig, str(out))
site = HERE.parents[1] / "site" / "assets" / "figures" / "tmem39a-pigo"
site.mkdir(parents=True, exist_ok=True)
shutil.copyfile(str(out) + ".png", site / "fig2.png")
print("wrote", out)
