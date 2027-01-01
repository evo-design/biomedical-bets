"""Figure 1: adult mouse hearts make ART1 RNA and protein, and adult human hearts show neither.
Reads only results/ and numbers.json. Writes figures/fig1.{pdf,png} and copies fig1.png to the site."""
import json
import shutil
import sys

import matplotlib
import matplotlib.ticker
import numpy as np
import pandas as pd

from common import AN, REPO, RES, SLUG

sys.path.insert(0, str(REPO / "shared"))
from figstyle import *  # noqa: E402,F403

NUM = json.load(open(AN / "numbers.json"))
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
SITE.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(11)
C_ART1, C_ART3 = PAL["magenta"], PAL["blue"]

fig = new_figure(100)
TOP, H = 56, 38

# (A) adult heart ART1 and ART3, one laboratory and protocol for all five species
ax = mm_axes(fig, 14, TOP, 42, H)
style_axes(ax)
cm = pd.read_csv(RES / "cm2019_adult_heart.tsv", sep="\t").set_index(["species", "gene"])
SPA = ["Mouse", "Rat", "Rabbit", "Rhesus macaque", "Human"]
LABA = ["mouse", "rat", "rabbit", "rhesus", "human"]
FLOOR = 0.01
for i, sp in enumerate(SPA):
    for dx, g, col in [(-0.19, "ART1", C_ART1), (0.19, "ART3", C_ART3)]:
        v = float(cm.loc[(sp, g), "adult_median"])
        if v > 0:
            ax.bar(i + dx, v - FLOOR, bottom=FLOOR, width=0.36, color=col, lw=0)
        else:
            ax.text(i + dx, FLOOR * 1.4, "0", ha="center", va="bottom", fontsize=6)
ax.set_yscale("log")
ax.set_ylim(FLOOR, 3000)
ax.set_yticks([0.01, 0.1, 1, 10, 100, 1000])
ax.set_yticklabels(["0.01", "0.1", "1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_xticks(range(len(SPA)))
ax.set_xticklabels(LABA, rotation=30, ha="right", rotation_mode="anchor")
ax.set_xlim(-0.6, len(SPA) - 0.4)
ax.set_ylabel("Adult heart RNA (RPKM)")
ax.bar([0], [0], color=C_ART1, label="ART1")
ax.bar([0], [0], color=C_ART3, label="ART3")
leg = ax.legend(loc="upper right", fontsize=6, handlelength=0.8)
for t in leg.get_texts():
    t.set_fontstyle("italic")
panel_letter(fig, ax, "A", dx_mm=-12)

# (B) GTEx v8, every sample
ax = mm_axes(fig, 72, TOP, 40, H)
style_axes(ax)
gs = pd.read_csv(RES / "gtex_samples.tsv.gz", sep="\t")
TIS = ["Left ventricle", "Atrial appendage", "Skeletal muscle"]
for i, t in enumerate(TIS):
    v = gs[gs.tissue == t].ART1.values
    y = np.log10(v + 0.01)
    ax.scatter(i + rng.uniform(-0.28, 0.28, len(y)), y, s=1.2, color=C_ART1 if t == "Skeletal muscle" else PAL["mid"],
               lw=0, rasterized=True, zorder=2)
    ax.plot([i - 0.34, i + 0.34], [np.log10(np.median(v) + 0.01)] * 2, color=PAL["ink"], lw=0.9, zorder=3)
ax.axhline(np.log10(5 + 0.01), color=PAL["ink2"], lw=0.6, ls=(0, (4, 3)), zorder=1)
ax.set_yticks(np.log10(np.array([0, 0.1, 1, 10, 100]) + 0.01))
ax.set_yticklabels(["0", "0.1", "1", "10", "100"])
ax.set_ylim(np.log10(0.006), np.log10(200))
ax.set_xticks(range(3))
ax.set_xticklabels(["left\nventricle", "atrial\nappendage", "skeletal\nmuscle"])
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel(f"{gene('ART1')} RNA, GTEx (TPM)")
panel_letter(fig, ax, "B", dx_mm=-12)

# (C) where ART1 falls among orthologs by the mouse-over-human adult heart contrast
ax = mm_axes(fig, 128, TOP, 40, H)
style_axes(ax)
rk = pd.read_csv(RES / "cm2019_mouse_over_human_heart.tsv.gz", sep="\t")
bins = np.arange(-11, 11.5, 0.5)
ax.hist(rk.log2_mouse_over_human, bins=bins, color=PAL["mid"], lw=0)
ax.set_yscale("log")
ax.set_ylim(0.7, 5000)
ax.set_yticks([1, 10, 100, 1000])
ax.set_yticklabels(["1", "10", "100", "1,000"])
ax.minorticks_off()
a1 = NUM["rank"]["art1_log2"]
ax.annotate(f"{gene('ART1')}, rank {NUM['rank']['art1_rank']}", xy=(a1, 1.4), xytext=(a1 - 1.2, 120), ha="center", fontsize=6,
            arrowprops=dict(arrowstyle="-", color=PAL["ink"], lw=0.6, shrinkA=1, shrinkB=1))
ax.plot([a1], [1.15], marker="v", color=C_ART1, ms=4, lw=0)
ax.set_xlim(-11, 11)
ax.set_xticks([-10, -5, 0, 5, 10])
ax.set_xlabel("Mouse / human adult heart (log2)")
ax.set_ylabel("Orthologous genes")
panel_letter(fig, ax, "C", dx_mm=-12)

# (D) protein detection in heart proteomes, one column per study in which the depth control ART3 is detected
ax = mm_axes(fig, 14, 13, 98, 20)
st = pd.read_csv(RES / "proteomics_studies.tsv", sep="\t")
st = st[st.included]
groups = [("Mouse", "Heart", "mouse heart"), ("Human", "Heart", "human heart"), ("Pig", "Heart", "pig heart"),
          ("Mouse", "Skeletal muscle", "mouse\nmuscle"), ("Human", "Skeletal muscle", "human\nmuscle")]
x, centers = 0, []
for sp, tis, lab in groups:
    d = st[(st.species == sp) & (st.tissue == tis)]
    x0 = x
    for r in d.itertuples():
        for yy, det, col in [(1, r.art1_detected, C_ART1), (0, r.art3_detected, C_ART3)]:
            if det:
                ax.scatter(x, yy, s=22, color=col, lw=0, zorder=3)
            else:
                ax.scatter(x, yy, s=22, facecolor="white", edgecolor=PAL["mid"], lw=0.7, zorder=3)
        x += 1
    centers.append(((x0 + x - 1) / 2, lab, x0, x - 1))
    x += 0.8
x -= 0.8
for cx, lab, a, b in centers:
    ax.plot([a - 0.3, b + 0.3], [-0.6, -0.6], color=PAL["ink"], lw=0.6, clip_on=False)
    ax.text(cx, -0.78, lab, ha="center", va="top", fontsize=6)
ax.set_xlim(-0.7, x - 0.3)
ax.set_ylim(-0.4, 1.4)
ax.set_yticks([1, 0])
ax.set_yticklabels(["ART1", "ART3"])
ax.set_xticks([])
for sname in ["top", "right", "bottom", "left"]:
    ax.spines[sname].set_visible(False)
ax.tick_params(axis="y", length=0)
panel_letter(fig, ax, "D", dx_mm=-12, dy_mm=3)

# (E) depth: abundance of every protein quantified in the integrated human heart set
ax = mm_axes(fig, 128, 13, 40, 26)
style_axes(ax)
hp = pd.read_csv(RES / "paxdb_human_heart_integrated.tsv.gz", sep="\t")
lp = np.log10(hp.ppm)
lb = np.arange(np.floor(lp.min() * 4) / 4, np.ceil(lp.max() * 4) / 4 + 0.01, 0.25)   # bins cover every protein
if ((lp < lb[0]) | (lp > lb[-1])).any():
    raise SystemExit("Fig. 1E bins drop proteins")
ax.hist(lp, bins=lb, color=PAL["mid"], lw=0)
lo, hi = NUM["protein"]["expected_ppm"]
ax.axvspan(np.log10(lo), np.log10(hi), color=C_ART1, alpha=0.45, lw=0, zorder=3)
a3 = np.log10(NUM["protein"]["human_heart_art3_ppm"])
ax.axvline(a3, color=C_ART3, lw=0.9, zorder=3)
top = ax.get_ylim()[1]
ax.set_ylim(0, top * 1.25)
ax.text(a3 + 0.15, top * 1.2, "ART3", fontsize=6, va="top")
ax.text(np.log10(lo) - 0.15, top * 1.2, "ART1 at a\nmouse-like ratio", fontsize=6, va="top", ha="right")
ax.set_xticks([-4, -2, 0, 2, 4])
ax.set_xticklabels(["0.0001", "0.01", "1", "100", "10,000"])
ax.set_xlim(lb[0] - 0.2, 5)
ax.set_xlabel("Human heart protein abundance (ppm)")
ax.set_ylabel("Proteins")
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
panel_letter(fig, ax, "E", dx_mm=-12)

audit_text(fig)
FIG.mkdir(exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("fig1 written")
