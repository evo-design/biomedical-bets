"""Figure 1: one shared cis-pQTL tracks how tightly SomaScan plasma and CSF signals correlate."""
import shutil

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse

from common import COHORTS, COHORT_LABEL, FIG, RES, SITE
from figstyle import PAL, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text

am = pd.read_csv(RES / "assays_matched.tsv", sep="\t", dtype={"SeqId": str})
bins = pd.read_csv(RES / "proxy_bins.tsv", sep="\t")
sb = pd.read_csv(RES / "share_by_r_bin.tsv", sep="\t")

fig = new_figure(height_mm=62)
H = 40; Y0 = 14

# ---------------------------------------------------------------- A: schematic
ax = mm_axes(fig, 9, Y0, 30, H)
rng = np.random.default_rng(7)
cols = [PAL["blue_light"], PAL["violet_mid"], PAL["magenta"]]
centres = [(-1.4, -1.3), (0.0, 0.0), (1.4, 1.3)]
for (cx, cy), col in zip(centres, cols):
    ax.add_patch(Ellipse((cx, cy), 1.5, 1.1, facecolor="none", edgecolor=col, lw=0.6))
    x = rng.normal(0, 0.32, 18); y = 0.25 * x + rng.normal(0, 0.27, 18)
    ax.scatter(cx + x, cy + y, s=3, color=col, lw=0, zorder=3)
ax.plot([-2.3, 2.3], [-2.15, 2.15], ls="--", color=INK, lw=0.6)
for (cx, cy), lab in zip(centres, ["0", "1", "2"]):
    ax.text(cx - 0.95, cy + 0.55, lab, fontsize=6, ha="center", va="center")
ax.text(-1.4, 2.25, "copies of the allele", fontsize=6, ha="left", va="center")
ax.set_xlim(-2.5, 2.5); ax.set_ylim(-2.5, 2.6)
ax.set_xticks([]); ax.set_yticks([])
ax.set_xlabel("plasma signal"); ax.set_ylabel("CSF signal")
style_axes(ax)
panel_letter(fig, ax, "A", dx_mm=-8)

# ---------------------------------------------------------------- B: scatter, GNPC
ax = mm_axes(fig, 51, Y0, 34, H)
ax.scatter(am.proxy, am.GNPC, s=3, color=PAL["mid"], lw=0, zorder=2)
lab = {"TCN2": (PAL["blue"], (0.42, 1.0)), "COL6A1": (PAL["magenta"], (0.44, 0.72)),
       "VTN": (PAL["magenta"], (0.70, 0.66))}
for g, (col, (tx, ty)) in lab.items():
    rw = am[(am.gene == g) & (am.proxy > 0.3)]
    if len(rw) != 1:
        raise ValueError(f"{g}: expected one strongly genetic assay")
    rw = rw.iloc[0]
    ax.scatter(rw.proxy, rw.GNPC, s=10, color=col, lw=0, zorder=3)
    ax.annotate(g, (rw.proxy, rw.GNPC), xytext=(tx, ty), fontsize=6, va="center",
                arrowprops=dict(arrowstyle="-", color=PAL["ink2"], lw=0.4, shrinkA=0, shrinkB=2))
ax.set_xlim(-0.02, 0.9); ax.set_ylim(-0.35, 1.05)
ax.set_xticks([0, 0.4, 0.8]); ax.set_yticks([0, 0.5, 1])
ax.set_xlabel("shared cis-pQTL strength"); ax.set_ylabel("plasma-CSF r (GNPC)")
style_axes(ax)
panel_letter(fig, ax, "B")

# ---------------------------------------------------------------- C: binned medians, three cohorts
ax = mm_axes(fig, 97, Y0, 32, H)
ccol = {"Stanford": PAL["blue"], "Knight": PAL["violet"], "GNPC": PAL["sage"]}
for c in COHORTS:
    ax.plot(bins.proxy_median, bins[f"median_{c}"], color=ccol[c], lw=0.8, marker="o", ms=2.5, label=COHORT_LABEL[c])
ax.set_xlim(0, 0.8); ax.set_xticks([0, 0.4, 0.8])
ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
ax.set_xlabel("shared cis-pQTL strength"); ax.set_ylabel("median plasma-CSF r")
ax.legend(loc="upper left", fontsize=6)
style_axes(ax)
panel_letter(fig, ax, "C")

# ---------------------------------------------------------------- D: genetic part of the correlation by strength
ax = mm_axes(fig, 141, Y0, 29, H)
xs = np.arange(len(sb))
mean_r = sb.r_sum / sb.n; mean_g = sb.rg_sum / sb.n
ax.bar(xs, mean_g, width=0.65, color=PAL["magenta_light"], edgecolor=PAL["magenta"], lw=0.5, label="shared variant")
ax.bar(xs, mean_r - mean_g, bottom=mean_g, width=0.65, color=PAL["light"], edgecolor=PAL["ink2"], lw=0.5,
       label="remainder")
labs = ["<0.3", "0.3-0.5", "0.5-0.7", "\u22650.7"]
ax.set_xticks(xs); ax.set_xticklabels([f"{l}\n({int(n)})" for l, n in zip(labs, sb.n)], fontsize=5.5)
ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
ax.set_xlabel("plasma-CSF r (Stanford)"); ax.set_ylabel("mean plasma-CSF r")
ax.legend(loc="upper left", fontsize=6)
style_axes(ax)
panel_letter(fig, ax, "D")

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True); SITE.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig1"))
shutil.copy(FIG / "fig1.png", SITE / "fig1.png")
print("wrote", FIG / "fig1.png")
